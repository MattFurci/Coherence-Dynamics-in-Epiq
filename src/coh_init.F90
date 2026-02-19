Module coh_init

    implicit none

    contains

    subroutine coh_initialization
        !
        use io_var, only : stdout,io_time,dp,io_file_unit,error
        use input_param, only : prefix,diel,Fourier_interp_dyn,recip_lattice,real_lattice,read_modes,nsigma,beta_el, beta_ph,restart,&
        &                       read_photo_phonons, atoms_nmbr_photo, q_points_file_photo, mp_grid_q_photo, &
        &                       real_lattice_photo, recip_lattice_photo, prefix_photo, wan_start, wan_end, idx_wann_val, &
        &                       efermi_val, efermi_cond, read_q_points_file, outdir
        use wannier_window, only : num_wann, ham_r
        use w90_constants, only : twopi,pi,ryd2ev,Ryd2cm_1, bohr
        use espresso_dynamical_matrix, only : nmodes,xq_s,celldm,nat,ntyp,amass,ityp,force_c,nR,gridR,noncolin
        use photo_dynamical_matrix, only : nmodes_photo, xq_s_photo, celldm_photo, nat_photo, ntyp_photo, amass_photo, &
        &                                  ityp_photo, force_c_photo, nR_photo, gridR_photo, noncolin_photo, &
        &                                  xq_photo, celldm_photo, nat_photo, nmodes_photo
        use computing_var, only : nrpts,ndegen,irvec,nq_buffer,dyn_interp,zz_interp,idynunit,efermi_calc
        use parallel_var, only : pe_id,nproc,ionode
        use cpu_timing, only : time_interpolate,time_read_dynmat
        use kq_points, only : nq, nk_int, nq_int, xk_int, xq_int, kdim1, kdim2, kdim3
        use w90_comms, only : comms_array_split, comms_allreduce, comms_gatherv, comms_bcast, comms_barrier
        use quter_standalone, only : fftinterp_mat2
        use utility, only : utility_frac_to_cart,ultrafast_identify_kpq_general_grid
        use coh_var, only : spin_factor, max_omega, omega_dress, omega_bo, kplusq, f_nk, f_nk_photo, n_nuq, &
        &                   f_nkpq, f_nkpq_photo, &
        &                   eig_ks, eig_ks_kpq, f_nk_eq, n_nuq_eq, &
        &                   max_omega_photo, omega_bo_photo, &
        &                   zz_interp_photo, dyn_interp_photo
        use header, only : epiq_subsection, epiq_section

        implicit none
        
        !
        integer :: ik_dum,ik,iq,iq_dum,i,n,nu,isigma,iG,jG, ibnd
        integer :: counts(nproc),displs(nproc), tmp_unit
        real(kind=dp) :: a,b,mu_e_trial,mu_h_trial,volume,&
        &                norm,xq(3),Gvec(3),epsilon_a,epsilon_b,epsilon_s,epsilon, dq
        integer, allocatable :: minusq_tmp(:), dist(:)      
        real(kind=dp), allocatable :: xkpq_int(:, :), eig_gw_tmp(:,:), & ! eig_ks_tmp(:,:), eig_ks_kpq_tmp(:,:, :),&
        &                             omega_bo_tmp(:,:), omega_bo_tmp_photo(:,:), &
        &                             xqdist(:), xq_tmp(:)
        complex(kind=dp), allocatable :: zz_interp_tmp(:,:,:), v_q_tmp(:,:,:), inv_eps(:,:,:), &
        &                                zz_interp_tmp_photo(:,:,:)
        logical :: need_photo_phonons
        !
        
        call epiq_section('Initialization')
        
        ! Initialize time clock
        time_read_dynmat = 0.0_dp
        time_interpolate = 0.0_dp 
        if(nq_buffer <= 0) nq_buffer = 1
        
        if(pe_id == 1) then
            write(stdout,*) '    '
            write(stdout,*) '    QPOINTS READ'
            write(stdout,*) '    '
            do iq=1,nq_int
                write(stdout,*) '    ', iq, xq_int(:,iq)    
            enddo
        end if
        ! Reduce phonon qpoints to electronic grid
        call reduce_to_grid(xq_int, nq_int, kdim1, kdim2, kdim3)
                if(pe_id == 1) then
            write(stdout,*) '    '
            write(stdout,*) '    QPOINTS READ'
            write(stdout,*) '    '
            do iq=1,nq_int
                write(stdout,*) '    ', iq, xq_int(:,iq)    
            enddo
        end if
        
        ! Definition of parallel variables --> here we parallelize on the k points for the moment
        call comms_array_split(nk_int,counts,displs)
        
        ! Set spin degeneracy factor
        if(noncolin) then
            spin_factor = 1.0_dp
        else
            spin_factor = 2.0_dp
        endif
        
        ! Interpolaion
        call epiq_subsection('Interpolating electrons and phonons band structures')

        eig_ks(:,:) = 0.0_dp
        eig_ks_kpq(:,:,:) = 0.0_dp
        
        ! Interpolation of the Kohn-Sham bandstructure
        allocate(xkpq_int(3,counts(pe_id))) 
        !allocate(eig_ks_tmp(num_wann,counts(pe_id)))
        !allocate(eig_ks_kpq_tmp(num_wann,counts(pe_id), nq_int))
        !
        do ik_dum=1,counts(pe_id)
            ik = ik_dum+displs(pe_id)
            ! Get KS eigenvalues
            time_interpolate(1) = io_time()
            call interpolate_bands(nrpts, ndegen, num_wann, xk_int(:,ik), irvec, eig_ks(:,ik), ham_r)
            do iq=1,nq_int
                xkpq_int(:,ik_dum) = xk_int(:,ik) + xq_int(:,iq)
                call reduce_to_grid(xkpq_int(:,ik_dum), 1, kdim1, kdim2, kdim3)
                call interpolate_bands(nrpts, ndegen, num_wann, xkpq_int(:,ik_dum), irvec, eig_ks_kpq(:, ik, iq), ham_r)
            enddo
            time_interpolate(2) = time_interpolate(2) + io_time() - time_interpolate(1)
        enddo

        ! Collect results
        call comms_barrier()
        call comms_allreduce(eig_ks(1, 1), num_wann*nk_int, 'SUM')
        call comms_barrier()
        call comms_allreduce(eig_ks_kpq(1, 1, 1), num_wann*nk_int*nq_int, 'SUM')
        call comms_barrier()

        ! eig_ks_kpq = eig_ks_kpq_tmp
        !call comms_gatherv(eig_ks_tmp,num_wann*counts(pe_id),eig_ks,num_wann*counts,num_wann*displs)   ! check gatherv <---------------
        !call comms_bcast(eig_ks(1,1),num_wann*nk_int)
        !call comms_gatherv(eig_ks_kpq_tmp,num_wann*counts(pe_id)*nq_int,eig_ks_kpq,num_wann*counts*nq_int,num_wann*displs*nq_int) ! check gatherv <-------------------
        !call comms_bcast(eig_ks_kpq(1,1,1),num_wann*nk_int*nq_int)

        ! Print the KS bandstructure to file
        if (pe_id == 1) then
            write(stdout,*) '    '
            write(stdout,*) '    Writing Kohn-Sham bandstructure to "KS_eigenvalues.dat"'
            write(stdout,*) '    '
        end if
        if(pe_id == 1) then
            tmp_unit=io_file_unit()
            open(unit=tmp_unit,file=trim(adjustl(outdir))//'/KS_eigenvalues.dat',status='unknown',form='formatted')
            rewind(tmp_unit)
            do ik=1,nk_int
                do i=1,num_wann
                    write(tmp_unit,'(f20.12,"  ")',advance='no') eig_ks(i,ik)
                enddo
                write(tmp_unit,*) ' '
                do iq=1,nq_int
                    do i=1,num_wann
                        write(tmp_unit,'(f20.12,"  ")',advance='no') eig_ks_kpq(i, ik, iq)
                    enddo
                    write(tmp_unit,*) ' '
                enddo
            enddo
            close(tmp_unit)
        endif

        ! Interpolation of the phonon spectrum
        allocate(omega_bo_tmp(nmodes,nq_int)) !counts(pe_id)
        allocate(zz_interp_tmp(nmodes,nmodes,nq_int)) !counts(pe_id)
        max_omega = 0.0_dp
        !
        time_read_dynmat(1) = io_time()
        do iq = 1, nq_int !iq_dum=1,counts(pe_id)
            !iq = iq_dum+displs(pe_id)
            !
            if(Fourier_interp_dyn) then
                call utility_frac_to_cart(xq_int(:,iq),xq_s,recip_lattice)
                xq_s=xq_s*(celldm(1)*bohr)/twopi
                time_interpolate(1) = io_time()
                call fftinterp_mat2(xq_s,nat, nR, gridR, force_c, zz_interp_tmp(:,:,iq))
                time_interpolate(2) = time_interpolate(2)+io_time()-time_interpolate(1)
                call dyndia (xq_s,nmodes, nat, ntyp, ityp, amass, 0,&
                zz_interp_tmp(:,:,iq),omega_bo_tmp(:,iq)) !iq -> iq_dum
                do nu = 1, nmodes
                    if(omega_bo_tmp(nu,iq) < -0.9d-4) then !iq -> iq_dum
                        call error('new_initialize_carrier_dynamics','Harmonic spectrum is not positive definite',1)
                    else
                        omega_bo_tmp(nu,iq) = sign( sqrt( abs(omega_bo_tmp(nu,iq)) ) * ryd2ev, omega_bo_tmp(nu,iq)) !iq -> iq_dum
                    endif
                    if(omega_bo_tmp(nu,iq) > max_omega) max_omega = omega_bo_tmp(nu,iq) !iq -> iq_dum
                enddo
            elseif(.not.Fourier_interp_dyn.and.read_modes) then
                call read_interp_modes(iq,nq_buffer,nq_int,nat,omega_bo,&
                zz_interp,xq_int,amass,celldm,ntyp,ityp,real_lattice,idynunit) 
            elseif(.not.Fourier_interp_dyn.and..not.read_modes) then
                call read_interp_dyn(iq,nq_buffer,nq_int,nat,dyn_interp,&
                xq_int,real_lattice,celldm,idynunit) 
                call utility_frac_to_cart(xq_int(:,iq),xq_s,recip_lattice)
                xq_s=xq_s*(celldm(1)*bohr)/twopi
                zz_interp_tmp(:,:,iq)=dyn_interp(:,:,iq) !iq -> iq_dum
                call dyndia (xq_s,nmodes, nat, ntyp, ityp, amass, 0,&
                zz_interp_tmp(:,:,iq),omega_bo_tmp(:,iq)) !iq -> iq_dum
                do nu = 1, nmodes
                    if(omega_bo_tmp(nu,iq) < -0.9d-4) then  !iq -> iq_dum
                        call error('new_initialize_carrier_dynamics','Harmonic spectrum is not positive definite',1)
                    else
                        omega_bo_tmp(nu,iq)= sign(sqrt(abs(omega_bo_tmp(nu,iq)))* ryd2ev,omega_bo_tmp(nu,iq)) !iq -> iq_dum
                    endif
                enddo
            endif
        enddo
        time_read_dynmat(2)=time_read_dynmat(2)+io_time()-time_read_dynmat(1)
        ! Collect results
        !call comms_allgatherv(omega_bo_tmp,nmodes*counts(pe_id),omega_bo,nmodes*counts,nmodes*displs)
        !call comms_allgatherv(zz_interp_tmp,nmodes**2*counts(pe_id),zz_interp,nmodes**2*counts,nmodes**2*displs)
        !call comms_allreduce(max_omega,1,'MAX')
        !
        do iq = 1,nq_int
            do nu = 1,nmodes
                omega_dress(nu,iq,:) = omega_bo_tmp(nu,iq)
                omega_bo(nu,iq) = omega_bo_tmp(nu,iq)
            enddo
            zz_interp(:,:,iq) = zz_interp_tmp(:,:,iq)
        enddo
        deallocate(omega_bo_tmp,zz_interp_tmp)
        ! Print harmonic spectrum to file
        if (pe_id == 1) then
            write(stdout,*) '    '
            write(stdout,*) '    Writing harmonic phonon spectrum to "BO_phonon_frequencies.dat"'
            write(stdout,*) '    '
        end if
        if(pe_id == 1) then
            tmp_unit=io_file_unit()
            open(unit=tmp_unit,file=trim(adjustl(outdir))//'/BO_phonon_frequencies.dat',status='unknown',form='formatted')
            rewind(tmp_unit)
            do iq=1,nq_int
                do nu=1,nmodes
                    write(tmp_unit,'(e16.8,"  ")',advance='no') omega_bo(nu,iq) / Ryd2eV * Ryd2cm_1
                enddo
                write(tmp_unit,*) ' '
            enddo
            close(tmp_unit)
        endif
        !
        ! Interpolation of the photoexcited phonon spectrum
        !
        call epiq_subsection('Interpolating photoexcited phonon spectrum')
        allocate(zz_interp_tmp_photo(nmodes_photo,nmodes_photo,nq_int))
        allocate(omega_bo_tmp_photo(nmodes_photo,nq_int )) !counts(pe_id)
        omega_bo_tmp_photo = 0.0_dp
        zz_interp_tmp_photo = (0.0_dp,0.0_dp)
        max_omega_photo = 0.0_dp
        !
        time_read_dynmat(1) = io_time()
        do iq = 1, nq_int ! iq_dum=1,counts(pe_id)
            !iq = iq_dum+displs(pe_id)
            if(Fourier_interp_dyn) then
                call utility_frac_to_cart(xq_int(:,iq),xq_s_photo,recip_lattice_photo)
                xq_s_photo=xq_s_photo*(celldm_photo(1)*bohr)/twopi
                time_interpolate(1) = io_time()
                call fftinterp_mat2(xq_s_photo, nat_photo, nR_photo, gridR_photo, force_c_photo, zz_interp_tmp_photo(:,:,iq)) !iq -> iq_dum
                time_interpolate(2) = time_interpolate(2)+io_time()-time_interpolate(1)
                call dyndia (xq_s_photo,nmodes_photo, nat_photo, ntyp_photo, ityp_photo, amass_photo, 0,&
                zz_interp_tmp_photo(:,:,iq),omega_bo_tmp_photo(:,iq)) !iq -> iq_dum
                do nu = 1, nmodes_photo
                    if(omega_bo_tmp_photo(nu,iq) < -0.9d-4) then    !iq -> iq_dum
                        call error('new_initialize_carrier_dynamics','Harmonic spectrum is not positive definite',1)
                    else
                        omega_bo_tmp_photo(nu,iq)= sign(sqrt(abs(omega_bo_tmp_photo(nu,iq)))* ryd2ev,omega_bo_tmp_photo(nu,iq)) !iq -> iq_dum
                    endif
                    if(omega_bo_tmp_photo(nu,iq) > max_omega) max_omega = omega_bo_tmp_photo(nu,iq) !iq -> iq_dum
                enddo
            elseif(.not.Fourier_interp_dyn) then
                call error('coh_initialization','Only Fourier interpolation of photoexcited phonons is implemented yet',1)
            endif
        enddo
        time_read_dynmat(2)=time_read_dynmat(2)+io_time()-time_read_dynmat(1)
        ! Collect results
        !call comms_allgatherv(omega_bo_tmp_photo,nmodes_photo*counts(pe_id),omega_bo_photo,nmodes_photo*counts,nmodes*displs)
        !call comms_allgatherv(zz_interp_tmp_photo,nmodes_photo**2*counts(pe_id),zz_interp_photo,nmodes_photo**2*counts,nmodes_photo**2*displs)
        do iq = 1,nq_int
            do nu = 1,nmodes_photo
                omega_bo_photo(nu,iq) = omega_bo_tmp_photo(nu,iq)
            enddo
            zz_interp_photo(:,:,iq) = zz_interp_tmp_photo(:,:,iq)
        enddo
        deallocate(omega_bo_tmp_photo,zz_interp_tmp_photo)

        ! Print harmonic spectrum to file
        if (pe_id == 1) then
            write(stdout,*) '    '
            write(stdout,*) '    Writing the photoexcited harmonic phonon spectrum to "BO_photo_phonon_frequencies.dat"'
            write(stdout,*) '    '
        end if
        if(pe_id == 1) then
            tmp_unit=io_file_unit()
            open(unit=tmp_unit,file=trim(adjustl(outdir))//'/BO_photo_phonon_frequencies.dat',status='unknown',form='formatted')
            rewind(tmp_unit)
            do iq=1,nq_int
                do nu=1,nmodes
                    write(tmp_unit,'(e16.8,"  ")',advance='no') omega_bo_photo(nu,iq) / Ryd2eV * Ryd2cm_1
                enddo
                write(tmp_unit,*) ' '
            enddo
            close(tmp_unit)
        endif

!        ! Calculation of k +/- q indices
!        allocate(minusq_tmp(counts(pe_id)))
!        do iq=1, nq_int ! iq_dum=1,counts(pe_id)
!           ! iq = displs(pe_id) + iq_dum
!           ! Identify k+q indices
!           call ultrafast_identify_kpq_general_grid(nk_int,nq_int,xk_int,xq_int(:,iq),kplusq(:,iq)) ! iq -> iq_dum
!        enddo
        
        !
        ! Initialization of electronic occupations and polarization
        !
        ! Here if 'restart' recover the last electronic population from the file 
        if(restart) then
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! THE RESTART PROCEDURE WAS LEFT UNTOUCHED !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            write(stdout,*) '  Reading occupations from recovery files'
            write(stdout,*) ' '
            tmp_unit=io_file_unit()
            open(unit=tmp_unit,file=trim(adjustl(outdir))//'/restart/'//trim(adjustl(prefix))//'.'//&
            'el_restart'//'.dat',&
            status='unknown',form='formatted')
            rewind(tmp_unit)
            do isigma=1,nsigma
                do ik=1,nk_int
                    do i=1,num_wann
                        read(tmp_unit,*) eig_ks(i,ik), f_nk(i,ik,isigma)
                    enddo
                enddo
            enddo
            close(tmp_unit)
            !
            tmp_unit = io_file_unit()
            open(unit=tmp_unit,file=trim(adjustl(outdir))//'/restart/current_param.dat',&
            status='unknown',form='formatted')
            rewind(tmp_unit)
            !read(tmp_unit,*) nsteps(1:2),simulation_time(2:3),timestep,simulation_time(1) = simulation_time(2)
            close(tmp_unit)
            !
        else 
            f_nk = 0.0_dp
            f_nkpq = 0.0_dp
            f_nk_photo = 0.0_dp
            f_nkpq_photo = 0.0_dp
            do ik_dum=1, counts(pe_id)
                ik = ik_dum + displs(pe_id)
                do i = wan_start, idx_wann_val
                    ibnd = i - wan_start + 1
                    f_nk(ibnd,ik_dum,:) = 1.0_dp ! 1.0_dp/(exp(beta*(eig_ks(i,ik)-efermi_val))+1.0_dp)
                    f_nk_photo(ibnd,ik_dum,:) = 1.0_dp/(exp(beta_el*(eig_ks(i,ik)-efermi_val))+1.0_dp)
                    do iq=1,nq_int
                        f_nkpq(ibnd,ik_dum,iq,:) = 1.0_dp ! 1.0_dp/(exp(beta*(eig_ks(i,ik)-efermi_val))+1.0_dp)
                        f_nkpq_photo(ibnd,ik_dum,iq,:) = 1.0_dp/(exp(beta_el*(eig_ks_kpq(i,ik,iq)-efermi_val))+1.0_dp)
                    enddo
                enddo
                do i= idx_wann_val + 1, wan_end
                    ibnd = i - wan_start + 1
                    f_nk_photo(ibnd,ik_dum,:) = 1.0_dp/(exp(beta_el*(eig_ks(i,ik) - efermi_cond))+1.0_dp)
                    do iq=1,nq_int
                        f_nkpq_photo(ibnd,ik_dum,iq,:) = 1.0_dp/(exp(beta_el*(eig_ks_kpq(i,ik,iq)-efermi_cond))+1.0_dp)
                    enddo
                enddo
            enddo
        endif

                !
        ! Initialization of phonon occupations
        !
        ! Here if 'restart' recover the last phonon population from the file 
        if(restart) then
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! THE RESTART PROCEDURE WAS LEFT UNTOUCHED !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            tmp_unit=io_file_unit()
            open(unit=tmp_unit,file=trim(adjustl(outdir))//'/restart/'//trim(adjustl(prefix))//&
            '.ph_restart'//'.dat',&
            status='unknown',form='formatted')
            rewind(tmp_unit)
            do isigma=1,nsigma
                do iq=1,nq_int
                    do nu=1,nmodes
                        read(tmp_unit,*) omega_dress(nu,iq,isigma),n_nuq(nu,iq,isigma)
                    enddo
                enddo
            enddo 
            close(tmp_unit)
        ! Setting the initial occupation to its equilibrium value
        else
            do iq=1,nq_int
                do nu=1,nmodes    
                    if(.not. all(omega_dress(nu,iq,:) < 1.0d-3)) then 
                        n_nuq(nu, iq, :) = 1.0_dp / (exp(beta_ph * omega_bo(nu, iq)) - 1.0_dp)
                    else
                        n_nuq(nu, iq, :) = 0.0_dp
                    endif
                enddo
            enddo
        endif


        ! if(pe_id == 1) then
        !     ! Save equilibrium occupations for electrons and phonons
        !     write (stdout,*) '  Here1'
        !     tmp_unit=io_file_unit()
        !     write (stdout,*) '  Here2'
        !     open(unit=tmp_unit,file=trim(adjustl(outdir))//'/el_occ_equilibrium.dat',&
        !     status='replace',form='formatted')
        !     write (stdout,*) '  Here3'
        !     do ik=1,nk_int
        !         write(*,*) '  Generating equilibrium electronic occupations at k-point ', ik, ' of ', nk_int
        !         do i=wan_start, idx_wann_val
        !             ibnd = i - wan_start + 1
        !             f_nk_eq(ibnd,ik,:) = 1.0_dp ! 1.0_dp / (exp(beta * (eig_ks(i,ik) - efermi_calc(:))) + 1.0_dp)
        !             write(tmp_unit,'(e18.10e3," ")',advance='no') f_nk_eq(ibnd,ik,1) 
        !         enddo
        !         write(tmp_unit,*) ' ' 
        !     enddo
        !     write (stdout,*) '  Here4'
        !     close(tmp_unit)
        !     write (stdout,*) '  Here5'
        
        !     tmp_unit=io_file_unit()
        !     open(unit=tmp_unit,file=trim(adjustl(outdir))//'/ph_occ_equilibrium.dat',&
        !     status='replace',form='formatted')
        !     do iq=1,nq_int
        !         do nu=1,nmodes
        !             write(*,*) '  Generating equilibrium electronic occupations at k-point ', ik, ' of ', nk_int
        !             n_nuq_eq(nu,iq,:) = 1.0_dp/(exp(beta*omega_bo(nu,iq))-1.0_dp)
        !             write(tmp_unit,'(e18.10e3," ")',advance='no') n_nuq_eq(nu,iq,1)
        !         enddo
        !     enddo
        !     close(tmp_unit)
        ! endif 
    
    end subroutine coh_initialization

    subroutine coh_mel_init()

        use io_var, only :  io_time,dp,error, stdout
        use input_param, only: wan_start,wan_end,diel
        use kq_points, only : xq_int, nq, xk_int, nk_int, nq_int
        use computing_var, only: irvec,irvec_q,ndegen,ndegen_q,nrpts,nrpts_q,&
        g_int,g_op_r,eig_int,eig_int_q,g_mu,gw_R_comm,diel_term
        use coh_var, only : zz_interp_photo
        use wannier_window, only : num_kpts,num_wann,ham_r
        use photo_dynamical_matrix, only : nmodes_photo
        use dielectric, only : diel_matr
        use parallel_var, only : nproc,pe_id,loop_percentage,ionode
        use cpu_timing, only : time_interpolate,time_transf_g
        use w90_comms, only : comms_array_split,comms_scatterv,comms_bcast,comms_gatherv
        use utility, only : transf_gcart_normal_modes_basis, utility_frac_to_cart
        use header, only : epiq_subsection, epiq_time
        use coh_var, only : omega_bo, g_nm_kq_nu, nbnd_dyn
        implicit none
        character(len=256)            :: str_loop1!,str_loop2
        integer                       :: ik_dum,ik,iq,i,j,nu,counts(nproc),displs(nproc)!,nu2,nu3,iG,ierr,iq_dum,iq2,iq3,imq
        !integer, allocatable          :: kpq_idx(:)
        !real(kind=dp), allocatable    :: g_mu_node(:,:,:,:,:),tmp_g(:,:),tmp_g2(:,:)
        complex(kind=dp), allocatable :: g_int_q(:,:,:,:)
        !complex(kind=dp), allocatable :: rho_G_node(:,:,:,:,:),tmp_rho(:,:),tmp_rho2(:,:),g_int_q(:,:,:,:),rho_int_q(:,:,:,:),&
        !rho_int(:,:,:),d3q_int_q(:,:,:,:),d3q_int(:,:,:),d3q_mu(:,:,:),chi_int(:,:,:)
        !real(kind=dp) :: tcurr
    
        ! Time clock
        call epiq_subsection('Interpolating matrix elements')
    
        ! Allocate variables
        allocate(g_int_q(num_wann,num_wann,nmodes_photo,nrpts))    
    
        ! Print out information about objects to interpolate
        write(str_loop1,'("Interpolation of dip")')
        write(str_loop1,'(a,", g ")') trim(adjustl(str_loop1))
    
        !
        ! Calculation of matrix elements
        !
    
        ! Parallel variables
        call comms_array_split(nk_int,counts,displs)
        
        ! Interpolate g and d3q
        do iq=1,nq_int !iq_dum=1,counts(pe_id)
            !iq = iq_dum+displs(pe_id)
            if (pe_id == 1) then
                write(stdout,*) '    '
                write(stdout,*) '    Interpolating matrix elements at q-point ', iq, ' of ', nq_int
                write(stdout,*) '    '
            end if
            
            if(ionode) call loop_percentage(str_loop1,iq,nq_int) !loop_percentage(str_loop1,iq_dum,counts(pe_id))
            
            ! 
            if (diel) then
                call diel_matr(xq_int(:,iq),diel_term)
            endif

            ! Preliminary interpolation at fixed q-point
            time_interpolate(1)=io_time()
            call interp_on_q(xq_int(:,iq),irvec_q,ndegen_q,num_wann,nmodes_photo,nrpts,nrpts_q,&
            g_int_q,g_op_r,nq,eig_int_q)
            time_interpolate(2)=time_interpolate(2)+io_time()-time_interpolate(1)
            do ik_dum=1,counts(pe_id)
                ik = ik_dum+displs(pe_id)
                ! Interpolation of electron phonon matrix
                time_interpolate(1)=io_time()
                ! Interpolation on k-points at fixed q 
                call interp_on_k_after_q(xk_int(:,ik),irvec,xq_int(:,iq),irvec_q,ndegen,ndegen_q, & !!! qui xk_int ik to ik_dum
                num_wann,nmodes_photo,ham_r,nrpts,nrpts_q,g_int,g_int_q,g_op_r,num_kpts,nq, &
                eig_int,eig_int_q) 
                time_interpolate(2)=time_interpolate(2)+io_time()-time_interpolate(1)
                ! Rotate matrix elements
                time_transf_g(1)=io_time()
                call transf_gcart_normal_modes_basis(num_wann,nmodes_photo,zz_interp_photo(:,:,iq),g_int,g_mu)    ! zz_interp --> zz_interp_photo
                time_transf_g(2)=time_transf_g(2)+io_time()-time_transf_g(1)
                do nu=1,nmodes_photo
                    do j=1,nbnd_dyn
                        do i=1,nbnd_dyn
                            if(omega_bo(nu, iq) > 1.0d-3 .and. .not. &
                            (all(abs(xq_int(:, iq)) < 1.0d-4) .and. nu <= 3)) then                     
                                g_nm_kq_nu(i , j, ik_dum, iq, nu) = real(g_mu(wan_start - 1 + i, wan_start - 1 + j, nu) * &
                                conjg(g_mu(wan_start - 1 + i, wan_start - 1 + j, nu)), dp) / (2.0 * omega_bo(nu, iq)) ! ik -> ik_dum, iq_dum -> iq
                                ! write(*,*) ' g_nm_kq_nu( ', i, ' , ', j, ' , ', ik_dum, ' , ', iq, ' , ', nu, ' ) ', g_nm_kq_nu(i , j, ik_dum, iq, nu)
                            else
                                g_nm_kq_nu(i,j,ik_dum,iq,nu) = 0.0_dp ! ik -> ik_dum, iq_dum -> iq
                             endif
                        enddo
                    enddo
                enddo          
            enddo
        enddo   

        ! Deallocate variables
        deallocate(g_int_q)

    end subroutine coh_mel_init

    subroutine reduce_to_grid(xq_points, nq_points, dim1, dim2, dim3)
        
        use w90_constants, only : dp
        
        implicit none
        
        ! input output variables
        integer, intent(in) :: nq_points
        integer, intent(in) :: dim1, dim2, dim3
        real(kind=dp), intent(inout) :: xq_points(3, nq_points)
        ! local variables
        integer :: iq, idir, index_in_grid
        real(kind=dp) :: int_part, frac_part, grid_dp(3)
        grid_dp = (/ real(dim1,dp), real(dim2,dp), real(dim3,dp) /)


        ! first check whether the starting q is part of the original grid in the 1BZ and if not 
        ! convert it to a point in the original grid
        do iq = 1, nq_points
            do idir = 1 , 3
                if (xq_points(idir, iq) .ge. 0.0_dp) then       
                    int_part = floor(xq_points(idir, iq))
                    frac_part = xq_points(idir, iq) - int_part
                    index_in_grid = nint(frac_part * grid_dp(idir)) 
                    ! f (ionode) write( *, *) int_part, frac_part, index_in_grid
                    xq_points(idir, iq) = real(index_in_grid, kind = dp) / grid_dp(idir)
                    if (xq_points(idir, iq) .gt. 0.5_dp) then
                        xq_points(idir, iq) = xq_points(idir, iq) - 1.0_dp
                    endif
                else 
                    int_part = floor(- xq_points(idir, iq))
                    frac_part = - xq_points(idir, iq) - int_part
                    index_in_grid = nint(frac_part * grid_dp(idir)) 
                    ! f (ionode) write( *, *) int_part, frac_part, index_in_grid
                    xq_points(idir, iq) = real(index_in_grid, kind = dp) / grid_dp(idir)
                    if (xq_points(idir, iq) .gt. 0.5_dp) then
                        xq_points(idir, iq) = xq_points(idir, iq) - 1.0_dp
                    endif
                    xq_points(idir, iq) = - xq_points(idir, iq)
                endif
            enddo
        enddo

    end subroutine reduce_to_grid

end Module coh_init
