!    EPIq v 1.2, Electron-phonon interaction over k and q points
!    Authors : Matteo Calandra, Gianni Profeta, Francesco Mauri, Giulio Volpato,
!    Nathalie Vast, Jelena Sjakste, Francesco Macheda, Giovanni Marini, Guglielmo Marchese

!    This program is free software: you can redistribute it and/or modify
!    it under the terms of the GNU General Public License as published by
!    the Free Software Foundation, either version 3 of the License, or
!    (at your option) any later version.

!    This program is distributed in the hope that it will be useful,
!    but WITHOUT ANY WARRANTY; without even the implied warranty of
!    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!    GNU General Public License for more details.

!    You should have received a copy of the GNU General Public License
!    along with this program.  If not, see <https://www.gnu.org/licenses/>.

!
! This module has all the varaibles needed to calculate
!   the  phonon linewidth at fixed q
!
Module linewidth
  use w90_constants, only :dp
  implicit none
  REAL(kind=dp), ALLOCATABLE    :: gamma_allen(:,:), gamma_se(:,:), &
    gamma_fermi(:,:),double_delta(:),gamma_allen_res(:,:,:,:),lambda_res(:,:,:,:)
  REAL(kind=dp), ALLOCATABLE    :: fermi_k(:), fermi_q(:),&
    lambda(:,:)
  REAL(kind=dp), ALLOCATABLE    :: lambda_av(:), av_log(:),&
    lambda_om_av(:),av_om_log(:)
  REAL(kind=dp), ALLOCATABLE    :: a2F(:,:)	

contains





  subroutine openfile_linewidth()
    use io_var, only :  stdout,io_file_unit
    use input_param, only : read_modes,Fourier_interp_dyn, &
      interp_dyn_file, prefix, interp_mode_file,out2json, &
      theta,nsigma,  sigma_max,  sigma_min,ngauss,nsigma,&
      interp_dyn_file,interp_mode_file,bandres_lw
    use computing_var, only:idynunit,ilambdaunit,jsonunit
    use parallel_var, only:nd_nmbr, ionode,nproc
    use kq_points,only :nk_int,nq_int
    use espresso_dynamical_matrix, only :  noncolin
    implicit none 

    if(noncolin) then
      write(stdout,'( "   non collinear calculation ")')
    endif
    write(stdout,'( "   n. k-points @ FS    =",1i12 )') nk_int
    write(stdout,'( "   n. q-points@FS / pe =",1i12)') nq_int
    write(stdout,'( "   Temperature         =",1f12.6)') theta*11605.5
    write(stdout,'( "   minimal smearing    =",1f12.6," (eV)")') sigma_min
    write(stdout,'( "   maximal smearing    =",1f12.6," (eV)")') sigma_max
    write(stdout,'( "   number of smearings =",1i8)') nsigma
    write(stdout,'( "   smearing type       =",1i4)') ngauss


    if(Fourier_interp_dyn) then
      write(stdout,*) '  Fourier interpolating dynamical matrices' 
    elseif(.not.Fourier_interp_dyn.and.read_modes) then
      write(stdout,*) '  reading phonon modes from file' &
        ,trim(adjustl(interp_mode_file))
    elseif(.not.Fourier_interp_dyn.and..not.read_modes) then
      write(stdout,*) '  reading dynamical matrices from file',&
        trim(adjustl(interp_dyn_file))
    endif

    if (.not.bandres_lw) then
      write(stdout,*)
      write(stdout,*) '   #--------- Header of output file --------'
      write(stdout,*) '   #'
      write(stdout,*) '   # linewidth, units = meV'
      write(stdout,*) '   # lw = linewidth with Allen Formula'
      write(stdout,*) '   # lwom = lw with omega in the delta'
      write(stdout,*) '   # lwf = lw with Fermi functions'
      write(stdout,*) '   # lambda=el-ph coupling'
      write(stdout,*) '   # N(0)=Dos per spin at Fermi level'
      write(stdout,*) '   # smearing(eV), lw, lwom, lwf,lambda,nesting[eV^-2],N(0)[eV-1],Fermi level[eV]'
      write(stdout,*) '   #-----------------------------------------------------------------------------'
      write(stdout,*)
    else
      write(stdout,*)
      write(stdout,*) '   #--------- Header of output file --------'
      write(stdout,*) '   #'
      write(stdout,*) '   # linewidth, units = meV'
      write(stdout,*) '   # lw_ij = band-resolved linewidth with Allen Formula'
      write(stdout,*) '   # i = first index on electronic bands'
      write(stdout,*) '   # j = second index on electronic bands'
      write(stdout,*) '   # linewidth, units = meV'
      write(stdout,*) '   # N(0)=Dos per spin at Fermi level'
      write(stdout,*) '   # for any q-point: smearing(eV), [eV-1],Fermi level[eV]'
      write(stdout,*) '     for i,j: # i,j,lw_ij '
      write(stdout,*) '   #-----------------------------------------------------------------------------'
      write(stdout,*) 
    end if




    if(.not.Fourier_interp_dyn) then
      !
      ! open file with interpolated phonon eigenmodes (reading)
      !
      if(read_modes) then
        call openfile_interp_modes(idynunit,interp_mode_file)
        !idynunit=io_file_unit()
        !open(unit=idynunit,file=trim(adjustl(interp_mode_file)),&
        !status='unknown',form='formatted')
        !rewind(idynunit)
      else
        idynunit=io_file_unit()
        open(unit=idynunit,file=trim(adjustl(interp_dyn_file)),&
          status='unknown',form='formatted')
        rewind(idynunit)
      endif
    endif

    !
    ! eig_int and eig_int_q are in eV
    ! g_int is in eV/bohr
    !

    !
    ! open file with results (writing)
    !

    !if(ionode)then
    ilambdaunit=io_file_unit()
    open(unit=ilambdaunit,file= &
      trim(adjustl(prefix))//'_lambda.pe_'//trim(adjustl(nd_nmbr))//'.d',&
      !trim(adjustl(prefix))//'_lambda.d',&
    status='unknown',form='formatted')
    rewind(ilambdaunit)

    if(out2json) then
      jsonunit=io_file_unit()
      open(unit=jsonunit,file= &
        trim(adjustl(prefix))//'_lambda.pe_'//trim(adjustl(nd_nmbr))//'.json',&
        status='unknown',form='formatted')
      rewind(jsonunit)
    endif

    !endif
  end subroutine openfile_linewidth









  subroutine allocate_linewidth()

    use input_param, only : nsigma,read_modes,Fourier_interp_dyn,bandres_lw
    use computing_var
    use espresso_dynamical_matrix
    use wannier_window, only :  num_wann
    use kq_points
    use io_var, only: stdout
    implicit none 

    !external functions
    INTEGER                       :: dyn_buffer_size

    !
    ! I determine the buffer size for reading the dynamical matrices.
    !

    nq_buffer=dyn_buffer_size(nq_int,nmodes,memory_dyn)
    write(stdout,*) '  Buffer size for dynamical matrix is nq_buffer=',nq_buffer

    if(.not.read_modes.or.Fourier_interp_dyn)  allocate(dyn_interp(nmodes,nmodes,nq_buffer))

    allocate(w_interp(nmodes,nq_buffer))
    allocate(zz_interp(nmodes,nmodes,nq_buffer))

    allocate(gamma_allen(nsigma,nmodes),gamma_se(nsigma,nmodes),gamma_fermi(nsigma,nmodes))
    if (bandres_lw) allocate(gamma_allen_res(nsigma,nmodes,num_wann,num_wann))
    if (bandres_lw) allocate(lambda_res(nsigma,nmodes,num_wann,num_wann))
    allocate(lambda(nsigma,nmodes))
    allocate(double_delta(nsigma))
    allocate(fermi_k(num_wann),fermi_q(num_wann)) !these are used inside calculate_linewidths

  end  subroutine allocate_linewidth









  subroutine compute_linewidth()
    use io_var, only :  stdout
    use input_param, only : dsigma,degauss, ngauss,sigma_min,thr_compute_k, &
      nsigma, efermi,ef_from_input, read_modes,real_lattice,recip_lattice, &
      beta,Fourier_interp_dyn,conv_factor_lw,diel,wan_start,wan_end,bandres_lw,out2json
    use control_flags, only :  compute_k
    use computing_var 
    use parallel_var, only :  idx_q_pp,pe_id,nd_nmbr,&
      best_parall_k_VS_q,idx_k_pp,idx_k2_pp,ionode,&
      loop_percentage,nproc
    use cpu_timing
    use kq_points
    use dielectric 
    use io_var, only : io_time,warning
    use w90_constants, only : pi,twopi,ryd2ev, bohr,dp
    use espresso_dynamical_matrix
    use wannier_window
    use quter_standalone, only : quter, fftinterp_mat2, impose_asr2
    use utility, only : utility_frac_to_cart, transf_gcart_normal_modes_basis
    use w90_comms, only : comms_reduce,comms_array_split

    implicit none
    logical ::parallel_on_k
    integer :: ik,mu1
    real(kind=dp) :: gtot(nmodes)
    complex(kind=dp) :: g_int_q(num_wann,num_wann,nmodes,nrpts)
    integer, dimension(nproc) :: counts,displs

    time_read_dynmat(2)=io_time()
    time_interpolate(2)=io_time()
    time_transf_g(2)=io_time()
    time_lwcalc(2)=io_time()
#ifdef TIMING  
    time_fft_r2k_int(2)=io_time()
    time_get_Uint(2)=io_time()
    time_UgU(2)=io_time()
#endif
    if (wan_end.eq.0) wan_end = num_wann
    call best_parall_k_VS_q(parallel_on_k,nq_int,idx_q_pp,nk_int,idx_k_pp,&
      nk_int_ph,idx_k2_pp,force_q=.false.)

    if(.not.parallel_on_k)then
      call comms_array_split(nq_int, counts, displs)
      nq_buffer=min(nq_buffer,counts(pe_id))
    endif

    !if(allocated(idx_q_pp))then
    do iq=1,size(idx_q_pp)
      if(ionode)&
        call loop_percentage("Linewidth q: ",iq,size(idx_q_pp))
      iqph=idx_q_pp(iq)
      if (diel) then
        call diel_matr(xq_int(1,iqph),diel_term)
      endif

      if (bandres_lw) gamma_allen_res=0.d0
      if (bandres_lw) lambda_res=0.d0
      gamma_allen=0.d0
      gamma_se   =0.d0
      gamma_fermi=0.d0
      lambda     =0.d0
      double_delta=0.d0

      !write(stdout,*) 
      !write(stdout,*) 'starting q: ',iqph,'/',nq_int

      if(mod(iq-1,nq_buffer).eq.0) then
        time_read_dynmat(1)=io_time()
        iqph_start_buf=iq-1

        !write(6,*) Fourier_interp_dyn,read_modes
        if(Fourier_interp_dyn) then
          do iqs=1,min(nq_buffer,size(idx_q_pp)+1-iq)
            iqs_idx = idx_q_pp(iq+iqs-1)
            !if (iqs_idx<=nq)then !DISCUSS W GUGLIELMO
            call utility_frac_to_cart(xq_int(:,iqs_idx),xq_s,recip_lattice)
            xq_s=xq_s*(celldm(1)*bohr)/twopi
            call fftinterp_mat2(xq_s,nat, nR, gridR, force_c, dyn_interp(1,1,iqs))
            zz_interp(:,:,iqs)=dyn_interp(:,:,iqs)
            call dyndia (xq_s,nmodes, nat, ntyp, ityp, amass, 0,&
              zz_interp(1,1,iqs),w_interp(1,iqs))


            do nu = 1, nmodes
              if(w_interp(nu,iqs) < 0.d0) then
                w_interp(nu,iqs)= -sqrt(abs(w_interp(nu,iqs)))* ryd2ev
              else
                w_interp(nu,iqs)= sqrt(abs(w_interp(nu,iqs)))* ryd2ev
              endif
            enddo
            !end if
          enddo


        elseif(.not.Fourier_interp_dyn.and.read_modes) then 
          call read_interp_modes(iqph,nq_buffer,nq_int,nat,w_interp,&
            zz_interp,xq_int,amass,celldm,ntyp,ityp,real_lattice,idynunit) 
          !write(6,'("q=",3f14.6)') (xq_int(j,iqph),j=1,3)
        elseif(.not.Fourier_interp_dyn.and..not.read_modes) then
          call read_interp_dyn(iqph,nq_buffer,nq_int,nat,dyn_interp,&
            xq_int,real_lattice,celldm,idynunit)

          do iqs=1,nq_buffer
            call utility_frac_to_cart(xq_int(:,iqph+iqs-1),xq_s,recip_lattice)
            xq_s=xq_s*(celldm(1)*bohr)/twopi
            zz_interp(:,:,iqs)=dyn_interp(:,:,iqs)
            call dyndia (xq_s,nmodes, nat, ntyp, ityp, amass, 0,&
              zz_interp(1,1,iqs),w_interp(1,iqs))

            do nu = 1, nmodes
              if(w_interp(nu,iqs) < 0.d0) then
                w_interp(nu,iqs)= -sqrt(abs(w_interp(nu,iqs)))* ryd2ev
              else
                w_interp(nu,iqs)= sqrt(abs(w_interp(nu,iqs)))* ryd2ev
              endif
            enddo

          enddo
        endif
        time_read_dynmat(2)=time_read_dynmat(2)+io_time()-time_read_dynmat(1)

      endif

      time_interpolate(1)=io_time()
      call interp_on_q(xq_int(1,iqph),irvec_q,ndegen_q, &
        num_wann,nmodes, nrpts,nrpts_q, g_int_q,g_op_r,nq, &
        eig_int_q)
      time_interpolate(2)=time_interpolate(2)+io_time()-time_interpolate(1)


      !write(6,'(3x)',advance='NO')
      DO ik=1,size(idx_k_pp)
        k = idx_k_pp(ik)
        if(ionode)&
          call loop_percentage("Linewidth k: ",ik,size(idx_k_pp))
        !if(mod(k,int(nk_int/10)).eq.0) write(6,'(i3,a,i3,a)',advance='NO'),pe_id,'-', int(k/(nk_int/10))*10,'%'

        if(compute_k(k)) then
          k_int=xk_int(:,k)
          time_interpolate(1)=io_time()
          call interp_on_k_after_q(k_int, irvec, xq_int(1,iqph),irvec_q,ndegen,ndegen_q, &
            num_wann,nmodes, ham_r ,nrpts,nrpts_q, g_int,g_int_q,g_op_r,num_kpts, nq, &
            eig_int,eig_int_q) 

          time_interpolate(2)=time_interpolate(2)+io_time()-time_interpolate(1)
          time_transf_g(1)=io_time()
          call transf_gcart_normal_modes_basis(num_wann,nmodes,&
            zz_interp(1,1,iq-iqph_start_buf),g_int,g_mu)


          time_transf_g(2)=time_transf_g(2)+io_time()-time_transf_g(1)

          time_lwcalc(1)=io_time()
          !write(6,*) 'gmu_main: ', g_mu(1,1,1)
          if (.not.bandres_lw) call calculate_linewidths(sigma_min,nsigma,dsigma,ngauss,num_wann,nmodes,nk_int,&
            beta,eig_int,eig_int_q,w_interp(1,iq-iqph_start_buf),g_mu,efermi_calc,noncolin,wk(k))
          if (bandres_lw) call calculate_res_linewidths(sigma_min,nsigma,dsigma,ngauss,num_wann,nmodes,nk_int,&
            beta,eig_int,eig_int_q,w_interp(1,iq-iqph_start_buf),g_mu,efermi_calc,noncolin,wk(k))

          time_lwcalc(2)=time_lwcalc(2)+io_time()-time_lwcalc(1)
        end if
      enddo !loop on k points
      if (bandres_lw) then  
        if(parallel_on_k)&
          call comms_reduce(gamma_allen_res(1,1,1,1),nsigma*nmodes*num_wann*num_wann, 'SUM')
      else
        if(parallel_on_k)&
          call comms_reduce(gamma_allen(1,1),nsigma*nmodes, 'SUM')
        if(parallel_on_k)&
          call comms_reduce(gamma_se(1,1),nsigma*nmodes, 'SUM')
        if(parallel_on_k)&
          call comms_reduce(gamma_fermi(1,1),nsigma*nmodes, 'SUM')
        if(parallel_on_k)&
          call comms_reduce(double_delta(1), nsigma, 'SUM')
      end if
      !call comms_reduce(w_interp(1,1), nmodes*nq_buffer, 'SUM') !DISCUSS W GUGLIELMO

      if( (ionode.and.parallel_on_k) .or. (.not.parallel_on_k)   )then
        !
        ! I exclude Gamma since it makes no sense
        !
        if(dabs(xq_int(1,iqph)).gt.1.d-6.or.dabs(xq_int(2,iqph)).gt.1.d-6.or.&
          dabs(xq_int(3,iqph)).gt.1.d-6) then
          if (.not.bandres_lw) then
            if(noncolin) then
              do mu=1,nmodes
                lambda(:,mu)=gamma_allen(:,mu)/w_interp(mu,iq-iqph_start_buf)/&
                  w_interp(mu,iq-iqph_start_buf)/dosef(:)/2.0*ryd2eV
                if (w_interp(mu,iq-iqph_start_buf).lt.0.002) lambda(:,mu)=0.d0
              enddo
            else
              ! corrected with davide 28/06/2018 (see also Paolo Barone remark).
              do mu=1,nmodes
                lambda(:,mu)=gamma_allen(:,mu)/w_interp(mu,iq-iqph_start_buf)/&
                  w_interp(mu,iq-iqph_start_buf)/dosef(:)/2.d0*ryd2eV
                if (w_interp(mu,iq-iqph_start_buf).lt.0.002) lambda(:,mu)=0.d0
              enddo
            endif

            gamma_allen=gamma_allen*pi/2.d0 *conv_factor_lw
            gamma_se   =gamma_se*pi/2.d0    *conv_factor_lw
            gamma_fermi=gamma_fermi*pi/2    *conv_factor_lw    !it is not be 4*pi since weights are normed at 2

          else
            do mu=1,nmodes
              do i=wan_start,wan_end
                do j=wan_start,wan_end
                  lambda_res(:,mu,i,j)=gamma_allen_res(:,mu,i,j)/w_interp(mu,iq-iqph_start_buf)/&
                    w_interp(mu,iq-iqph_start_buf)/dosef(:)/2.0*ryd2eV
                end do
              end do
            enddo

            gamma_allen_res=gamma_allen_res*pi/2.d0 *conv_factor_lw
          end if
          !
          ! Write out the results   (in a single file, excluding the Gamma point)
          !
          if(out2json)then
            call json_linewidth()
          end if

          write(ilambdaunit,'("#       q=[",3f12.8,"]    wq= ",1f12.8)') (xq_int(i,iqph),i=1,3), wq_int(iqph)
          do mu=1,nmodes
            write(ilambdaunit, '("#  mode number",1i4,"  frequency(meV)=",1f14.8," = ",1f14.8," (cm^-1)")')&
              mu, w_interp(mu,iq-iqph_start_buf)*1000.d0,&
              w_interp(mu,iq-iqph_start_buf)/ryd2ev*ryd2cm1
            do isigma=1,nsigma
              degauss=sigma_min+(isigma-1)*dsigma	
              if (.not.bandres_lw)    then
                write(ilambdaunit,'(8f14.8)') degauss,gamma_allen(isigma,mu), &
                  gamma_se(isigma,mu), gamma_fermi(isigma,mu),lambda(isigma,mu),&
                  double_delta(isigma),dosef(isigma),efermi_calc(isigma)
              else
                write(ilambdaunit,'(3f14.8)') degauss, dosef(isigma),efermi_calc(isigma)
                do i=wan_start,wan_end
                  do j=wan_start,wan_end
                    write(ilambdaunit,'(2i4,2f14.8)') i,j,gamma_allen_res(isigma,mu,i,j),lambda_res(isigma,mu,i,j)
                  end do
                end do
              end if
            enddo
          enddo
        else
          call warning('compute_linewidth',"Linewidth at gamma are disabled ",1)
        end if
      endif
    enddo  !en loop over nq_int
    !endif
  end subroutine compute_linewidth


  subroutine json_linewidth()
    use computing_var, only:jsonunit

    !use input_param, only : dsigma,degauss, ngauss,sigma_min,thr_compute_k, &
    !nsigma, efermi,ef_from_input, read_modes,real_lattice,recip_lattice, &
    !beta,Fourier_interp_dyn,conv_factor_lw,diel,wan_start,wan_end,bandres_lw

    use input_param, only : dsigma,degauss,sigma_min,nsigma,bandres_lw
    use kq_points
    use computing_var 
    use espresso_dynamical_matrix
    use w90_constants, only: twopi,dp
    use to_json, only: array_to_json
    use parallel_var, only :  idx_q_pp

    CHARACTER(len=256)             :: str
    real(dp), allocatable :: r_tmp(:)
    allocate(r_tmp(nsigma))
    do isigma=1,nsigma
      r_tmp(isigma)=sigma_min+(isigma-1)*dsigma	
    enddo


    WRITE( str, '(i8)')iqph
    WRITE( jsonunit, '(2x,a,a,a,":{")') '"',TRIM(ADJUSTL(str)),'"'
    !----------------------------------------
    WRITE(jsonunit,'(4x,A)') '"xq":'
    call array_to_json(xq_int(:,iqph)*celldm(1)/twopi,jsonunit,4,.false.)
    WRITE(jsonunit,'(4x,A)') '"xq_frac":'
    call array_to_json(xq_int(:,iqph),jsonunit,4,.false.)
    WRITE( jsonunit, '(4x,a,es13.6,",")') '"wq": ',wq_int(iqph)
    WRITE(jsonunit,'(4x,A)') '"T":'
    call array_to_json(r_tmp(:),jsonunit,4,.false.)

    WRITE(jsonunit,'(4x,A)') '"double_delta":'
    call array_to_json(double_delta(:),jsonunit,4,.false.)
    WRITE(jsonunit,'(4x,A)') '"dosef":'
    call array_to_json(dosef(:),jsonunit,4,.false.)
    WRITE(jsonunit,'(4x,A)') '"efermi_calc":'
    call array_to_json(efermi_calc(:),jsonunit,4,.false.)

    do mu=1,nmodes
      WRITE( str, '(i8)')mu
      WRITE( jsonunit, '(4x,a,a,a,":{")') '"',TRIM(ADJUSTL(str)),'"'

      if (.not.bandres_lw)    then
        WRITE( jsonunit, '(6x,a,es13.6,",")') '"freq": ',w_interp(mu,iq-iqph_start_buf)*1000.d0

        WRITE(jsonunit,'(6x,A)') '"gamma_allen":'
        call array_to_json(gamma_allen(:,mu),jsonunit,6,.false.)
        WRITE(jsonunit,'(6x,A)') '"gamma_se":'
        call array_to_json(gamma_se(:,mu),jsonunit,6,.false.)
        WRITE(jsonunit,'(6x,A)') '"gamma_fermi":'
        call array_to_json(gamma_fermi(:,mu),jsonunit,6,.false.)
        WRITE(jsonunit,'(6x,A)') '"lambda":'
        call array_to_json(lambda(:,mu),jsonunit,6,.true.)

        !call array_to_json(&
        !(/gamma_allen(isigma,mu), &
        !gamma_se(isigma,mu), gamma_fermi(isigma,mu),lambda(isigma,mu),&
        !double_delta(isigma),dosef(isigma),efermi_calc(isigma) &
        !/),jsonunit,6,isigma.eq.nsigma)
      else


        do isigma=1,nsigma
          degauss=sigma_min+(isigma-1)*dsigma	

          WRITE( str, '(es13.6)')degauss
          WRITE( jsonunit, '(6x,a,a,a,":")') '"',TRIM(ADJUSTL(str)),'"'
          call array_to_json(gamma_allen_res(isigma,mu,:,:),jsonunit,6,isigma.eq.nsigma)

          !write(ilambdaunit,'(3f14.8)') degauss, dosef(isigma),efermi_calc(isigma)
          !do i=wan_start,wan_end
          !do j=wan_start,wan_end
          !write(ilambdaunit,'(2i4,2f14.8)') i,j,gamma_allen_res(isigma,mu,i,j),lambda_res(isigma,mu,i,j)
          !end do
          !end do

        enddo
      end if

      if( mu.eq.nmodes)then
        WRITE(jsonunit,'(4x,"}")') 
      else
        WRITE(jsonunit,'(4x,"},")') 
      endif
    enddo
    if (iqph.eq.nq_int)then
      WRITE(jsonunit,'(2x,"}")') 
      WRITE(jsonunit,'("}")') 
    else
      WRITE(jsonunit,'(2x,"},")') 
    end if 

    !int_tmp = 0
    !do isigma=1,size(temp_list)
    !do idx_ef=1,SIZE(ef_shift_list) !loop on ef_shift
    !ef = efermi_calc(isigma)+ef_shift_list(idx_ef)

    !int_tmp =  int_tmp + 1


    !WRITE(ioresp,'("{")') 
    !WRITE( ioresp, '(2x,a,i4,a,":{")') '"',int_tmp,'"'
    !!----------------------------------------
    !WRITE(ioresp,'(4x,A)') '"xq":'
    !call array_to_json(xq_r*celldm(1)/tpi,ioresp,4,.false.)
    !WRITE(ioresp,'(4x,A)') '"xq_frac":'
    !call array_to_json(xq_r,ioresp,4,.false.)
    !WRITE( ioresp, '(4x,a,i8,",")') '"mesh": ',nk_int
    !WRITE( ioresp, '(4x,a,es13.6,",")') '"smear": ',temp_list(isigma)
    !WRITE( ioresp, '(4x,a,es13.6,",")') '"ef": ',ef
    !!----------------------------------------
    !WRITE(ioresp,'(2x,A,3es13.6)') '"g":{'
    !DO na = 1, nat 
    !WRITE(label,'(I3,A)') na, atm(ityp(na))
    !WRITE(ioresp,'(6x,A)') '"'//TRIM(ADJUSTL(label))//'":'
    !call array_to_json(vect(:,na),ioresp,6,na.eq.nat)
    !ENDDO
    !WRITE(ioresp,'(2x,"},")') 
    !!----------------------------------------
    !WRITE(ioresp,'(4x,A,3es13.6)') '"g_nosym":{'
    !DO na = 1, nat 
    !WRITE(label,'(I3,A)') na, atm(ityp(na))
    !WRITE(ioresp,'(6x,A)') '"'//TRIM(ADJUSTL(label))//'":'
    !call array_to_json(ef_op(isigma,idx_ef,3*(na-1)+1:3*na,1),ioresp,6,na.eq.nat)
    !ENDDO
    !!----------------------------------------
    !if((isigma.eq.SIZE(temp_list)).and.(idx_ef.eq.SIZE(ef_shift_list)))then
    !WRITE(ioresp,'(4x,"}")') 
    !else
    !WRITE(ioresp,'(4x,"},")') 
    !endif
    !WRITE(ioresp,'(2x,"}")') 

    !WRITE(ioresp,'("}")') 

    !END DO
    !END DO



  end subroutine json_linewidth




  subroutine collect_file_linewidth()
    use computing_var, only:idynunit,ilambdaunit,ilambdavunit,jsonunit
    use io_var, only :  collect_file,delete_file,stdout,exst
    use input_param, only : read_modes,Fourier_interp_dyn, &
      interp_dyn_file, prefix, interp_mode_file,bandres_lw,out2json
    use computing_var, only:idynunit,ilambdaunit
    use parallel_var, only: ionode,nproc,nd_str,nd_fmt
    use io_var, only : io_file_unit
    use w90_comms, only : comms_barrier

    integer :: iproc,coll_unit
    character (len=256) :: FNAME_in,FNAME_out


    call comms_barrier()

    if(.not.Fourier_interp_dyn.and.read_modes) &
      call closefile_interp_modes(interp_mode_file)

    if(ionode)then

      FNAME_out=trim(adjustl(prefix))//'_lambda.d'
      if (bandres_lw) FNAME_out=trim(adjustl(prefix))//'_lambda_res.d'
      WRITE(stdout,'(5x,"output file: ",a)')FNAME_out
      call delete_file(FNAME_out)



      do iproc=1,nproc
        WRITE( nd_str, nd_fmt ) iproc



        FNAME_in= trim(adjustl(prefix))//'_lambda.pe_'//trim(adjustl(nd_str))//'.d'

        INQUIRE( FILE=TRIM(FNAME_in), EXIST=exst )
        IF( exst ) THEN

          !WRITE(stdout,'(5x,"Collecting from: ",a)')FNAME_in
          call collect_file(FNAME_in,FNAME_out,0)
        ENDIF

      enddo


      !If put in the same loop, deleting might happens before copying
      do iproc=1,nproc
        WRITE( nd_str, nd_fmt ) iproc

        FNAME_in= trim(adjustl(prefix))//'_lambda.pe_'//trim(adjustl(nd_str))//'.d'
        call delete_file(FNAME_in)

      enddo


      if(out2json) then

        FNAME_out=trim(adjustl(prefix))//'_lambda.json'
        if (bandres_lw) FNAME_out=trim(adjustl(prefix))//'_lambda_res.json'
        WRITE(stdout,'(5x,"output file: ",a)')FNAME_out
        call delete_file(FNAME_out)


        jsonunit=io_file_unit()
        open(unit=jsonunit,file=trim(adjustl(FNAME_out)),&
          status='unknown',form='formatted')
        WRITE(jsonunit,'("{")') 
        close(jsonunit)

        do iproc=1,nproc
          WRITE( nd_str, nd_fmt ) iproc



          FNAME_in= trim(adjustl(prefix))//'_lambda.pe_'//trim(adjustl(nd_str))//'.json'

          INQUIRE( FILE=TRIM(FNAME_in), EXIST=exst )
          IF( exst ) THEN

            !WRITE(stdout,'(5x,"Collecting from: ",a)')FNAME_in
            call collect_file(FNAME_in,FNAME_out,0)
          ENDIF

        enddo


        !If put in the same loop, deleting might happens before copying
        do iproc=1,nproc
          WRITE( nd_str, nd_fmt ) iproc

          FNAME_in= trim(adjustl(prefix))//'_lambda.pe_'//trim(adjustl(nd_str))//'.json'
          call delete_file(FNAME_in)

        enddo

      end if

    end if


  end subroutine collect_file_linewidth

  subroutine closefile_linewidth()
    use computing_var, only:idynunit,ilambdaunit,ilambdavunit,jsonunit

    close(idynunit)
    close(ilambdaunit)
    close(ilambdavunit)
    close(jsonunit)

  end subroutine closefile_linewidth






  subroutine deallocate_linewidth()
    use espresso_dynamical_matrix
    use computing_var
    use control_flags, only :  compute_k
    use input_param, only : read_modes,Fourier_interp_dyn,bandres_lw
    implicit none 

    deallocate(gamma_allen,gamma_se,gamma_fermi)
    if (bandres_lw) deallocate(gamma_allen_res,lambda_res)
    deallocate(lambda)
    deallocate(double_delta)
    deallocate(fermi_k,fermi_q)
    deallocate(dosef)
    deallocate(compute_k)
    deallocate(efermi_calc)

    deallocate(w_interp)
    deallocate(zz_interp)

    if(.not.read_modes.or.Fourier_interp_dyn) deallocate(dyn_interp)

  end  subroutine deallocate_linewidth




end Module linewidth


