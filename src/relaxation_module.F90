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
!   the  electron relaxation time at point k 
!
Module relaxation
  use w90_constants, only :dp
  implicit none
  REAL(kind=dp), ALLOCATABLE    :: Imel_se(:,:,:), tau_el(:,:,:),delta_se(:,:,:)
  REAL(kind=dp), ALLOCATABLE    :: fermi_k(:), fermi_q(:),bose_q(:)
contains





  subroutine openfile_relaxation()
    use input_param, only : read_modes,Fourier_interp_dyn, &
      interp_dyn_file, prefix, interp_mode_file,&
      theta,nsigma,  sigma_max,  sigma_min,ngauss,nsigma
    use kq_points,only :nk_int,nq_int
    use espresso_dynamical_matrix, only :  noncolin
    use computing_var, only:idynunit,iltunit,ikcnt,taunit
    use parallel_var, only:nd_nmbr
    use io_var, only : io_file_unit,error,stdout
    implicit none
    CHARACTER(LEN=1024)::ikstr
    CHARACTER(LEN=1024)::format_ik

    if(noncolin) then
      call error('epiq.F90', 'Not yet implemented for non collinear case',1)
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


    write(stdout,*)
    write(stdout,*) '#--------- Header of output file --------'
    write(stdout,*) '#'
    write(stdout,*) '# linewidth, units = meV; relaxation, units= ps'
    write(stdout,*) '#-----------------------------------------------------------------------------'
    write(stdout,*)


    if(.not.Fourier_interp_dyn) then
      !
      ! open file with interpolated phonon eigenmodes (reading)
      !
      if(read_modes) then
        !idynunit=io_file_unit()
        !open(unit=idynunit,file=trim(adjustl(interp_mode_file)),&
          !status='unknown',form='formatted')
        !rewind(idynunit)
        call openfile_interp_modes(idynunit,interp_mode_file)
      else
        idynunit=io_file_unit()
        open(unit=idynunit,file=trim(adjustl(interp_dyn_file)),&
          status='unknown',form='formatted')
        rewind(idynunit)
      endif
    endif
    open(unit=taunit, file='tau.dat',status='unknown'&
         ,form='formatted')
    !
    ! eig_int and eig_int_q are in eV
    ! g_int is in eV/bohr
    !

    !
    ! open file with results (writing)
    !
    do ikcnt=1,nk_int
      iltunit(ikcnt)=io_file_unit()
      if (ikcnt.lt.10) then
        format_ik="(I1)"
      elseif (ikcnt.ge.10.and.ikcnt.lt.100) then
        format_ik="(I2)"
      elseif (ikcnt.ge.100.and.ikcnt.lt.1000) then
        format_ik="(I3)"
      elseif (ikcnt.ge.1000.and.ikcnt.lt.10000) then
        format_ik="(I4)"
      end if
      write(ikstr,format_ik) ikcnt
      open(unit=iltunit(ikcnt),file= &
        trim(adjustl(prefix))//'_relaxation.pe_'//trim(adjustl(ikstr))//'.d',&
        status='unknown',form='formatted')
      rewind(iltunit(ikcnt))
    end do
  end subroutine openfile_relaxation





  subroutine closefile_relaxation()
    use computing_var, only:idynunit,iltunit,ikcnt
    use kq_points, only:nk_int
    use input_param, only : read_modes,Fourier_interp_dyn,interp_mode_file

    close(idynunit)
    do ikcnt=1,nk_int
      close(iltunit(ikcnt))
    end do


    if(.not.Fourier_interp_dyn.and.read_modes) &
      call closefile_interp_modes(interp_mode_file)

  end subroutine closefile_relaxation







  subroutine allocate_relaxation()

    use input_param, only : nsigma,read_modes,Fourier_interp_dyn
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

    allocate(iltunit(nk_int))
    allocate(tau_el(nk_int,nsigma,num_wann))
    allocate(Imel_se(nk_int,nsigma,num_wann))
    allocate(delta_se(nk_int,nsigma,num_wann))
    allocate(w_interp(nmodes,nq_buffer))
    allocate(zz_interp(nmodes,nmodes,nq_buffer))
    allocate(fermi_k(num_wann),fermi_q(num_wann),bose_q(nmodes)) !these are used inside calculate_el_lifetime

  end  subroutine allocate_relaxation








  subroutine deallocate_relaxation()
    use espresso_dynamical_matrix
    use computing_var
    use input_param, only : read_modes,Fourier_interp_dyn
    implicit none 
    deallocate(tau_el)
    deallocate(Imel_se)
    deallocate(delta_se)
    deallocate(fermi_k,fermi_q,bose_q)
    deallocate(dosef)
    deallocate(efermi_calc)

    deallocate(w_interp)
    deallocate(zz_interp)

    if(.not.read_modes.or.Fourier_interp_dyn) deallocate(dyn_interp)

  end  subroutine deallocate_relaxation









  subroutine compute_relaxation()
    use io_var, only :  stdout
    use input_param, only : dsigma,degauss, ngauss,sigma_min, &
      nsigma, efermi,ef_from_input, read_modes,real_lattice,recip_lattice, &
      beta,Fourier_interp_dyn,conv_factor_lw,wan_start,wan_end,Nqlt,diel,wan_lt,fdos_only
    use computing_var 
    use parallel_var, only :  idx_q_pp,pe_id,nd_nmbr,&
      best_parall_k_VS_q,idx_k_pp,idx_k2_pp,ionode,nproc
    use cpu_timing
    use kq_points
    use io_var, only : io_time
    use w90_constants, only : pi,twopi,ryd2ev, bohr
    use wannier_window, only :  num_wann
    use espresso_dynamical_matrix
    use dielectric 
    use wannier_window
    use quter_standalone, only : quter, fftinterp_mat2, impose_asr2
    use utility, only : utility_frac_to_cart, transf_gcart_normal_modes_basis
    use w90_comms, only : comms_reduce,comms_array_split

    implicit none
    real(kind=dp)::hbar,delta_q(nq_int),eigk_int(num_wann,nk_int),g_print(nmodes)
    logical ::parallel_on_k
    integer :: ik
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
    do ikcnt=1,nk_int
      do i=1,num_wann
        do isigma=1,nsigma
          Imel_se(ikcnt,isigma,i)= 0.0d0
          delta_se(ikcnt,isigma,i)= 0.0d0
          tau_el(ikcnt,isigma,i)= 0.0d0
        end do 
      end do
    end do
    call best_parall_k_VS_q(parallel_on_k,nq_int,idx_q_pp,nk_int,idx_k_pp,&     
      nk_int_ph,idx_k2_pp)                                                       

    if(.not.parallel_on_k)then
      call comms_array_split(nq_int, counts, displs)
      nq_buffer=min(nq_buffer,counts(pe_id))
    endif


    do iq=1,size(idx_q_pp)
      iqph=idx_q_pp(iq)
      delta_q(iqph)=sqrt(xq_int(1,iqph)**2+xq_int(2,iqph)**2+xq_int(3,iqph)**2)
      if (diel) then
        call diel_matr(xq_int(1,iqph),diel_term)
      endif

      !write(stdout,*) 'qpoint: ', xq_int(1,iqph),xq_int(2,iqph),xq_int(3,iqph) bisogna capire come fare per il parallelo. 
      !write(stdout,*) 'qself: ', q_self(1),q_self(2),q_self(3), ' and qrad: ', q_rad
      !if (((xq_int(1,iqph)-q_self(1))**2+(xq_int(2,iqph)-q_self(2))**2+(xq_int(3,iqph)-q_self(3))**2)**0.5.le.q_rad) then
      !  write(stdout,*) 'qpoint inside radius: ', xq_int(1,iqph),xq_int(2,iqph),xq_int(3,iqph)
      write(stdout,*) 'starting q: ',iqph,'/',size(idx_q_pp)
      write(stdout,*) xq_int(1,iqph),xq_int(2,iqph),xq_int(3,iqph)
      !write(6,'(3x)',advance='NO')

    if(mod(iq-1,nq_buffer).eq.0) then
        time_read_dynmat(1)=io_time()
        iqph_start_buf=iq-1

        if(Fourier_interp_dyn) then
          do iqs=1,min(nq_buffer,size(idx_q_pp)+1-iq)
            iqs_idx = idx_q_pp(iq+iqs-1)
            !   if (iqs_idx<=nq)then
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
            !  end if
          enddo


        elseif(.not.Fourier_interp_dyn.and.read_modes) then
          call read_interp_modes(iqph,nq_buffer,nq_int,nat,w_interp,&
            zz_interp,xq_int,amass,celldm,ntyp,ityp,real_lattice,idynunit) 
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
      call interp_on_q_imel(xq_int(1,iqph),irvec_q,ndegen_q, &
                num_wann,nmodes, nrpts,nrpts_q, g_int_q,g_op_r,nq, &
                eig_int_q,w_interp(1,iq-iqph_start_buf))
      time_interpolate(2)=time_interpolate(2)+io_time()-time_interpolate(1)

      DO ik=1,size(idx_k_pp)
        ikcnt = idx_k_pp(ik)
        if (parallel_on_k) then
          if(mod(ikcnt,int(nk_int/10)).eq.0) write(6,'(i3,a,i3,a)',advance='NO') pe_id,'-', int(ikcnt/(nk_int/10))*10,'%'
        end if
        k_int=xk_int(:,ikcnt)
        time_interpolate(1)=io_time()
       !write(stdout,*) 'test1',ik
        call interp_on_k_after_q_imel(k_int, irvec, xq_int(1,iqph),irvec_q,ndegen,ndegen_q, &
          num_wann,nmodes, ham_r ,nrpts,nrpts_q, g_int,g_int_q,g_op_r,num_kpts, nq, &
          eig_int,eig_int_q,w_interp(1,iq-iqph_start_buf))
          !write(*,*) 'eig_int:', eig_int
        eigk_int(:,ikcnt)=eig_int(:)
       if (g_flag) cycle
       if (abs(xq_int(1,iqph)).lt.1.0e-6) then
       if (abs(xq_int(2,iqph)).lt.1.0e-6) then
       if (abs(xq_int(3,iqph)).lt.1.0e-6) then
        cycle
       end if
       end if
       end if



        time_interpolate(2)=time_interpolate(2)+io_time()-time_interpolate(1)
        time_transf_g(1)=io_time()
        call transf_gcart_normal_modes_basis(num_wann,nmodes,&
          zz_interp(1,1,iq-iqph_start_buf),g_int,g_mu)


        time_transf_g(2)=time_transf_g(2)+io_time()-time_transf_g(1)

        time_lwcalc(1)=io_time()
        !write(stdout,*) 'delta_q main: ',delta_q(iqph)
        !g_print(:)=0d0
        !do nu=1,nmodes
        !do i=2,4
        !do j=2,4
        !write(*,*) g_mu(i,j,nu)
        !g_print(nu)=g_print(nu)+real(g_mu(i,j,nu))**2+aimag(g_mu(i,j,nu))**2
        !end do
        !end do
        ! g_print(nu)=1./0.5291772490*sqrt(2*mass(a.u.)*g_print(nu)/3)
        !end do
        !open(12,file='g.dat',status='unknown',position='append')
        !write(12,*) (w_interp(nu,1), nu=1,6)
        !write(12,*) (g_print(nu), nu=1,6)
        !close(12)
        call calculate_el_relaxation(ikcnt,sigma_min,nsigma,dsigma,ngauss,num_wann,nmodes,Nqlt,&
          beta,eig_int,eig_int_q,w_interp(1,iq-iqph_start_buf),g_mu,efermi_calc,delta_q(iqph))
        time_lwcalc(2)=time_lwcalc(2)+io_time()-time_lwcalc(1)
      enddo !loop on k points
        k_flag=.false.
      write(stdout,*) 'qpoints done (per task): ', iq,'/',size(idx_q_pp)
      !end if ! q condition
      do isigma=1,nsigma
        do i=wan_lt,wan_lt
          if (Imel_se(ikcnt,isigma,i).le.1.0E-12) then
            Imel_se(ikcnt,isigma,i)=0.0d0
          end if
        end do
        !write(stdout,*) 'isigma: ', isigma, 'HWHM main module: ', Imel_se(ikcnt,isigma,wan_start)
      end do

    enddo !en loop over nq_int

    if (.not.parallel_on_k)&
      call comms_reduce(Imel_se(1,1,1),nk_int*nsigma*num_wann,'SUM')
      call comms_reduce(delta_se(1,1,1),nk_int*nsigma*num_wann,'SUM')


    if( (ionode.and..not.parallel_on_k) .or. (parallel_on_k)   )then

      Imel_se(:,:,:)= Imel_se(:,:,:)*pi*conv_factor_lw !questa è la self energy
      hbar=0.1*6.582119569
      tau_el(:,:,:)= hbar/(2.*Imel_se(:,:,:))

      !
      ! Write out the results   (in a single file, excluding the Gamma point)
      !
      do ikcnt=1,nk_int
        write(iltunit(ikcnt),'("#       k=[",3f12.8,"]   ")') (xk_int(i,ikcnt),i=1,3)
        do isigma=1,nsigma
                degauss=sigma_min+(isigma-1)*dsigma	
          write(iltunit(ikcnt),*) 'degauss, dos_ef(isigma),efermi'
          write(iltunit(ikcnt),'(3f25.8)') degauss,dosef(isigma),efermi_calc(isigma)
          write(iltunit(ikcnt),*) '#     e_nk (eV),      Im(sigma) (meV),        tau_el (ps)' 
          do i=wan_lt,wan_lt
          if (isigma==1) then
          if (fdos_only) write(taunit,*) eigk_int(i,ikcnt),tau_el(ikcnt,isigma,i),delta_se(ikcnt,isigma,i)
          if (.not.fdos_only) write(taunit,*) eigk_int(i,ikcnt),tau_el(ikcnt,isigma,i),Imel_se(ikcnt,isigma,i),delta_se(ikcnt,isigma,i)
          end if 

            !       if ((Imel_se(ikcnt,isigma,i).gt.1e-6).and.(Imel_se(ikcnt,isigma,i).lt.1e6)) then
            if (.not.fdos_only) write(iltunit(ikcnt),'(3f20.8)') eigk_int(i,ikcnt), Imel_se(ikcnt,isigma,i),tau_el(ikcnt,isigma,i)
            !elseif (Imel_se(ikcnt,isigma,i).le.1e-6) then
            !        write(iltunit(ikcnt),*) eig_int(i), 'Gamma is 0, relaxation time is infty'
            !else
            !        write(iltunit(ikcnt),*) eig_int(i), 'Gamma is infty, relaxation time is 0'
            !end if
          enddo
        end do
      enddo

    endif
  end subroutine compute_relaxation


end Module relaxation


