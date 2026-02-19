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


Module double_resonant_raman
  use w90_constants, only :dp
  implicit none 
  INTEGER                       :: drr_spectrum_unit,drr_incoher_intensity_unit,drr_coher_intensity_unit
  REAL(kind=dp), ALLOCATABLE    ::  laser_freq_lst(:)
  REAL(kind=dp), ALLOCATABLE    ::  laser_broad_lst(:)
  !! laser_broad_lst(idelta) = 0.040916d0 * (laser_freq_lst(iomega)/2.d0 - 0.1645d0) * factgamma
  REAL(kind=dp), ALLOCATABLE    ::  xq_int_minus(:,:),w_interp_minus(:,:)
  COMPLEX(kind=dp), ALLOCATABLE :: Kmat_xx(:,:,:,:,:,:), Kmat_xy(:,:,:,:,:,:), Kmat_xz(:,:,:,:,:,:), &
    Kmat_yx(:,:,:,:,:,:), Kmat_yy(:,:,:,:,:,:), Kmat_yz(:,:,:,:,:,:), &
    Kmat_zx(:,:,:,:,:,:), Kmat_zy(:,:,:,:,:,:), Kmat_zz(:,:,:,:,:,:)
  COMPLEX(kind=dp), ALLOCATABLE :: &
    double_resonant_raman_xx(:,:,:,:), double_resonant_raman_xy(:,:,:,:), double_resonant_raman_xz(:,:,:,:), &
    double_resonant_raman_yx(:,:,:,:), double_resonant_raman_yy(:,:,:,:), double_resonant_raman_yz(:,:,:,:), &
    double_resonant_raman_zx(:,:,:,:), double_resonant_raman_zy(:,:,:,:), double_resonant_raman_zz(:,:,:,:)
  complex(kind=dp), ALLOCATABLE :: g_int_minus(:,:,:),g_mu_minus(:,:,:),zz_interp_minus(:,:,:), &
    dyn_interp_minus(:,:,:)
  REAL(kind=dp), ALLOCATABLE    ::  gammak(:,:)
  REAL(kind=DP)                 ::  gammakave, gammakavetot
  integer :: ilines
  logical, allocatable :: writekmat(:) 
  REAL(kind=dp) :: limit

contains


  subroutine allocate_resonant_raman()

    use input_param, only : read_modes,laser_nfreq,laser_nbroad,compute_gammak
    use computing_var !, only :numwann4
    use espresso_dynamical_matrix
    use wannier_window, only :  num_wann
    use kq_points
    use io_var, only: stdout
    use w90_comms, only:comms_allreduce,comms_array_split
    use parallel_var, only: pe_id,nproc
    implicit none 
    !external functions
    INTEGER                       :: dyn_buffer_size
    integer, dimension(nproc) :: counts,displs

    !
    !  Variable allocations
    !

    numwann4=num_wann**4

    allocate(g_int_minus(num_wann,num_wann,nmodes))
    allocate(g_mu_minus(num_wann,num_wann,nmodes))
    allocate(eig_int_minusq(num_wann))
    allocate(chi_int(num_wann,num_wann,3))
    allocate(chi_int_q(num_wann,num_wann,3))
    allocate(chi_int_minusq(num_wann,num_wann,3))
    allocate(Kmat_xx(laser_nfreq,laser_nbroad,8,numwann4,nmodes,nmodes))
    allocate(Kmat_xy(laser_nfreq,laser_nbroad,8,numwann4,nmodes,nmodes))
    allocate(Kmat_xz(laser_nfreq,laser_nbroad,8,numwann4,nmodes,nmodes))
    allocate(Kmat_yx(laser_nfreq,laser_nbroad,8,numwann4,nmodes,nmodes))
    allocate(Kmat_yy(laser_nfreq,laser_nbroad,8,numwann4,nmodes,nmodes))
    allocate(Kmat_yz(laser_nfreq,laser_nbroad,8,numwann4,nmodes,nmodes))
    allocate(Kmat_zx(laser_nfreq,laser_nbroad,8,numwann4,nmodes,nmodes))
    allocate(Kmat_zy(laser_nfreq,laser_nbroad,8,numwann4,nmodes,nmodes))
    allocate(Kmat_zz(laser_nfreq,laser_nbroad,8,numwann4,nmodes,nmodes))
    allocate(double_resonant_raman_xx(laser_nfreq,laser_nbroad,nmodes,nmodes))
    allocate(double_resonant_raman_xy(laser_nfreq,laser_nbroad,nmodes,nmodes))
    allocate(double_resonant_raman_xz(laser_nfreq,laser_nbroad,nmodes,nmodes))
    allocate(double_resonant_raman_yx(laser_nfreq,laser_nbroad,nmodes,nmodes))
    allocate(double_resonant_raman_yy(laser_nfreq,laser_nbroad,nmodes,nmodes))
    allocate(double_resonant_raman_yz(laser_nfreq,laser_nbroad,nmodes,nmodes))
    allocate(double_resonant_raman_zx(laser_nfreq,laser_nbroad,nmodes,nmodes))
    allocate(double_resonant_raman_zy(laser_nfreq,laser_nbroad,nmodes,nmodes))
    allocate(double_resonant_raman_zz(laser_nfreq,laser_nbroad,nmodes,nmodes))
    allocate(laser_freq_lst(laser_nfreq),laser_broad_lst(laser_nbroad))
    allocate(xq_int_minus(3,nq_int))

    allocate(writekmat(numwann4)) 
    allocate(gammak(num_wann,nk_int)) 

    gammak = 0.d0
    gammakave = 0.d0
    gammakavetot = 0.d0

    call comms_array_split(nq_int, counts, displs)
    nq_buffer=dyn_buffer_size(nq_int,nmodes,memory_dyn)
    nq_buffer=min(nq_buffer,counts(pe_id))
    write(stdout,'(5x,A,i6)') 'Buffer size for dynamical matrix is nq_buffer=',nq_buffer

    IF (compute_gammak) THEN
      !CALL MPI_Allreduce(nq_int, nq_tot, 1, MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
      nq_tot = nq_int
      call comms_allreduce(nq_tot, 1,'SUM')
    ENDIF


    allocate(w_interp(nmodes,nq_buffer))
    allocate(w_interp_minus(nmodes,nq_buffer))
    allocate(zz_interp(nmodes,nmodes,nq_buffer))
    allocate(zz_interp_minus(nmodes,nmodes,nq_buffer))
    if(.not.read_modes) allocate(dyn_interp(nmodes,nmodes,nq_buffer))
    if(.not.read_modes) allocate(dyn_interp_minus(nmodes,nmodes,nq_buffer))

  end  subroutine allocate_resonant_raman

  subroutine deallocate_resonant_raman()
    use espresso_dynamical_matrix
    use computing_var
    use input_param, only : read_modes,Fourier_interp_dyn,post_processing
    implicit none 

    if (.not.post_processing)then
      deallocate(laser_freq_lst,laser_broad_lst)
    end if
    deallocate(g_int_minus,g_mu_minus)
    deallocate(efermi_calc)
    deallocate(xq_int_minus)
    deallocate(eig_int_minusq)
    deallocate(w_interp,w_interp_minus)
    deallocate(zz_interp,zz_interp_minus)
    if(.not.Fourier_interp_dyn.and..not.read_modes) deallocate(dyn_interp,dyn_interp_minus)

    deallocate(double_resonant_raman_xx)
    deallocate(double_resonant_raman_xy)
    deallocate(double_resonant_raman_xz)
    deallocate(double_resonant_raman_yx)
    deallocate(double_resonant_raman_yy)
    deallocate(double_resonant_raman_yz)
    deallocate(double_resonant_raman_zx)
    deallocate(double_resonant_raman_zy)
    deallocate(double_resonant_raman_zz)

    deallocate(chi_int,chi_int_minusq,chi_int_q)
    deallocate(Kmat_xx)
    deallocate(Kmat_xy)
    deallocate(Kmat_xz)
    deallocate(Kmat_yx)
    deallocate(Kmat_yy)
    deallocate(Kmat_yz)
    deallocate(Kmat_zx)
    deallocate(Kmat_zy)
    deallocate(Kmat_zz)

  end  subroutine deallocate_resonant_raman

  subroutine openfile_resonant_raman()
    use io_var, only :  io_file_unit,error,open_file
    use input_param, only : read_modes,Fourier_interp_dyn, &
      prefix ,interp_dyn_file,interp_mode_file,read_modes,&
      verbosity
    use computing_var, only:idynunit,ilambdaunit,drr_diagr_unit
    use espresso_dynamical_matrix, only :  noncolin
    use parallel_var, only:nd_nmbr, ionode
    implicit none

    if(noncolin) then
      call error('openfile_resonant_raman', 'Not yet implemented for non collinear case',1)
    endif


    if(.not.Fourier_interp_dyn.and.read_modes) then

      call openfile_interp_modes(idynunit,interp_mode_file)

    elseif(.not.Fourier_interp_dyn.and..not.read_modes) then
      idynunit=io_file_unit()
      open(unit=idynunit,file=trim(adjustl(interp_dyn_file)),&
        status='unknown',form='formatted')
      rewind(idynunit)
    endif

    ilambdaunit=io_file_unit()
    open(unit=ilambdaunit,file= &
      trim(adjustl(prefix))//'_drr_mat_elem.pe_'//trim(adjustl(nd_nmbr))//'.d',&
      status='unknown',form='formatted')
    rewind(ilambdaunit)



    call open_file(drr_incoher_intensity_unit, trim(adjustl(prefix))//'_drr_intensity.pe_'//trim(adjustl(nd_nmbr))//'.d')
    rewind(drr_incoher_intensity_unit)

    call open_file(drr_coher_intensity_unit, trim(adjustl(prefix))//'_drr_coher_intensity.pe_'//trim(adjustl(nd_nmbr))//'.d')
    rewind(drr_coher_intensity_unit)

    if(ionode)then
      write(drr_coher_intensity_unit,'(A)')  "# iq wq qx qy qz mu nu omega_mu  omega_nu  I_munu(q)"
      write(drr_incoher_intensity_unit,'(A)')"# iq wq qx qy qz mu nu omega_mu  omega_nu  I_munu(q)"
    endif

    if(trim(verbosity).eq.'high')  then

      drr_diagr_unit=io_file_unit()
      open(unit=drr_diagr_unit,file= &
        trim(adjustl(prefix))//'_drr_diagrams_and_bands.pe_'//trim(adjustl(nd_nmbr))//'.d',&
        status='unknown',form='formatted')
      rewind(drr_diagr_unit)
      !write(ilambdaunit,*)  '# w_mu+wnu, |RR_xx|, |RR_xy|, |RR_xz|, |RR_yx|, |RR_yy|, |RR_yz|, |RR_zx|, |RR_zy|, |RR_zz|,', &
      !' mu, nu, q, qx, qy, qy, wq, omega, delta' 


      if(ionode)then
        write(drr_diagr_unit,*) &
          '# w_mu+wnu,',&
          ' K1_xx_ijlm, K1_xy_ijlm, K1_xz_ijlm, K1_yx_ijlm, K1_yy_ijlm, K1_yz_ijlm, K1_zx_ijlm, K1_zy_ijlm, K1_zz_ijlm,', &
          ' K2_xx_ijlm, K2_xy_ijlm, K2_xz_ijlm, K2_yx_ijlm, K2_yy_ijlm, K2_yz_ijlm, K2_zx_ijlm, K2_zy_ijlm, K2_zz_ijlm,', &
          ' K3_xx_ijlm, K3_xy_ijlm, K3_xz_ijlm, K3_yx_ijlm, K3_yy_ijlm, K3_yz_ijlm, K3_zx_ijlm, K3_zy_ijlm, K3_zz_ijlm,', &
          ' K4_xx_ijlm, K4_xy_ijlm, K4_xz_ijlm, K4_yx_ijlm, K4_yy_ijlm, K4_yz_ijlm, K4_zx_ijlm, K4_zy_ijlm, K4_zz_ijlm,', &
          ' K5_xx_ijlm, K5_xy_ijlm, K5_xz_ijlm, K5_yx_ijlm, K5_yy_ijlm, K5_yz_ijlm, K5_zx_ijlm, K5_zy_ijlm, K5_zz_ijlm,', &
          ' K6_xx_ijlm, K6_xy_ijlm, K6_xz_ijlm, K6_yx_ijlm, K6_yy_ijlm, K6_yz_ijlm, K6_zx_ijlm, K6_zy_ijlm, K6_zz_ijlm,', &
          ' K7_xx_ijlm, K7_xy_ijlm, K7_xz_ijlm, K7_yx_ijlm, K7_yy_ijlm, K7_yz_ijlm, K7_zx_ijlm, K7_zy_ijlm, K7_zz_ijlm,', &
          ' K8_xx_ijlm, K8_xy_ijlm, K8_xz_ijlm, K8_yx_ijlm, K8_yy_ijlm, K8_yz_ijlm, K8_zx_ijlm, K8_zy_ijlm, K8_zz_ijlm,', &
          ' band_i, band_j, band_l, band_m, mu, nu, q, qx, qy_ijlm, qy, wq, omega, delta'    
      endif

    endif
  end subroutine openfile_resonant_raman

  subroutine closefile_resonant_raman()
    use computing_var, only:idynunit,ilambdaunit,drr_diagr_unit
    use input_param, only :  verbosity
    use input_param, only : read_modes,Fourier_interp_dyn,interp_mode_file

    close(idynunit)
    close(ilambdaunit)
    close(drr_incoher_intensity_unit)
    close(drr_coher_intensity_unit)

    if(trim(verbosity).eq.'high')  &
      close(drr_diagr_unit)

    if(.not.Fourier_interp_dyn.and.read_modes) &
      call closefile_interp_modes(interp_mode_file)

  end subroutine closefile_resonant_raman

  subroutine collect_file_resonant_raman()
    use io_var, only :  collect_file,delete_file,stdout,exst
    use input_param, only : read_modes,Fourier_interp_dyn, &
      interp_dyn_file, prefix, interp_mode_file
    use parallel_var, only: ionode,nproc,nd_str,nd_fmt
    use io_var, only : io_file_unit
    use w90_comms, only : comms_barrier

    integer :: iproc,coll_unit
    character (len=256) :: FNAME_in,FNAME_out


    call comms_barrier()

    if(ionode)then

      FNAME_out=trim(adjustl(prefix))//'_drr_mat_elem.d'
      WRITE(stdout,'(5x,"output file: ",a)')FNAME_out
      call delete_file(FNAME_out)



      coll_unit=io_file_unit()
      open(unit=coll_unit,file= FNAME_out,status='unknown',form='formatted')
      write(coll_unit,'("#",19(8x,A,4x))')  'w_mu+wnu', '|RR_xx|', '|RR_xy|', '|RR_xz|', '|RR_yx|', &
        '|RR_yy|', '|RR_yz|', '|RR_zx|', '|RR_zy|', '|RR_zz|', &
        'mu', 'nu', 'q', 'qx', 'qy', 'qy', 'wq', 'omega', 'delta' 
      close(coll_unit)


      do iproc=1,nproc
        WRITE( nd_str, nd_fmt ) iproc
        FNAME_in= trim(adjustl(prefix))//'_drr_mat_elem.pe_'//trim(adjustl(nd_str))//'.d'
        INQUIRE( FILE=TRIM(FNAME_in), EXIST=exst )
        IF( exst ) THEN

          !WRITE(stdout,'(5x,"Collecting from: ",a)')FNAME_in
          call collect_file(FNAME_in,FNAME_out,0)
        ENDIF
      enddo


      !If put in the same loop, deleting might happens before copying
      do iproc=1,nproc
        WRITE( nd_str, nd_fmt ) iproc
        FNAME_in= trim(adjustl(prefix))//'_drr_mat_elem.pe_'//trim(adjustl(nd_str))//'.d'
        call delete_file(FNAME_in)
      enddo

      !================================================================================


      FNAME_out=trim(adjustl(prefix))//'_drr_intensity.d'
      WRITE(stdout,'(5x,"output file: ",a)')FNAME_out
      call delete_file(FNAME_out)

      do iproc=1,nproc
        WRITE( nd_str, nd_fmt ) iproc
        FNAME_in= trim(adjustl(prefix))//'_drr_intensity.pe_'//trim(adjustl(nd_str))//'.d'
        INQUIRE( FILE=TRIM(FNAME_in), EXIST=exst )
        IF( exst ) THEN

          !WRITE(stdout,'(5x,"Collecting from: ",a)')FNAME_in
          call collect_file(FNAME_in,FNAME_out,0)
        ENDIF
      enddo


      !If put in the same loop, deleting might happens before copying
      do iproc=1,nproc
        WRITE( nd_str, nd_fmt ) iproc
        FNAME_in= trim(adjustl(prefix))//'_drr_intensity.pe_'//trim(adjustl(nd_str))//'.d'
        call delete_file(FNAME_in)
      enddo

      !================================================================================



      FNAME_out=trim(adjustl(prefix))//'_drr_coher_intensity.d'
      WRITE(stdout,'(5x,"output file: ",a)')FNAME_out
      call delete_file(FNAME_out)

      do iproc=1,nproc
        WRITE( nd_str, nd_fmt ) iproc
        FNAME_in= trim(adjustl(prefix))//'_drr_coher_intensity.pe_'//trim(adjustl(nd_str))//'.d'
        INQUIRE( FILE=TRIM(FNAME_in), EXIST=exst )
        IF( exst ) THEN

          !WRITE(stdout,'(5x,"Collecting from: ",a)')FNAME_in
          call collect_file(FNAME_in,FNAME_out,0)
        ENDIF
      enddo


      ! If put in the same loop, deleting might happens before copying
      do iproc=1,nproc
        WRITE( nd_str, nd_fmt ) iproc
        FNAME_in= trim(adjustl(prefix))//'_drr_coher_intensity.pe_'//trim(adjustl(nd_str))//'.d'
        call delete_file(FNAME_in)
      enddo


      !================================================================================

      !FNAME_out=trim(adjustl(prefix))//'_drr_diagrams_and_bands.d'
      !WRITE(stdout,'(5x,"output file: ",a)')FNAME_out
      !call delete_file(FNAME_out)

      !do iproc=1,nproc
        !WRITE( nd_str, nd_fmt ) iproc
        !FNAME_in= trim(adjustl(prefix))//'_drr_diagrams_and_bands.pe_'//trim(adjustl(nd_str))//'.d'
        !INQUIRE( FILE=TRIM(FNAME_in), EXIST=exst )
        !IF( exst ) THEN

          !!WRITE(stdout,'(5x,"Collecting from: ",a)')FNAME_in
          !call collect_file(FNAME_in,FNAME_out,0)
        !ENDIF
      !enddo


      !!If put in the same loop, deleting might happens before copying
      !do iproc=1,nproc
        !WRITE( nd_str, nd_fmt ) iproc
        !FNAME_in= trim(adjustl(prefix))//'_drr_diagrams_and_bands.pe_'//trim(adjustl(nd_str))//'.d'
        !call delete_file(FNAME_in)
      !enddo


    end if


  end subroutine collect_file_resonant_raman


  subroutine  init_resonant_raman_param ()
    use io_var, only :  stdout
    use input_param, only:laser_broad_min, laser_broad_max,laser_freq_min,laser_freq_max,&
      raman_type, laser_nfreq, laser_nbroad
    use kq_points, only : xq_int
    implicit none
    integer:: idelta,iomega

    laser_broad_min = laser_broad_min /  1000.d0
    laser_broad_max = laser_broad_max /  1000.d0
    laser_freq_min = laser_freq_min  / 1000.d0
    laser_freq_max = laser_freq_max  / 1000.d0   

    !
    ! define laser_freq_lst and laser_broad_lst
    !
    if(raman_type.eq."standard")then
      if(laser_nfreq.gt.1)then
        DO iomega = 1, laser_nfreq
          laser_freq_lst(iomega) = laser_freq_min + (laser_freq_max - laser_freq_min) * dfloat(iomega -1) / dfloat(laser_nfreq-1) 
        enddo
      else
        laser_freq_lst(1)= laser_freq_min
      end if

      if(laser_nbroad.gt.1)then
        DO idelta = 1, laser_nbroad
          laser_broad_lst(idelta) = laser_broad_min + (laser_broad_max - laser_broad_min) * dfloat(idelta -1) / dfloat(laser_nbroad-1)
        enddo
      else
        laser_broad_lst(1)= laser_broad_min
      end if
    elseif(raman_type.eq."carbon")then
      laser_nbroad = 1
      laser_nfreq = 1
      laser_freq_lst(1)= laser_freq_min
      laser_broad_lst(1)= laser_broad_min
    end if

    write(stdout,'(5x,a)') '================== Resonant Raman Parameter ======================='
    write(stdout,'(5x,a,2(1x,es13.7))') ' laser_freq_min,  laser_freq_max (eV) = ', laser_freq_min, laser_freq_max
    write(stdout,'(5x,a,1x,i6)') ' number of omega = ', laser_nfreq 
    write(stdout,'(5x,a,2(1x,es13.7))') ' laser_broad_min, laser_broad_max (eV) = ', laser_broad_min, laser_broad_max
    write(stdout,'(5x,a,1x,i6)') ' number of delta = ', laser_nbroad
    write(stdout,'(5x,a)') '-----------------------------------------------------------------'
 
    !
    ! Setting minus q
    !
    xq_int_minus=-xq_int

  end subroutine init_resonant_raman_param




  subroutine compute_resonant_raman()
    use input_param, only : degauss, ngauss,sigma_min,thr_compute_k,&
      laser_freq_min,laser_freq_max,laser_nfreq,verbosity,raman_type,laser_nbroad,read_modes,&
      modes_min,gw_correction,real_lattice,recip_lattice,fourier_interp_dyn,factgamma,&
      laser_broad_min,laser_broad_max,compute_gammak,system2d
    use computing_var 
    use parallel_var, only :  idx_q_pp,pe_id,&
      best_parall_k_VS_q,ionode,&
      loop_percentage,parallelize_index_array, nproc
    use cpu_timing
    use kq_points
    use io_var, only : io_time,stdout
    use w90_constants, only : pi,twopi,ryd2ev, bohr,dp,ev2cm_1,cmplx_0
    use espresso_dynamical_matrix
    use wannier_window
    use quter_standalone, only : quter, fftinterp_mat2, impose_asr2
    use utility, only : utility_frac_to_cart, transf_gcart_normal_modes_basis
    use w90_comms, only : comms_allreduce
    use header
    implicit none
    
    integer:: ii
    logical:: parallelized_on_k
    REAL(kind=dp)                 :: wmu_nu,Imunu,real_tmp
    complex(kind=dp)              :: Imunu_coher
    complex(kind=dp)              :: g_int_q(num_wann,num_wann,nmodes,nrpts)
    complex(kind=dp)              :: g_int_mq(num_wann,num_wann,nmodes,nrpts)

    time_read_dynmat(2)=0.0
    time_interpolate(2)=0.0
    time_transf_g(2)=0.0
#ifdef TIMING  
    time_fft_r2k_int(2)=0.0
    time_get_Uint(2)=0.0
    time_UgU(2)=0.0
    time_exponentials(2)=0.0
    time_matrix_vector(2)=0.0
#endif
    time_res_kernel(2)=0.0

    parallelized_on_k = .false.
    !do iqph=1,nq_int
    call parallelize_index_array(nq_int,idx_q_pp)
    call epiq_paragraph('Starting Raman calculation')
    write(stdout,'(5x,A,i6,a)') 'Around ',size(idx_q_pp),' q-points for each process'

    do iq=1,size(idx_q_pp)
      iqph=idx_q_pp(iq)
      if(ionode)&
        call loop_percentage('raman qmesh',iq,size(idx_q_pp))
        !call loop_percentage('raman qmesh',iq,size(idx_q_pp),1)

      !if(mod(iqph-1,nq_buffer).eq.0) then
      if(mod(iq-1,nq_buffer).eq.0) then
        time_read_dynmat(1)=io_time()
        iqph_start_buf=iq-1
        !iqph_start_buf=iqph-1
        if(.not.Fourier_interp_dyn.and.read_modes) then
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

        zz_interp_minus = conjg(zz_interp)
        w_interp_minus = w_interp

        time_read_dynmat(2)=time_read_dynmat(2)+io_time()-time_read_dynmat(1)

        !call mpi_barrier(MPI_COMM_WORLD,info)
      endif


      double_resonant_raman_xx = cmplx_0
      double_resonant_raman_xy = cmplx_0
      double_resonant_raman_xz = cmplx_0
      double_resonant_raman_yx = cmplx_0
      double_resonant_raman_yy = cmplx_0
      double_resonant_raman_yz = cmplx_0
      double_resonant_raman_zx = cmplx_0
      double_resonant_raman_zy = cmplx_0
      double_resonant_raman_zz = cmplx_0

      Kmat_xx = cmplx_0
      Kmat_xy = cmplx_0
      Kmat_xz = cmplx_0
      Kmat_yx = cmplx_0
      Kmat_yy = cmplx_0
      Kmat_yz = cmplx_0
      Kmat_zx = cmplx_0
      Kmat_zy = cmplx_0
      Kmat_zz = cmplx_0



      !!!!!! LORENZO minmodes is the low mode to be summes (remember to change
      !also in calculate kernel!!
      !modes_min = 1 ! graphene
      !modes_min = 7 ! bilayer


      !!!! LORENZO factgamma is the factor that multiplies the inverse lifetime gamma
      ! factgamma = 2.0



      call interp_g_and_chi_on_q(xq_int(1,iqph), irvec_q,ndegen_q, &
          num_wann,nmodes, nrpts, nrpts_q , g_int_q, g_int_mq, g_op_r,&
          num_kpts, nq, eig_int_q)

      DO k=1,nk_int      
        !if(ionode.and.parallelized_on_k)&
          !call loop_percentage('raman kmesh',k,nk_int,2)
        k_int=xk_int(:,k)


        time_interpolate(1)=io_time()


        call interp_g_and_chi_on_k_after_q(k_int, irvec, xq_int(1,iqph), irvec_q, ndegen, ndegen_q, &
          num_wann,nmodes, ham_r ,nrpts, nrpts_q , g_int, g_int_minus, g_int_q, g_int_mq, chi_int, chi_int_q, chi_int_minusq,& 
          gw_R_comm, num_kpts, nq, eig_int,eig_int_q, eig_int_minusq)


        !!!!!!!!!!!!! GW correction to interpolated electronic bands!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        if(gw_correction)then
          eig_int(:) = (eig_int(:) - efermi_calc(1)) * 1.18d0 + efermi_calc(1)
          eig_int_q(:) = (eig_int_q(:) - efermi_calc(1)) * 1.18d0 + efermi_calc(1)
          eig_int_minusq(:) = (eig_int_minusq(:) - efermi_calc(1)) *  1.18d0 + efermi_calc(1)
        end if


        !
        !
        !!!!!          write(*,'(4f15.8)') k_int(1), k_int(2), eig_int(1), eig_int(2)
        !!
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        !print*,       Kmat_xx,Kmat_xy,Kmat_xz,Kmat_yx,Kmat_yy,Kmat_yz,Kmat_zx,Kmat_zy,Kmat_zz,&
        !double_resonant_raman_xx, double_resonant_raman_xy, double_resonant_raman_xz, &
        !double_resonant_raman_yx, double_resonant_raman_yy, double_resonant_raman_yz, &
        !double_resonant_raman_zx, double_resonant_raman_zy, double_resonant_raman_zz, &
        !chi_int,chi_int_q,chi_int_minusq,laser_freq_lst,laser_broad_lst
        !print*,       chi_int,chi_int_q,chi_int_minusq,laser_freq_lst,laser_broad_lst


        time_interpolate(2)=time_interpolate(2)+io_time()-time_interpolate(1)

        time_transf_g(1)=io_time()
        call transf_gcart_normal_modes_basis(num_wann,nmodes,&
          zz_interp(1,1,iq-iqph_start_buf),g_int,g_mu)
        !zz_interp(1,1,iqph-iqph_start_buf),g_int,g_mu)

        call transf_gcart_normal_modes_basis(num_wann,nmodes,&
          zz_interp_minus(1,1,iq-iqph_start_buf),g_int_minus,g_mu_minus)
        !zz_interp_minus(1,1,iqph-iqph_start_buf),g_int_minus,g_mu_minus)

        time_transf_g(2)=time_transf_g(2)+io_time()-time_transf_g(1)

        time_res_kernel(1)=io_time()
        !if(raman_type.eq."standard")then
        call calculate_raman_kernel(nmodes,num_wann,&
          eig_int,eig_int_q,eig_int_minusq,&
          w_interp(:,iq-iqph_start_buf),w_interp_minus(:,iq-iqph_start_buf), &
          !w_interp(:,iqph-iqph_start_buf),w_interp_minus(:,iqph-iqph_start_buf), &
        g_mu,g_mu_minus,efermi_calc(1),nk_int,wk(k),modes_min)


        !elseif(raman_type.eq."carbon")then
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        !!!                     DEBUG: conical electron energies and conical phonons
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

        ! DEBUG  bmod = 4.0*pi / sqrt(3.0) / 2.46
        ! DEBUG  b1(1) = bmod*sqrt(3.0)*0.5
        ! DEBUG  b1(2) = bmod*0.5
        ! DEBUG  b1(3) = 0.0
        ! DEBUG  b2(1) = 0.0
        ! DEBUG  b2(2) = bmod
        ! DEBUG  b2(3) = 0.0

        ! DEBUG  Kpoint(1) = 4.0*pi/3.0/2.46
        ! DEBUG  Kpoint(2) = bmod
        ! DEBUG  Kpoint(3) = 0.0 

        ! DEBUG  F = 6.44
        ! DEBUG  Ph = 0.047235
        ! DEBUG  Ph0 = 0.15373934 !0.15127


        ! DEBUG  k_cart(1) = k_int(1)*b1(1) + k_int(2)*b2(1) - Kpoint(1) 
        ! DEBUG  k_cart(2) = k_int(1)*b1(2) + k_int(2)*b2(2) - Kpoint(2)
        ! DEBUG  k_cart(3) = 0.0

        ! DEBUG  q_cart(1) = xq_int(1,iqph)*b1(1) + xq_int(2,iqph)*b2(1) - Kpoint(1)
        ! DEBUG  q_cart(2) = xq_int(1,iqph)*b1(2) + xq_int(2,iqph)*b2(2) 
        ! DEBUG  q_cart(3) = 0.0


        ! DEBUG  kmod = sqrt(k_cart(1)*k_cart(1) + k_cart(2)*k_cart(2) + k_cart(3)*k_cart(3))

        ! DEBUG  kqmod = sqrt( (k_cart(1)+q_cart(1))*(k_cart(1)+q_cart(1)) + &
        ! DEBUG    (k_cart(2)+q_cart(2))*(k_cart(2)+q_cart(2)) + (k_cart(3)+q_cart(3))*(k_cart(3)+q_cart(3)))

        ! DEBUG  kminqmod = sqrt( (k_cart(1)-q_cart(1))*(k_cart(1)-q_cart(1)) + &
        ! DEBUG    (k_cart(2)-q_cart(2))*(k_cart(2)-q_cart(2)) + (k_cart(3)-q_cart(3))*(k_cart(3)-q_cart(3)))

        ! DEBUG  ! eig_int(1) = - F*kmod
        ! DEBUG  ! eig_int(2) = F*kmod
        ! DEBUG  ! eig_int_q(1) = -F*kqmod
        ! DEBUG  ! eig_int_q(2) = F*kqmod
        ! DEBUG  ! eig_int_minusq(1) = -F*kminqmod
        ! DEBUG  ! eig_int_minusq(2) = F*kminqmod

        ! DEBUG  qmod = sqrt( q_cart(1)*q_cart(1) + q_cart(2)*q_cart(2) + q_cart(3)*q_cart(3)  )

        ! DEBUG  !w_interp(:,iqph) = Ph0 !+ qmod*Ph 
        ! DEBUG  !w_interp_minus(:,iqph) = Ph0 !+ qmod*Ph

        ! DEBUG  !write(stdout,*) "!!!!!!!!!!!!! DEBUG !!!!!!!!!!!!!!!!"
        ! DEBUG  !write(stdout,*) "k = ", k_cart(1), " ", k_cart(2)," ", k_cart(3)
        ! DEBUG  !write(stdout,*) "q = ", q_cart(1), " ", q_cart(2) , " ",q_cart(3)
        ! DEBUG  !write(stdout,*) "kmod = ", kmod, " kqmod = ", kqmod, " kminqmod = ", kminqmod

        ! DEBUG  !write(stdout,*) "eig_int(1) = ", eig_int(1)
        ! DEBUG  !write(stdout,*) "w_interp(1,iqph) = ", w_interp(1,iqph)

        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

        !call calculate_raman_kernel_GW_redmodes(nmodes,num_wann,laser_nfreq,laser_freq_min,laser_freq_max,&
        !laser_nbroad,laser_broad_min,laser_broad_max,eig_int,eig_int_q,eig_int_minusq,&
        !w_interp(:,iq-iqph_start_buf),w_interp_minus(:,iq-iqph_start_buf), &
        !!w_interp(:,iqph-iqph_start_buf),w_interp_minus(:,iqph-iqph_start_buf), &
        !g_mu,g_mu_minus,efermi_calc(1),nk_int,wk(k),modes_min,factgamma)
        IF (compute_gammak) THEN
          degauss = sigma_min
          IF (SQRT(DOT_PRODUCT(xq_int(:,iqph),xq_int(:,iqph))) .gt. 1d-6) THEN
            CALL getgamma (gammak, gammakave,nk_int, nq_tot, nq_int, wq_int, k,&
              num_wann, nmodes, eig_int, eig_int_q,&
              w_interp(:,iq-iqph_start_buf), g_mu, degauss, ngauss, 1, 2, 0, pe_id,wk(k))
            !w_interp(:,iqph-iqph_start_buf), g_mu, degauss, ngauss, 1, 2, 0, pe_id,wk(k))
          ENDIF
          !ENDIF
        end if




        time_res_kernel(2)=time_res_kernel(2)+io_time()-time_res_kernel(1)

      enddo

      DO iomega = 1, laser_nfreq
        DO idelta = 1, laser_nbroad


          ! WARNING : Division by Omega_L is carried out in the post-processing

          DO i= 1,8

            do imu=modes_min,nmodes
              do inu=modes_min,nmodes
                DO ind_band=1,numwann4
                  double_resonant_raman_xx(iomega,idelta,imu,inu) = double_resonant_raman_xx(iomega,idelta,imu,inu) &
                    + Kmat_xx(iomega,idelta,i,ind_band,imu,inu)  
                  double_resonant_raman_xy(iomega,idelta,imu,inu) = double_resonant_raman_xy(iomega,idelta,imu,inu) &
                    + Kmat_xy(iomega,idelta,i,ind_band,imu,inu) 
                  double_resonant_raman_xz(iomega,idelta,imu,inu) = double_resonant_raman_xz(iomega,idelta,imu,inu) &
                    + Kmat_xz(iomega,idelta,i,ind_band,imu,inu)
                  double_resonant_raman_yx(iomega,idelta,imu,inu) = double_resonant_raman_yx(iomega,idelta,imu,inu) &
                    + Kmat_yx(iomega,idelta,i,ind_band,imu,inu)
                  double_resonant_raman_yy(iomega,idelta,imu,inu) = double_resonant_raman_yy(iomega,idelta,imu,inu) &
                    + Kmat_yy(iomega,idelta,i,ind_band,imu,inu)
                  double_resonant_raman_yz(iomega,idelta,imu,inu) = double_resonant_raman_yz(iomega,idelta,imu,inu) &
                    + Kmat_yz(iomega,idelta,i,ind_band,imu,inu)
                  double_resonant_raman_zx(iomega,idelta,imu,inu) = double_resonant_raman_zx(iomega,idelta,imu,inu) &
                    + Kmat_zx(iomega,idelta,i,ind_band,imu,inu)
                  double_resonant_raman_zy(iomega,idelta,imu,inu) = double_resonant_raman_zy(iomega,idelta,imu,inu) &
                    + Kmat_zy(iomega,idelta,i,ind_band,imu,inu)
                  double_resonant_raman_zz(iomega,idelta,imu,inu) = double_resonant_raman_zz(iomega,idelta,imu,inu) &
                    + Kmat_zz(iomega,idelta,i,ind_band,imu,inu)
                ENDDO ! inbnd
              ENDDO ! imu
            ENDDO ! inu
          ENDDO ! iele 

        ENDDO ! delta
      ENDDO ! omega





      DO iomega = 1, laser_nfreq
        !           omega = laser_freq_min + (laser_freq_max - laser_freq_min) * dfloat(iomega -1) / dfloat(laser_nfreq)

        DO idelta = 1, laser_nbroad
          !              delta = laser_broad_min + (laser_broad_max - laser_broad_min) * dfloat(idelta -1) / dfloat(laser_nbroad)

          if(raman_type.eq."carbon")then
            !!!!  PAOLA : delta computed from Pedro's formula
            !!!!! MULTIPLIED BY TWO THE INVERSE LIFETIME TO ACCOUNT FOR
            !ELECTRON-ELECTRON 
            laser_broad_lst(idelta) = 0.040916d0 * (laser_freq_lst(iomega)/2.d0 - 0.1645d0) * factgamma
          end if
          do imu=modes_min,nmodes
            do inu=modes_min,nmodes

              !wmu_nu = (w_interp(imu,iq-iqph_start_buf) + w_interp(inu,iq-iqph_start_buf))*ev2cm_1

                !(w_interp(imu,iqph-iqph_start_buf) + w_interp(inu,iqph-iqph_start_buf))*8065.5d0, &

              ! -----------------------v raman mat elem output v-----------------------------------------
              write(ilambdaunit,'(20E20.10,3I10,6f16.10)') &
                w_interp(imu,iq-iqph_start_buf)*ev2cm_1,w_interp(inu,iq-iqph_start_buf)*ev2cm_1, &
                double_resonant_raman_xx(iomega,idelta,imu,inu), &
                double_resonant_raman_xy(iomega,idelta,imu,inu), &
                double_resonant_raman_xz(iomega,idelta,imu,inu), &
                double_resonant_raman_yx(iomega,idelta,imu,inu), &
                double_resonant_raman_yy(iomega,idelta,imu,inu), &
                double_resonant_raman_yz(iomega,idelta,imu,inu), &
                double_resonant_raman_zx(iomega,idelta,imu,inu), &
                double_resonant_raman_zy(iomega,idelta,imu,inu), &
                double_resonant_raman_zz(iomega,idelta,imu,inu), &
                imu, inu, iqph, xq_int(1,iqph), xq_int(2,iqph), xq_int(3,iqph), wq_int(iqph), laser_freq_lst(iomega), laser_broad_lst(idelta)
              ! -----------------------^ raman mat elem output ^-----------------------------------------


              ! -----------------------v raman intensity output v-----------------------------------------

              Imunu = abs(double_resonant_raman_xx(iomega,idelta,imu,inu)) * abs(double_resonant_raman_xx(iomega,idelta,imu,inu)) +&
                abs(double_resonant_raman_xy(iomega,idelta,imu,inu)) * abs(double_resonant_raman_xy(iomega,idelta,imu,inu)) +&
                abs(double_resonant_raman_yx(iomega,idelta,imu,inu)) * abs(double_resonant_raman_yx(iomega,idelta,imu,inu)) +&
                abs(double_resonant_raman_yy(iomega,idelta,imu,inu)) * abs(double_resonant_raman_yy(iomega,idelta,imu,inu))
              if (.not. system2d)then
                Imunu = Imunu + &
                  abs(double_resonant_raman_xz(iomega,idelta,imu,inu)) *  abs(double_resonant_raman_xz(iomega,idelta,imu,inu))+&
                  abs(double_resonant_raman_yz(iomega,idelta,imu,inu)) *  abs(double_resonant_raman_yz(iomega,idelta,imu,inu))+&
                  abs(double_resonant_raman_zz(iomega,idelta,imu,inu)) *  abs(double_resonant_raman_zz(iomega,idelta,imu,inu))+&
                  abs(double_resonant_raman_zx(iomega,idelta,imu,inu)) *  abs(double_resonant_raman_zx(iomega,idelta,imu,inu))+&
                  abs(double_resonant_raman_zy(iomega,idelta,imu,inu)) *  abs(double_resonant_raman_zy(iomega,idelta,imu,inu))
              endif

              call utility_frac_to_cart(xq_int(:,iqph),xq_s,recip_lattice)
              write(drr_incoher_intensity_unit,'(i5,2x,4(es13.6,2x),2(i3,2x),3(es13.6,2x)  )') iqph,wq_int(iqph),xq_s,&
                imu,inu,w_interp(imu,iq-iqph_start_buf)*ev2cm_1,w_interp(inu,iq-iqph_start_buf)*ev2cm_1,Imunu

              Imunu_coher = double_resonant_raman_xx(iomega,idelta,imu,inu) +&
                double_resonant_raman_xy(iomega,idelta,imu,inu) +&
                double_resonant_raman_yx(iomega,idelta,imu,inu) +&
                double_resonant_raman_yy(iomega,idelta,imu,inu) 

              if (.not. system2d)then
                Imunu_coher = Imunu_coher + &
                  double_resonant_raman_xz(iomega,idelta,imu,inu)+&
                  double_resonant_raman_yz(iomega,idelta,imu,inu)+&
                  double_resonant_raman_zz(iomega,idelta,imu,inu)+&
                  double_resonant_raman_zx(iomega,idelta,imu,inu)+&
                  double_resonant_raman_zy(iomega,idelta,imu,inu)
              endif

              !Imunu = abs(Imunu_coher)
              !Imunu = Imunu*Imunu
              Imunu = real( Imunu_coher*conjg(Imunu_coher) )
              write(drr_coher_intensity_unit,'(i5,2x,4(es13.6,2x),2(i3,2x),3(es13.6,2x)  )') iqph,wq_int(iqph),xq_s,&
                imu,inu,w_interp(imu,iq-iqph_start_buf)*ev2cm_1,w_interp(inu,iq-iqph_start_buf)*ev2cm_1,Imunu

              ! -----------------------^ raman intensity output ^-----------------------------------------

              ilines = 0
              writekmat(:) = .false.

              limit=1e-18

              if(trim(verbosity).eq.'high') then
                if(.true.) then               !!! if(raman_type.eq."carbon")then
                  ind_band=0
                  do i=1,num_wann
                    do j=1,num_wann
                      do l=1,num_wann
                        do m=1,num_wann
                          ind_band=ind_band+1

                          real_tmp = 0.
                          do  ii =1,8
                            real_tmp = real_tmp +&
                              abs(Kmat_xx(iomega,idelta,ii,ind_band,imu,inu)) +&
                              abs(Kmat_xy(iomega,idelta,ii,ind_band,imu,inu)) +&
                              abs(Kmat_xz(iomega,idelta,ii,ind_band,imu,inu)) +&
                              abs(Kmat_yx(iomega,idelta,ii,ind_band,imu,inu)) +&
                              abs(Kmat_yz(iomega,idelta,ii,ind_band,imu,inu)) +&
                              abs(Kmat_zx(iomega,idelta,ii,ind_band,imu,inu)) +&
                              abs(Kmat_zy(iomega,idelta,ii,ind_band,imu,inu)) +&
                              abs(Kmat_zz(iomega,idelta,ii,ind_band,imu,inu))
                          enddo
                          if(real_tmp.ge.limit)then
                            writekmat(ind_band) = .true.
                            ilines = ilines + 1
                          endif
                        enddo
                      enddo
                    enddo
                  enddo

                  write(drr_diagr_unit,'(1I5,4f16.10)') iqph, xq_int(1,iqph), xq_int(2,iqph), xq_int(3,iqph), wq_int(iqph)
                  write(drr_diagr_unit,'(2f16.10)') laser_freq_lst(iomega), laser_broad_lst(idelta)
                  write(drr_diagr_unit,'(2I5,1f20.10)') imu, inu, (w_interp(imu,iq-iqph_start_buf) +&
                  w_interp(inu,iq-iqph_start_buf))*ev2cm_1
                  write(drr_diagr_unit,'(1I5)') ilines
                endif 
                ind_band=0
                do i=1,num_wann
                  do j=1,num_wann
                    do l=1,num_wann
                      do m=1,num_wann
                        ind_band=ind_band+1
                        if(raman_type.eq."standard")then
                          if(writekmat(ind_band)) then                       
                            write(drr_diagr_unit,'(1f20.10,144E20.10,7I5,6f16.10)') &
                              (w_interp(imu,iq-iqph_start_buf) + w_interp(inu,iq-iqph_start_buf))*ev2cm_1, &
                              !(w_interp(imu,iqph-iqph_start_buf) + w_interp(inu,iqph-iqph_start_buf))*8065.5d0, &
                            (Kmat_xx(iomega,idelta,k,ind_band,imu,inu), Kmat_xy(iomega,idelta,k,ind_band,imu,inu), &
                              Kmat_xz(iomega,idelta,k,ind_band,imu,inu), &
                              Kmat_yx(iomega,idelta,k,ind_band,imu,inu), Kmat_yy(iomega,idelta,k,ind_band,imu,inu), &
                              Kmat_yz(iomega,idelta,k,ind_band,imu,inu), &
                              Kmat_zx(iomega,idelta,k,ind_band,imu,inu), Kmat_zy(iomega,idelta,k,ind_band,imu,inu),&
                              Kmat_zz(iomega,idelta,k,ind_band,imu,inu), k=1,8), & 
                              i, j, l, m, inu, imu, iqph, xq_int(1,iqph), xq_int(2,iqph), xq_int(3,iqph),&
                              wq_int(iqph), laser_freq_lst(iomega), laser_broad_lst(idelta)
                          endif

                        elseif(raman_type.eq."carbon")then
                          if(writekmat(ind_band)) then
                            write(drr_diagr_unit,'(144E20.10,4I5)') &
                              (Kmat_xx(iomega,idelta,k,ind_band,imu,inu),&
                              Kmat_xy(iomega,idelta,k,ind_band,imu,inu), Kmat_xz(iomega,idelta,k,ind_band,imu,inu), &
                              Kmat_yx(iomega,idelta,k,ind_band,imu,inu),&
                              Kmat_yy(iomega,idelta,k,ind_band,imu,inu), Kmat_yz(iomega,idelta,k,ind_band,imu,inu), &
                              Kmat_zx(iomega,idelta,k,ind_band,imu,inu),&
                              Kmat_zy(iomega,idelta,k,ind_band,imu,inu), Kmat_zz(iomega,idelta,k,ind_band,imu,inu), k=1,8), &
                              i, j, l, m

                          endif 

                        endif                                

                      ENDDO ! m
                    ENDDO ! l
                  ENDDO ! j
                ENDDO ! i
                !    call flush_(drr_diagr_unit)	

              endif  ! verbosity
            enddo  !!! imu 
          enddo  !!! inu 

        ENDDO ! delta
      ENDDO ! omega


    enddo


    IF (compute_gammak) THEN
      !       unitgammak=io_file_unit()
      CALL getgamma (gammak, gammakave,nk_int, nq_tot, nq_int, wq_int, &
        k,num_wann, nmodes, eig_int, eig_int_q, w_interp(:,1), g_mu,&
        degauss, ngauss, 1, 2, 1, pe_id,wk(k)) ! the call to w_interp is dummy here
      !CALL MPI_Allreduce(gammakave, gammakavetot, 1, MPI_DOUBLE_PRECISION,MPI_SUM, MPI_COMM_WORLD,info)
      gammakavetot = gammakave
      call comms_allreduce(gammakavetot, 1,'SUM')
      WRITE(stdout,*) 'Average of gamma over k, per band: ', gammakavetot
    ENDIF

  end subroutine compute_resonant_raman


  !-----------------------------------------------------------------------
  subroutine  getgamma (gammak, gammakave,nk_int, nq_int_r, nq_int, wq_int, curr_ik, &
      num_wann, nmodes, eig_int, eig_int_q, winterp, g_mu, degauss, ngauss, nbnd_min, nbnd_max, mean, pe_id,weight_k)
    ! probabibly this routine would be remove as duplicate
    !-----------------------------------------------------------------------
    !
    !     This function computes the electron linewidth for each k point,
    !     following Eq. 8 of Phys. Rev. B 84, 035433 
    !
    !     DESCRIPTION : We define the gamma globally and then in the q and k loops
    !     (where this sub is to be placed) we: 
    !     1) Take as input interpolated energies, frequencies and matrix elements;
    !     2) Perform the necessary sums on each processor.
    !     3) After the loops we collect the results from the processors and write
    !     the gamma to disk, to read for the next run (we have to introduce an
    !     input word that let us do it)
    !     4) After gamma is computed, we can calculate the average of gamma over
    !     all the k points outside the loops, and decide to use that instead of
    !     the detailed gamma on the grid; This is written to disk too
    !
    !
    USE w90_constants, only : dp, pi
    implicit none
    !! Input variables
    integer, intent(in) :: num_wann
    !! Length of the vector containing the energies
    integer, intent(in) :: nmodes
    !! Length of the vector containing the phonon frequencies
    integer, intent(in) :: nk_int
    !! Number of k points
    integer, intent(in) :: nq_int_r
    !! Number of q points
    integer, intent(in) :: nq_int
    !! Number of q points on the current processor
    real(DP), intent(in) :: wq_int(nq_int)
    !! Weigths of the q points on the current processor
    real(DP), intent(in) :: eig_int(num_wann)
    !! Energies at k
    real(DP), intent(in) :: eig_int_q(num_wann)
    !! Energies at k+q
    real(DP), intent(in) :: winterp(nmodes)
    !! Frequencies at q
    complex(kind=dp), intent(in) :: g_mu(num_wann,num_wann,nmodes)
    !! Matrix elements of electron phonon coupling
    real(DP), intent(inout) :: gammak(num_wann,nk_int)
    !! Gamma matrix
    real(DP), intent(out) :: gammakave  
    !! Gamma matrix average
    integer, intent(in) :: ngauss
    !! Type of smearing
    integer, intent(in) :: curr_ik
    !! Current k point in the outer loop where the subroutine is called
    real(DP), intent(in) :: degauss
    !! Value of the smearing

    integer, intent(in) :: nbnd_min
    !! Minimum band to average
    integer, intent(in) :: nbnd_max
    !! Maximum band to average
    integer, intent(in) :: mean
    !! if mean = 0 it computes the gamma for each kpoint, if mean=1 it gives back
    integer, intent(in) :: pe_id
    !! id of the current processor
    real(DP), external :: w0gauss
    !! External function which computes the delta
    real(DP) :: weight_k
    !! weight of the k point


    !! Local variables
    integer :: ik, ibnd, imode


    IF (mean==0) THEN
      DO ibnd=1,num_wann
        DO imode=1,nmodes
          gammak(ibnd,curr_ik)=gammak(ibnd,curr_ik)+2d0*pi/nq_int_r*abs(g_mu(ibnd,ibnd,imode))**2*&
            w0gauss((eig_int(ibnd)-eig_int_q(ibnd)-winterp(imode))/degauss,ngauss)/degauss*weight_k
          !! phonon populations are missing in formula (8)???????
        ENDDO
      ENDDO
    ELSE
      gammakave = 0.d0
      DO ik=1,nk_int
        DO ibnd=nbnd_min,nbnd_max
          gammakave=gammakave+gammak(ibnd,ik)*weight_k
        ENDDO
      ENDDO
      gammakave=gammakave/(nbnd_max-nbnd_min+1)/nk_int

    ENDIF
  end subroutine getgamma

  subroutine drr_postproc_spectrum()
    USE w90_constants, only : dp, ev2cm_1
    use io_var, only : open_file,error,stdout,err_str,exst
    use parallel_var, only :  idx_q_pp,ionode,loop_percentage,serialize_index_array
    use input_param, only : freq_lst,broad_lst,modes_min,prefix,theta,main_drive,&
      laser_nfreq,laser_nbroad,old_wannier_format,system2d,recip_lattice
    use kq_points, only : nq_int,nk_int,wq_int
    use espresso_dynamical_matrix , only : nmodes,nat
    use utility, only : utility_frac_to_cart
    use wannier_window, only :  num_wann
    implicit none

    INTEGER                       :: iq,iq_,mu,nu, iqph,nlines,idx,iw,ib
    INTEGER                       :: k,idelta,iomega
    INTEGER                       :: imu,inu,bnd_idx
    INTEGER                       :: imu_,inu_,iqph_,num_wann4
    INTEGER                       :: mat_elem_unit,intensity_unit
    character (len=999)           :: FNAME_out
    !REAL(kind=dp), allocatable    :: wq(:),wmu_nu(:),w_mu(:),w_nu(:),drr_intensity(:)
    REAL(kind=dp)                 :: xq_int_(3),wmu_nu_,wq_,omega_,broad_
    REAL(kind=dp)                 :: KK_re(9),KK_im(9),w_ph(nmodes,nq_int),real_tmp
    REAL(kind=dp)                 :: xq_s(3) ,drr_spectrum 
    REAL(kind=dp), external       ::  w0gauss,bose_occupation

    REAL(kind=dp), allocatable    :: I_munu_tot(:,:,:), Imunu(:,:,:,:),Imunu_shape(:,:,:,:)
    COMPLEX(kind=dp)              :: Ielm
    ! only one processor for this part
    if(.not.ionode) return


    num_wann4 = num_wann*num_wann*num_wann*num_wann

      if(.not.main_drive)then
        allocate(laser_freq_lst(laser_nfreq),laser_broad_lst(laser_nbroad))
        call init_resonant_raman_param()
      endif

      call drr_mat_elem_to_intensity()

      call drr_diagr_mat_elem_to_intensity()

      call drr_intensity_to_spectrum()

      FNAME_out=trim(adjustl(prefix))//'_drr_diagr_spectrum.d'
      INQUIRE( FILE=TRIM(FNAME_out), EXIST=exst )
      IF( .not.exst) THEN
        WRITE(stdout,'(5x,"computing _drr_diagr_spectrum ")')


        FNAME_out=trim(adjustl(prefix))//'_drr_intensity.d'
        call open_file(intensity_unit,trim(adjustl(FNAME_out)))
        read(intensity_unit,'(a)') ! header
        do iq=1,nq_int
          DO iomega = 1, laser_nfreq
            DO idelta = 1, laser_nbroad
              do imu=modes_min,nmodes
                do inu=modes_min,nmodes
                  read(intensity_unit,*) iq_,wq_,xq_s(:),mu,nu,w_ph(imu,iq),w_ph(inu,iq),real_tmp
                enddo ! inu
              enddo ! imu
            enddo ! idelta
          enddo ! iomega
        enddo ! nq_int
        close(intensity_unit)

        allocate(Imunu(nmodes,nmodes,nq_int,num_wann4))
        Imunu = 0.0
        allocate(I_munu_tot(nmodes,nmodes,nq_int))
        I_munu_tot = 0.0

        FNAME_out=trim(adjustl(prefix))//'_drr_diagr_intensity.d'
        call open_file(intensity_unit,trim(adjustl(FNAME_out)))
        read(intensity_unit,'(a)') ! header
        do iq=1,nq_int
          do imu=modes_min,nmodes
            do inu=modes_min,nmodes

              read(intensity_unit,*) iq_,xq_s(:),&
                imu_,inu_,wmu_nu_,I_munu_tot(imu,inu,iq), Imunu(imu,inu,iq,:)
            enddo !
          enddo !

        enddo ! nq_int

        call drr_diagr_intensity_to_spectrum(I_munu_tot,Imunu,w_ph)
      endif



    if(.not.main_drive)then
      deallocate(laser_freq_lst,laser_broad_lst)
    endif



  end subroutine drr_postproc_spectrum

  subroutine drr_mat_elem_to_intensity()
    USE w90_constants, only : dp, ev2cm_1
    use io_var, only : open_file,error,stdout,err_str,exst
    use parallel_var, only :  idx_q_pp,ionode,loop_percentage,serialize_index_array
    use input_param, only : freq_lst,broad_lst,modes_min,prefix,theta,main_drive,&
      laser_nfreq,laser_nbroad,old_wannier_format,system2d,recip_lattice
    use kq_points, only : nq_int,nk_int,wq_int
    use espresso_dynamical_matrix , only : nmodes,nat
    use utility, only : utility_frac_to_cart
    implicit none

    INTEGER                       :: iq,iq_,mu,nu, iqph,nlines,idx,iw,ib
    INTEGER                       :: k,idelta,iomega
    INTEGER                       :: imu,inu
    INTEGER                       :: imu_,inu_,iqph_
    INTEGER                       :: mat_elem_unit
    character (len=999)           :: FNAME_out
    REAL(kind=dp), allocatable    :: wq(:),wmu_nu(:),w_mu(:),w_nu(:),drr_intensity(:)
    REAL(kind=dp)                 :: Imunu
    REAL(kind=dp)                 :: xq_int_(3),wmu_nu_,wq_int_,omega_,broad_
    REAL(kind=dp)                 :: KK_re(9),KK_im(9)
    REAL(kind=dp)                 :: xq_s(3) ,drr_spectrum 
    REAL(kind=dp), external       ::  w0gauss,bose_occupation

    FNAME_out=trim(adjustl(prefix))//'_drr_intensity.d'

    INQUIRE( FILE=TRIM(FNAME_out), EXIST=exst )
    IF( .not.exst ) THEN
      if(.not.allocated(double_resonant_raman_xx))then
        allocate(double_resonant_raman_xx(laser_nfreq,laser_nbroad,nmodes,nmodes))
        allocate(double_resonant_raman_xy(laser_nfreq,laser_nbroad,nmodes,nmodes))
        allocate(double_resonant_raman_xz(laser_nfreq,laser_nbroad,nmodes,nmodes))
        allocate(double_resonant_raman_yx(laser_nfreq,laser_nbroad,nmodes,nmodes))
        allocate(double_resonant_raman_yy(laser_nfreq,laser_nbroad,nmodes,nmodes))
        allocate(double_resonant_raman_yz(laser_nfreq,laser_nbroad,nmodes,nmodes))
        allocate(double_resonant_raman_zx(laser_nfreq,laser_nbroad,nmodes,nmodes))
        allocate(double_resonant_raman_zy(laser_nfreq,laser_nbroad,nmodes,nmodes))
        allocate(double_resonant_raman_zz(laser_nfreq,laser_nbroad,nmodes,nmodes))
      endif

      call open_file(drr_spectrum_unit,trim(adjustl(FNAME_out)))
      !write(drr_spectrum_unit,'(A)')"# iq wq qx qy qz mu nu omega_mu  omega_nu  omega_mu+omega_nu I_munu(q)"
      write(drr_spectrum_unit,'(A)')"# iq wq qx qy qz mu nu  omega_mu+omega_nu I_munu(q)"

      WRITE(stdout,'(5x,"writing output file named: ",a)')trim(adjustl(FNAME_out))

      FNAME_out=trim(adjustl(prefix))//'_drr_mat_elem.d'
      call open_file(mat_elem_unit,trim(adjustl(FNAME_out)))
      rewind(mat_elem_unit)
      WRITE(stdout,'(5x,"reading input file named: ",a)')trim(adjustl(FNAME_out))

      old_wannier_format = .true. 

      read(mat_elem_unit,'(a)') FNAME_out! header
      !print*,FNAME_out
      !read(mat_elem_unit,'(a)') FNAME_out! header
      !print*,FNAME_out
      !read(mat_elem_unit,'(a)') FNAME_out! header
      !print*,FNAME_out

                  !print*,iqph,k,iomega,idelta,imu,inu
                  !print*,nq_int,laser_nfreq,laser_nbroad,modes_min,nmodes
      do iqph=1,nq_int
        if(ionode)&
          call loop_percentage('raman intensity',iqph,nq_int)
        !DO k=1,nk_int      
          DO iomega = 1, laser_nfreq
            DO idelta = 1, laser_nbroad
              do imu=modes_min,nmodes
                do inu=modes_min,nmodes
                  ! -----------------------v raman mat elem input v-----------------------------------------
                  read(mat_elem_unit,*) wmu_nu_, &
                  !read(mat_elem_unit,'(1f20.10,18E20.10,3I10,6f16.10)') wmu_nu_, &
                    KK_re(1),KK_im(1), &   ! double_resonant_raman_xx(iomega,idelta,imu,inu), &
                    KK_re(2),KK_im(2), &   ! double_resonant_raman_xy(iomega,idelta,imu,inu), &
                    KK_re(3),KK_im(3), &   ! double_resonant_raman_xz(iomega,idelta,imu,inu), &
                    KK_re(4),KK_im(4), &   ! double_resonant_raman_yx(iomega,idelta,imu,inu), &
                    KK_re(5),KK_im(5), &   ! double_resonant_raman_yy(iomega,idelta,imu,inu), &
                    KK_re(6),KK_im(6), &   ! double_resonant_raman_yz(iomega,idelta,imu,inu), &
                    KK_re(7),KK_im(7), &   ! double_resonant_raman_zx(iomega,idelta,imu,inu), &
                    KK_re(8),KK_im(8), &   ! double_resonant_raman_zy(iomega,idelta,imu,inu), &
                    KK_re(9),KK_im(9), &   ! double_resonant_raman_zz(iomega,idelta,imu,inu), &
                    imu_, inu_, iqph_, xq_int_(1),xq_int_(2),xq_int_(3), wq_int_, omega_, broad_
                  ! -----------------------^ raman mat elem input ^-----------------------------------------

                  double_resonant_raman_xx(iomega,idelta,imu,inu) = cmplx(  KK_re(1),KK_im(1) )
                  double_resonant_raman_xy(iomega,idelta,imu,inu) = cmplx(  KK_re(2),KK_im(2) )
                  double_resonant_raman_xz(iomega,idelta,imu,inu) = cmplx(  KK_re(3),KK_im(3) )
                  double_resonant_raman_yx(iomega,idelta,imu,inu) = cmplx(  KK_re(4),KK_im(4) )
                  double_resonant_raman_yy(iomega,idelta,imu,inu) = cmplx(  KK_re(5),KK_im(5) )
                  double_resonant_raman_yz(iomega,idelta,imu,inu) = cmplx(  KK_re(6),KK_im(6) )
                  double_resonant_raman_zx(iomega,idelta,imu,inu) = cmplx(  KK_re(7),KK_im(7) )
                  double_resonant_raman_zy(iomega,idelta,imu,inu) = cmplx(  KK_re(8),KK_im(8) )
                  double_resonant_raman_zz(iomega,idelta,imu,inu) = cmplx(  KK_re(9),KK_im(9) )


                  ! -----------------------v raman intensity output v-----------------------------------------
                  Imunu = abs(double_resonant_raman_xx(iomega,idelta,imu,inu) + double_resonant_raman_xy(iomega,idelta,imu,inu) +&
                    double_resonant_raman_yx(iomega,idelta,imu,inu) + double_resonant_raman_yy(iomega,idelta,imu,inu) )
                  Imunu = Imunu*Imunu

                  if (.not. system2d)then
                    Imunu = Imunu + &
                      abs(double_resonant_raman_xz(iomega,idelta,imu,inu)) *  abs(double_resonant_raman_xz(iomega,idelta,imu,inu))+&
                      abs(double_resonant_raman_yz(iomega,idelta,imu,inu)) *  abs(double_resonant_raman_yz(iomega,idelta,imu,inu))+&
                      abs(double_resonant_raman_zz(iomega,idelta,imu,inu)) *  abs(double_resonant_raman_zz(iomega,idelta,imu,inu))+&
                      abs(double_resonant_raman_zx(iomega,idelta,imu,inu)) *  abs(double_resonant_raman_zx(iomega,idelta,imu,inu))+&
                      abs(double_resonant_raman_zy(iomega,idelta,imu,inu)) *  abs(double_resonant_raman_zy(iomega,idelta,imu,inu))
                  endif

                  call utility_frac_to_cart(xq_int_(:),xq_s,recip_lattice)
                  write(drr_spectrum_unit,'(i5,2x,3(es13.6,2x),2(i3,2x),2(es13.6,2x)  )') iqph,xq_s,&
                    imu,inu,wmu_nu_,Imunu

                  ! -----------------------^ raman intensity output ^-----------------------------------------
                enddo
              enddo
            enddo
          enddo
        !enddo ! nk_int
      enddo ! nq_int

      close(mat_elem_unit)
      close(drr_spectrum_unit)
    ENDIF
  end subroutine drr_mat_elem_to_intensity

  subroutine drr_intensity_to_spectrum()
    USE w90_constants, only : dp, ev2cm_1
    use io_var, only : open_file,error,stdout,err_str,exst
    use parallel_var, only :  idx_q_pp,ionode,loop_percentage,serialize_index_array
    use input_param, only : freq_lst,broad_lst,modes_min,prefix,theta,main_drive,&
      laser_nfreq,laser_nbroad,old_wannier_format,system2d,recip_lattice
    use kq_points, only : nq_int,nk_int,wq_int
    use espresso_dynamical_matrix , only : nmodes,nat
    use utility, only : utility_frac_to_cart
    implicit none

    INTEGER                       :: iq,iq_,mu,nu, iqph,nlines,idx,iw,ib
    INTEGER                       :: k,idelta,iomega
    INTEGER                       :: imu,inu
    INTEGER                       :: imu_,inu_,iqph_
    INTEGER                       :: mat_elem_unit
    character (len=999)           :: FNAME_out
    REAL(kind=dp), allocatable    :: wq(:),wmu_nu(:),w_mu(:),w_nu(:),drr_intensity(:)
    REAL(kind=dp), allocatable    :: Imunu
    REAL(kind=dp)                 :: xq_int_(3),wmu_nu_,wq_int_,omega_,broad_
    REAL(kind=dp)                 :: KK_re(9),KK_im(9)
    REAL(kind=dp)                 :: xq_s(3) ,drr_spectrum 
    REAL(kind=dp), external       ::  w0gauss,bose_occupation


    !--------vv incoherent spectrum vv----------------------------------
    FNAME_out=trim(adjustl(prefix))//'_drr_intensity.d'
    WRITE(stdout,'(5x,"reading from output file named: ",a)')trim(adjustl(FNAME_out))

    call open_file(drr_spectrum_unit,trim(adjustl(FNAME_out)))

    call serialize_index_array(nq_int,idx_q_pp)

    nlines = nq_int*(nmodes-modes_min+1)*(nmodes-modes_min+1)
    allocate(drr_intensity(nlines))
    allocate(w_mu(nlines))
    w_mu=0
    allocate(w_nu(nlines))
    w_nu=0
    allocate(wmu_nu(nlines))
    wmu_nu=0
    allocate(wq(nlines))
    wq=0
    idx = 0
    read(drr_spectrum_unit,*)
    do iqph=1,nq_int
      ! do iq=1,size(idx_q_pp)
      ! iqph=idx_q_pp(iq)
      call loop_percentage('intensity to spectrum',iqph,nq_int)
      ! call loop_percentage('raman spectrum qmesh',iqph,size(idx_q_pp))
      do imu=modes_min,nmodes
        do inu=modes_min,nmodes
          idx = idx + 1
          if(old_wannier_format)then
            read(drr_spectrum_unit,*) iq_,xq_s(:),mu,nu,wmu_nu(idx),drr_intensity(idx)
          else  
            read(drr_spectrum_unit,*) iq_,wq(idx),xq_s(:),mu,nu,w_mu(idx),w_nu(idx),drr_intensity(idx)
            wmu_nu(idx) = w_mu(idx)+ w_nu(idx)
          endif
          if( (iqph.ne.iq_).or.(mu.ne.imu).or.(nu.ne.inu))then

            write(stdout,*) iq_,wq(idx),xq_s(:),mu,nu,w_mu(idx),w_nu(idx),wmu_nu(idx),drr_intensity(idx)
            write(err_str,*)'unexpected q index in file '//trim(adjustl(FNAME_out)),&
              iqph,'=',iq_,',',mu,'=',imu,',',nu,'=',inu
            call error('drr_postproc_spectrum',err_str ,2)

          endif


        end do
      end do
    end do
    close(drr_spectrum_unit)
    write(err_str,*) 'unexpected numbers of lines in file '//trim(adjustl(FNAME_out)),'. read: ',idx,'exp: ',nlines
    if(idx.ne.nlines) call error('drr_postproc_spectrum',err_str,2)


    FNAME_out=trim(adjustl(prefix))//'_drr_spectrum.d'
    WRITE(stdout,'(5x,"writing output file named: ",a)')trim(adjustl(FNAME_out))

    call open_file(drr_spectrum_unit,trim(adjustl(FNAME_out)))

    write(drr_spectrum_unit,'(a,es13.7)') '# Raman spectrum computed for omega_{L} = ', laser_freq_lst(1) 
    write(drr_spectrum_unit,'(a)') '# raman shift (cm^{-1}) | broadening (cm^{-1}) |  Raman intensity'

    freq_lst=freq_lst*ev2cm_1
    broad_lst=broad_lst*ev2cm_1


    do iw=1,size(freq_lst)
      call loop_percentage('writing raman spectrum',iw,size(freq_lst))
      do ib=1,size(broad_lst)

        drr_spectrum = 0.0_dp 
        do idx=1,nlines
          if(old_wannier_format)then
            drr_spectrum = drr_spectrum &
              ! lorentzian
            + w0gauss ( ( freq_lst(iw) - wmu_nu(idx) ) / (broad_lst(ib)), -66)  / (broad_lst(ib)) &
              * drr_intensity(idx)
          else
          drr_spectrum = drr_spectrum &
            ! lorentzian
            + w0gauss ( ( freq_lst(iw) - wmu_nu(idx) ) / (broad_lst(ib)), -66)  / (broad_lst(ib)) &
            * drr_intensity(idx)*wq(idx)&
            *(bose_occupation(w_mu(idx),theta*ev2cm_1) + 1.0_dp) *(bose_occupation(w_nu(idx),theta*ev2cm_1) + 1.0_dp) 
          endif
          enddo
        write(drr_spectrum_unit,'( 3(es13.7,2x) )') freq_lst(iw), broad_lst(ib), drr_spectrum
      enddo
    enddo


    freq_lst=freq_lst/ev2cm_1
    broad_lst=broad_lst/ev2cm_1


    deallocate(drr_intensity)
    deallocate(w_mu)
    deallocate(w_nu)
    deallocate(wmu_nu)
    deallocate(wq)
    close(drr_spectrum_unit)
    !--------^^ incoherent spectrum ^^----------------------------------

    !--------vv coherent spectrum vv----------------------------------

    if(.not.old_wannier_format)then
      FNAME_out=trim(adjustl(prefix))//'_drr_coher_intensity.d'
      WRITE(stdout,'(5x,"reading from output file named: ",a)')trim(adjustl(FNAME_out))

      call open_file(drr_spectrum_unit,trim(adjustl(FNAME_out)))

      call serialize_index_array(nq_int,idx_q_pp)

      nlines = nq_int*(nmodes-modes_min+1)*(nmodes-modes_min+1)
      allocate(drr_intensity(nlines))
      allocate(w_mu(nlines))
      w_mu=0
      allocate(w_nu(nlines))
      w_nu=0
      allocate(wmu_nu(nlines))
      wmu_nu=0
      allocate(wq(nlines))
      wq=0
      idx = 0
      read(drr_spectrum_unit,*)
      do iqph=1,nq_int
        ! do iq=1,size(idx_q_pp)
        ! iqph=idx_q_pp(iq)
        call loop_percentage('raman coherent spectrum qmesh',iqph,nq_int)
        ! call loop_percentage('raman spectrum qmesh',iqph,size(idx_q_pp))
        do imu=modes_min,nmodes
          do inu=modes_min,nmodes
            idx = idx + 1
            if(old_wannier_format)then
              read(drr_spectrum_unit,*) iq_,xq_s(:),mu,nu,wmu_nu(idx),drr_intensity(idx)
            else  
              read(drr_spectrum_unit,*) iq_,wq(idx),xq_s(:),mu,nu,w_mu(idx),w_nu(idx),drr_intensity(idx)
              wmu_nu(idx) = w_mu(idx)+ w_nu(idx)
            endif
            if( (iqph.ne.iq_).or.(mu.ne.imu).or.(nu.ne.inu))then

              write(stdout,*) iq_,wq(idx),xq_s(:),mu,nu,w_mu(idx),w_nu(idx),wmu_nu(idx),drr_intensity(idx)
              write(err_str,*)'unexpected q index in file '//trim(adjustl(FNAME_out)),&
                iqph,'=',iq_,',',mu,'=',imu,',',nu,'=',inu
              call error('drr_postproc_spectrum',err_str ,2)

            endif


          end do
        end do
      end do
      close(drr_spectrum_unit)
      write(err_str,*) 'unexpected numbers of lines in file '//trim(adjustl(FNAME_out)),'. read: ',idx,'exp: ',nlines
      if(idx.ne.nlines) call error('drr_postproc_spectrum',err_str,2)


      FNAME_out=trim(adjustl(prefix))//'_drr_coher_spectrum.d'
      WRITE(stdout,'(5x,"writing output file named: ",a)')trim(adjustl(FNAME_out))

      call open_file(drr_spectrum_unit,trim(adjustl(FNAME_out)))

      write(drr_spectrum_unit,'(a,es13.7)') '# Raman spectrum computed for omega_{L} = ', laser_freq_lst(1) 
      write(drr_spectrum_unit,'(a)') '# raman shift (cm^{-1}) | broadening (cm^{-1}) |  Raman intensity'

      freq_lst=freq_lst*ev2cm_1
      broad_lst=broad_lst*ev2cm_1

      do iw=1,size(freq_lst)
        call loop_percentage('writing raman spectrum',iw,size(freq_lst))
        do ib=1,size(broad_lst)

          drr_spectrum = 0.0_dp 
          do idx=1,nlines
            if(old_wannier_format)then
              drr_spectrum = drr_spectrum &
                ! lorentzian
              + w0gauss ( ( freq_lst(iw) - wmu_nu(idx) ) / (broad_lst(ib)), -66)  / (broad_lst(ib)) &
                * drr_intensity(idx)
            else
              drr_spectrum = drr_spectrum &
                ! lorentzian
              + w0gauss ( ( freq_lst(iw) - wmu_nu(idx) ) / (broad_lst(ib)), -66)  / (broad_lst(ib)) &
                * drr_intensity(idx)*wq(idx)&
                *(bose_occupation(w_mu(idx),theta*ev2cm_1) + 1.0_dp) *(bose_occupation(w_nu(idx),theta*ev2cm_1) + 1.0_dp) 
            endif
          enddo
          write(drr_spectrum_unit,'( 3(es13.7,2x) )') freq_lst(iw), broad_lst(ib), drr_spectrum
        enddo
      enddo

      freq_lst=freq_lst/ev2cm_1
      broad_lst=broad_lst/ev2cm_1


      deallocate(drr_intensity)
      deallocate(w_mu)
      deallocate(w_nu)
      deallocate(wmu_nu)
      deallocate(wq)
      close(drr_spectrum_unit)

    endif
    !--------^^ coherent spectrum ^^----------------------------------
  end subroutine drr_intensity_to_spectrum


  subroutine drr_diagr_mat_elem_to_intensity()
    USE w90_constants, only : dp, ev2cm_1,cmplx_0,pi
    use io_var, only : open_file,error,stdout,err_str,exst
    use parallel_var, only :  idx_q_pp,ionode,nproc,nd_str,nd_fmt,loop_percentage
    use w90_comms, only:comms_allreduce,comms_array_split
    use input_param, only : freq_lst,broad_lst,modes_min,prefix,theta,main_drive,&
      laser_nfreq,laser_nbroad,old_wannier_format,system2d,recip_lattice,drr_pp_nproc
    use kq_points, only : nq_int,nk_int,wq_int
    use espresso_dynamical_matrix , only : nmodes,nat
    use utility, only : utility_frac_to_cart
    use wannier_window, only :  num_wann
    use kq_points, only : xq_int
    implicit none

    logical                       :: write_bdn_idx(num_wann*num_wann*num_wann*num_wann)
    INTEGER                       :: iq,iq_,mu,nu, iqph,nlines,idx,iw,ib
    INTEGER                       :: k,idelta,iomega
    INTEGER                       :: imu,inu,i,j,l,m,iproc
    INTEGER                       :: i_,j_,l_,m_,bnd_idx
    INTEGER                       :: imu_,inu_,iqph_
    INTEGER                       :: mat_elem_unit,intensity_unit
    integer :: ndig,int_tmp
    character (len=999)           :: FNAME_out,form
    REAL(kind=dp)                 :: wq,w_mu,w_nu,drr_intensity
    REAL(kind=dp)                 :: w_munu_,w_munu
    REAL(kind=dp)                 :: xq_int_(3),wmu_nu_,wq_int_,omega_,broad_
    REAL(kind=dp)                 :: KK_re(8,9),KK_im(8,9) ! prox,cartesian
    REAL(kind=dp)                 :: xq_s(3) 
    REAL(kind=dp)                 :: w_ph(nmodes,nq_int)
    REAL(kind=dp),    allocatable :: drr_spectrum(:,:,:),drr_spectrum_tot(:,:)
    !COMPLEX(kind=dp), allocatable :: Imunu(:,:,:,:),I_munu_tot(:,:,:)
    COMPLEX(kind=dp)              :: K_munu_tot(9),Imunu
    REAL(kind=dp),    allocatable :: Imunu_shape(:,:,:,:)
    COMPLEX(kind=dp)              :: Kelm
    REAL(kind=dp)                 :: Ielm

    !COMPLEX(kind=dp), allocatable :: raman(:,:,:,:,:) 
    COMPLEX(kind=dp), allocatable :: raman(:,:,:,:) 
    ! nmodes,nmodes,laser_nfreq,laser_nbroad,cartesian
    ! cartesian = xx xy xz  yx yy yz zx zy zz
    REAL(kind=dp), external       ::  w0gauss,bose_occupation


    integer, dimension(drr_pp_nproc) :: counts,displs

    character (len=:), allocatable :: nd_nmbr_loc
    character (len=:), allocatable :: nd_str_loc
    character (len=(6)):: nd_fmt_loc

    !print*,'aaah'

    !print*,'aaah',nq_int, counts, displs,drr_pp_nproc
    call comms_array_split(nq_int, counts, displs,drr_pp_nproc)



    !print*,'aaah',FNAME_out
    FNAME_out=trim(adjustl(prefix))//'_drr_diagr_intensity.d'

    INQUIRE( FILE=TRIM(FNAME_out), EXIST=exst,FORMATTED=form )
    !IF( (.not.exst) .OR. (TRIM(form).ne."FORMATTED") ) THEN
    IF( .not.exst ) THEN


      FNAME_out=trim(adjustl(prefix))//'_drr_intensity.d'
      call open_file(intensity_unit,trim(adjustl(FNAME_out)))
      read(intensity_unit,'(a)') ! header
      do iq=1,nq_int
        DO iomega = 1, laser_nfreq
          DO idelta = 1, laser_nbroad
            do imu=modes_min,nmodes
              do inu=modes_min,nmodes
                read(intensity_unit,*) iq_,wq,xq_s(:),mu,nu,w_ph(imu,iq),w_ph(inu,iq),drr_intensity
              enddo ! inu
            enddo ! imu
          enddo ! idelta
        enddo ! iomega
      enddo ! nq_int
      close(intensity_unit)


      FNAME_out=trim(adjustl(prefix))//'_drr_diagr_intensity.d'
      call open_file(drr_spectrum_unit,trim(adjustl(FNAME_out)))
      write(drr_spectrum_unit,'(A)')"# iq wq qx qy qz mu nu omega_mu omega_nu  I_munu_tot I_munu(q) -------> "
      !write(drr_spectrum_unit,'(A)',advance='no')"# iq wq qx qy qz mu nu omega_mu omega_nu  I_munu_tot I_munu(q) -------> "




      !allocate(raman(9,num_wann*num_wann*num_wann*num_wann,nmodes,nmodes,nq_int,laser_nfreq,laser_nbroad))
      allocate(raman(9,num_wann*num_wann*num_wann*num_wann,laser_nfreq,laser_nbroad))

      !find number of digits
      ndig = 1
      int_tmp = 1
      do while (drr_pp_nproc > int_tmp)
        int_tmp = int_tmp * 10 
        ndig = ndig + 1
      end do

      allocate(character(ndig)::nd_nmbr_loc)
      allocate(character(ndig)::nd_str_loc)
      WRITE( nd_fmt_loc, '(A,I1,A,I1,A)' )'(I',ndig,".",ndig,")"

      WRITE(stdout,'(5x,"writing output file named: ",a)')trim(adjustl(FNAME_out))
      iqph=0
      do iproc=1,drr_pp_nproc


        WRITE( nd_str_loc, nd_fmt_loc ) iproc


        FNAME_out=trim(adjustl(prefix))//'_drr_diagrams_and_bands.pe_'//trim(adjustl(nd_str_loc))//'.d'
        call open_file(mat_elem_unit,trim(adjustl(FNAME_out)))
        rewind(mat_elem_unit)
        WRITE(stdout,'(5x,"reading input file named: ",a)')trim(adjustl(FNAME_out))

        if(iproc.eq.1)&
          read(mat_elem_unit,'(a)') ! header

        do iq=1,counts(iproc)
          call loop_percentage('q point',iq,counts(iproc))
          iqph=iqph+1

          DO iomega = 1, laser_nfreq
            DO idelta = 1, laser_nbroad
              do imu=modes_min,nmodes
                do inu=modes_min,nmodes


                  read(mat_elem_unit,*) iqph_, xq_int_(1),xq_int_(2),xq_int_(3), wq_int_
                  read(mat_elem_unit,*) omega_, broad_
                  read(mat_elem_unit,*) imu_, inu_, w_munu_
                  read(mat_elem_unit,*) ilines

                  !write(stdout,'(4(i3,2x),2(es13.6,2x)  )') iqph_,&
                  !imu_, inu_,ilines

                  !I_munu_tot(imu,inu,iqph)=cmplx_0

                  raman(:,:,iomega,idelta) = cmplx_0
                  do i=1,ilines

                    !read(mat_elem_unit,'(a)') FNAME_out! header
                    !print*,FNAME_out
                    ! -----------------------v raman mat elem input v-----------------------------------------
                    read(mat_elem_unit,*) &
                      (&
                      KK_re(k,1),KK_im(k,1), &   ! double_resonant_raman_xx(iomega,idelta,imu,inu), &
                      KK_re(k,2),KK_im(k,2), &   ! double_resonant_raman_xy(iomega,idelta,imu,inu), &
                      KK_re(k,3),KK_im(k,3), &   ! double_resonant_raman_xz(iomega,idelta,imu,inu), &
                      KK_re(k,4),KK_im(k,4), &   ! double_resonant_raman_yx(iomega,idelta,imu,inu), &
                      KK_re(k,5),KK_im(k,5), &   ! double_resonant_raman_yy(iomega,idelta,imu,inu), &
                      KK_re(k,6),KK_im(k,6), &   ! double_resonant_raman_yz(iomega,idelta,imu,inu), &
                      KK_re(k,7),KK_im(k,7), &   ! double_resonant_raman_zx(iomega,idelta,imu,inu), &
                      KK_re(k,8),KK_im(k,8), &   ! double_resonant_raman_zy(iomega,idelta,imu,inu), &
                      KK_re(k,9),KK_im(k,9) &    ! double_resonant_raman_zz(iomega,idelta,imu,inu), &
                      , k=1,8),&
                      i_, j_, l_, m_
                    ! -----------------------^ raman mat elem input ^-----------------------------------------

                    !write(drr_spectrum_unit,'(4(I2,1x))',advance='no')i_, j_, l_, m_

                    if(j_ >= i_) then
                      bnd_idx = (i_-1)*num_wann*num_wann*num_wann + (j_-1)*num_wann*num_wann + (l_-1)*num_wann + (m_);
                    else if(j_ < i_) then
                      bnd_idx = (j_-1)*num_wann*num_wann*num_wann + (i_-1)*num_wann*num_wann + (l_-1)*num_wann + (m_);
                    endif



                    do k=1,8
                      raman(:,bnd_idx,iomega,idelta) = raman(:,bnd_idx,iomega,idelta) + cmplx(  KK_re(k,:),KK_im(k,:) )
                    enddo ! processes

                    !! cartesian average V
                    !Ielm = &
                      !double_resonant_raman_xx(iomega,idelta,imu,inu) +&
                      !double_resonant_raman_xy(iomega,idelta,imu,inu) +&
                      !double_resonant_raman_yx(iomega,idelta,imu,inu) +&
                      !double_resonant_raman_yy(iomega,idelta,imu,inu) 



                    !if (.not. system2d)then
                      !Ielm = Ielm + &
                        !double_resonant_raman_xz(iomega,idelta,imu,inu)+&
                        !double_resonant_raman_yz(iomega,idelta,imu,inu)+&
                        !double_resonant_raman_zz(iomega,idelta,imu,inu)+&
                        !double_resonant_raman_zx(iomega,idelta,imu,inu)+&
                        !double_resonant_raman_zy(iomega,idelta,imu,inu)
                    !endif
                    !! cartesian average ^
                    !I_munu_tot(imu,inu,iqph)= I_munu_tot(imu,inu,iqph) + Ielm

                    !Imunu(bnd_idx,imu,inu,iqph) = Imunu(bnd_idx,imu,inu,iqph) + Ielm


                  enddo ! ilines

                  K_munu_tot(:) = cmplx_0
                  do bnd_idx=1,num_wann*num_wann*num_wann*num_wann
                    K_munu_tot(:) = K_munu_tot(:) + raman(:,bnd_idx,iomega,idelta)
                  enddo

                  !! cartesian average V
                  Ielm = 0._dp
                  do i=1,4
                    Ielm = Ielm + abs( K_munu_tot(i) )*abs( K_munu_tot(i) )
                  enddo



                  if (.not. system2d)then
                    do i=5,9
                      Ielm = Ielm + abs( K_munu_tot(i) )*abs( K_munu_tot(i) )
                    enddo
                  endif
                  !! cartesian average ^


                    w_munu = w_ph(imu,iq) + w_ph(inu,iq)
                    call utility_frac_to_cart(xq_int(:,iq),xq_s,recip_lattice)
                    write(drr_spectrum_unit,'(i5,2x,3(es13.6,2x),2(i3,2x),2(es13.6,2x)  )',advance="no") iq,xq_s(:),&
                      imu,inu,w_munu, Ielm

                    do bnd_idx=1,num_wann*num_wann*num_wann*num_wann

                      !! cartesian average V
                      Ielm = 0._dp
                      do i=1,4
                        Ielm = Ielm + abs( raman(I,bnd_idx,iomega,idelta) )*abs( raman(I,bnd_idx,iomega,idelta) )
                      enddo



                      if (.not. system2d)then
                        do i=5,9
                          Ielm = Ielm + abs( raman(I,bnd_idx,iomega,idelta) )*abs( raman(I,bnd_idx,iomega,idelta) )
                        enddo
                      endif
                      !! cartesian average ^

                    write(drr_spectrum_unit,'( (es13.6,2x)  )',advance="no")  Ielm


                    enddo
                    write(drr_spectrum_unit,'(" "  )') 



                enddo ! inu
              enddo ! imu
            enddo ! idelta
          enddo ! iomega
        enddo ! nq_int
        close(mat_elem_unit)
      enddo ! iproc=1,nproc

      !write_bdn_idx=.false.
      !do bnd_idx=1,num_wann*num_wann*num_wann*num_wann
         !alpha: do iq=1,nq_int
          !do imu=modes_min,nmodes
            !do inu=modes_min,nmodes
              !if(abs(Imunu(bnd_idx,imu,inu,iq)).gt.1d-18)then
                !write_bdn_idx(bnd_idx)=.true.
                !cycle alpha
              !endif
            !enddo
          !enddo
        !enddo alpha
      !enddo

      !transitions_nmbr = 0
      !do bnd_idx=1,num_wann*num_wann*num_wann*num_wann
        !if(write_bdn_idx(bnd_idx))&
          !transitions_nmbr = transitions_nmbr + 1 
      !enddo

      !bnd_idx=1
      !do i=1,num_wann
        !do j=1,num_wann
          !do l=1,num_wann
            !do m=1,num_wann
              !if(write_bdn_idx(bnd_idx))&
                !write(drr_spectrum_unit,'(4(I1),3x)',advance='no')m,l,j,i

              !bnd_idx=bnd_idx+1
            !enddo ! m
          !enddo ! l
        !enddo ! j
      !enddo ! i
      !write(drr_spectrum_unit,*)' '

      ! -----------------------v raman intensity output v-----------------------------------------
      !allocate(Imunu_shape(nmodes,nmodes,nq_int,transitions_nmbr))
      !Imunu_shape = 0.0

      !do iq=1,nq_int
        !call loop_percentage('q point',iq,nq_int)
        !DO iomega = 1, laser_nfreq
          !DO idelta = 1, laser_nbroad
            !do imu=modes_min,nmodes
              !do inu=modes_min,nmodes

                !!read(intensity_unit,*) iq_,wq,xq_s(:),mu,nu,w_mu,w_nu,drr_intensity
                !!w_munu = w_mu + w_nu
                !w_munu = w_ph(imu,iq) + w_ph(inu,iq)

                !call utility_frac_to_cart(xq_int(:,iq),xq_s,recip_lattice)
                !write(drr_spectrum_unit,'(i5,2x,3(es13.6,2x),2(i3,2x),2(es13.6,2x)  )',advance="no") iq,xq_s(:),&
                  !imu,inu,w_munu,real( I_munu_tot(imu,inu,iq)*conjg(I_munu_tot(imu,inu,iq)) )

                !transitions_nmbr = 0
                !do bnd_idx=1,num_wann*num_wann*num_wann*num_wann
                  !if(write_bdn_idx(bnd_idx))then
                    
                    !transitions_nmbr = transitions_nmbr + 1 
                    !Imunu_shape(imu,inu,iq,transitions_nmbr) = &
                      !real( Imunu(bnd_idx,imu,inu,iq)*conjg(Imunu(bnd_idx,imu,inu,iq)) )

                    !write(drr_spectrum_unit,'(1(es13.6,2x))',advance="no") &
                      !Imunu_shape(imu,inu,iq,transitions_nmbr)

                  !endif
                !enddo ! bnd_idx
                !write(drr_spectrum_unit,*)' '

              !enddo ! inu
            !enddo ! imu
          !enddo ! idelta
        !enddo ! iomega
      !enddo ! nq_int
      ! -----------------------^ raman intensity output ^-----------------------------------------
      !deallocate(Imunu)
      close(drr_spectrum_unit)

      !call drr_diagr_intensity_to_spectrum(transitions_nmbr,K_munu_tot,Imunu_shape,w_ph)

    ENDIF

  end subroutine drr_diagr_mat_elem_to_intensity




  subroutine drr_diagr_intensity_to_spectrum(I_munu_tot,Imunu,w_ph)
    USE w90_constants, only : dp, ev2cm_1,cmplx_0,pi
    use io_var, only : open_file,error,stdout,err_str,exst
    use parallel_var, only :  idx_q_pp,ionode,nproc,nd_str,nd_fmt,&
      loop_percentage,serialize_index_array
    use w90_comms, only:comms_allreduce,comms_array_split
    use input_param, only : freq_lst,broad_lst,modes_min,prefix,theta,main_drive,&
      laser_nfreq,laser_nbroad,old_wannier_format,system2d,recip_lattice
    use kq_points, only : nq_int,nk_int,wq_int
    use espresso_dynamical_matrix , only : nmodes,nat
    use utility, only : utility_frac_to_cart
    use wannier_window, only :  num_wann
    use kq_points, only : xq_int
    implicit none

    logical                       :: write_bdn_idx(num_wann*num_wann*num_wann*num_wann)
    REAL(kind=dp), allocatable    :: I_munu_tot(:,:,:)
    REAL(kind=dp), allocatable    :: Imunu(:,:,:,:)
    REAL(kind=dp)                 :: w_ph(nmodes,nq_int)


    REAL(kind=dp), allocatable    :: Imunu_shape(:,:,:,:)
    INTEGER                       :: num_wann4
    INTEGER                       :: ii,bnd_idx_tot
    INTEGER                       :: iq,iq_,mu,nu, iqph,nlines,idx,iw,ib
    INTEGER                       :: k,idelta,iomega
    INTEGER                       :: imu,inu,i,j,l,m,iproc
    INTEGER                       :: i_,j_,l_,m_,bnd_idx
    INTEGER                       :: mat_elem_unit
    character (len=999)           :: FNAME_out
    REAL(kind=dp)                 :: xq_int_(3),wmu_nu_,wq_int_,omega_,broad_
    REAL(kind=dp)                 :: w_munu_,w_munu
    REAL(kind=dp)                 :: xq_s(3) ,real_tmp
    REAL(kind=dp), external       ::  w0gauss,bose_occupation

    REAL(kind=dp)                 :: bose_tab(nmodes,nq_int) 

    REAL(kind=dp),    allocatable :: drr_spectrum(:,:,:),drr_spectrum_tot(:,:)

      ! -----------------------v raman spectrum output v-----------------------------------------
      freq_lst=freq_lst*ev2cm_1
      broad_lst=broad_lst*ev2cm_1

      do iq=1,nq_int
        do inu=modes_min,nmodes
          bose_tab(inu,iq) = bose_occupation(w_ph(inu,iq),theta*ev2cm_1) + 1.0_dp
        enddo ! inu
      enddo ! nq_int


      num_wann4 = num_wann*num_wann*num_wann*num_wann

      write_bdn_idx=.false.
      do bnd_idx=1,num_wann4
        alpha: do iq=1,nq_int
          do imu=modes_min,nmodes
            do inu=modes_min,nmodes
              if(Imunu(imu,inu,iq,bnd_idx).gt.1d-18)then
                write_bdn_idx(bnd_idx)=.true.
                cycle alpha
              endif
            enddo
          enddo
        enddo alpha
      enddo


      FNAME_out=trim(adjustl(prefix))//'_drr_diagr_spectrum.d'
      WRITE(stdout,'(5x,"writing output file named: ",a)')trim(adjustl(FNAME_out))

      call open_file(drr_spectrum_unit,trim(adjustl(FNAME_out)))

      write(drr_spectrum_unit,'(a,es13.7)') '# Raman spectrum computed for omega_{L} = ', laser_freq_lst(1) 
      write(drr_spectrum_unit,'(a)') '# raman shift (cm^{-1}) | broadening (cm^{-1}) |  Raman intensity'
      write(drr_spectrum_unit,'("# transition labels: ")') 

      bnd_idx=1
      bnd_idx_tot = 0
      do i=1,num_wann
        do j=1,num_wann
          do l=1,num_wann
            do m=1,num_wann
              if(write_bdn_idx(bnd_idx))then
                write(drr_spectrum_unit,'(4(I1),3x)',advance='no')m,l,j,i
                bnd_idx_tot = bnd_idx_tot + 1
              endif

              bnd_idx=bnd_idx+1
            enddo ! m
          enddo ! l
        enddo ! j
      enddo ! i
      write(drr_spectrum_unit,*)' '
      write(drr_spectrum_unit,'("# number of transition",i4)') bnd_idx_tot

      allocate(Imunu_shape(nmodes,nmodes,nq_int,bnd_idx_tot))
      Imunu_shape = 0.0

      ii = 0
      do i=1,num_wann4
        if(write_bdn_idx(i))then
          ii = ii +1
          Imunu_shape(:,:,:,ii) = Imunu(:,:,:,i)
        endif
      enddo ! i

      deallocate(Imunu)










      allocate(drr_spectrum_tot(size(freq_lst),size(broad_lst)))
      drr_spectrum_tot = 0.0_dp
      do iq=1,nq_int
        call loop_percentage('computing spectrum tot',iq,nq_int)
        do inu=modes_min,nmodes
          do imu=modes_min,nmodes
            w_munu = w_ph(imu,iq) + w_ph(inu,iq)
            do ib=1,size(broad_lst)
              do iw=1,size(freq_lst)
                !real_tmp = ( freq_lst(iw) - w_munu ) / (broad_lst(ib))
                !call loop_percentage('computing spectrum tot',iw,size(freq_lst))
                drr_spectrum_tot(iw,ib) = drr_spectrum_tot(iw,ib) +&
                  + w0gauss ( ( freq_lst(iw) - w_munu ) / (broad_lst(ib)), -66)  / (broad_lst(ib)) &! lorentzian
                  !+ broad_lst(ib) / (freq_lst(iw)*freq_lst(iw) + broad_lst(ib)*broad_lst(ib)) / pi &! lorentzian
                !1.0d0 / (1.0 +  real_tmp * real_tmp ) / pi / broad_lst(ib) &
                *  I_munu_tot(imu,inu,iq) * wq_int(iq) &
                  * bose_tab(imu,iq) * bose_tab(inu,iq)
              enddo ! inu
            enddo ! imu
          enddo ! nq_int
        enddo ! broad
      enddo ! freq

      deallocate(I_munu_tot)


      allocate(drr_spectrum(size(freq_lst),size(broad_lst),bnd_idx_tot))
      drr_spectrum = 0.0_dp
      do iq=1,nq_int
        call loop_percentage('computing raman spectrum',iq,nq_int)
        do inu=modes_min,nmodes
          do imu=modes_min,nmodes
            w_munu = w_ph(imu,iq) + w_ph(inu,iq)

            real_tmp = wq_int(iq) * bose_tab(imu,iq) * bose_tab(inu,iq)
            !* (bose_occupation(w_ph(imu,iq),theta*ev2cm_1) + 1.0_dp) &
            !* (bose_occupation(w_ph(inu,iq),theta*ev2cm_1) + 1.0_dp)

            do bnd_idx=1,bnd_idx_tot
              do ib=1,size(broad_lst)
                do iw=1,size(freq_lst)
                  drr_spectrum(iw,ib,bnd_idx) = drr_spectrum(iw,ib,bnd_idx) &
                    + w0gauss ( ( freq_lst(iw) - w_munu ) / (broad_lst(ib)), -66)  / (broad_lst(ib)) &! lorentzian
                    !+ broad_lst(ib) / (freq_lst(iw)*freq_lst(iw) + broad_lst(ib)*broad_lst(ib)) / pi &! lorentzian
                  !+ broad_lst(ib) / pi&
                  !/ ( broad_lst(ib)*broad_lst(ib) +  ( freq_lst(iw) - w_munu ) * ( freq_lst(iw) - w_munu ) )    &
                  * Imunu_shape(imu,inu,iq,bnd_idx) * real_tmp


                enddo ! broad
              enddo ! freq

            enddo ! inu
          enddo ! imu
        enddo ! nq_int
      enddo ! transitions



      do ib=1,size(broad_lst)
        do iw=1,size(freq_lst)
          call loop_percentage('writing raman spectrum',iw,size(freq_lst))
          write(drr_spectrum_unit,'( 2(es13.7,2x) )', advance="no") freq_lst(iw), broad_lst(ib)

          write(drr_spectrum_unit,'( (es13.7,2x) )', advance="no") drr_spectrum_tot(iw,ib)

          do bnd_idx=1,bnd_idx_tot
            write(drr_spectrum_unit,'( (es13.7,2x) )', advance="no") drr_spectrum(iw,ib,bnd_idx)
          enddo ! transitions
          write(drr_spectrum_unit,'(" ")')

        enddo ! broad
      enddo ! freq

      freq_lst=freq_lst/ev2cm_1
      broad_lst=broad_lst/ev2cm_1

      ! -----------------------^ raman spectrum output ^-----------------------------------------



      close(drr_spectrum_unit)

  end subroutine drr_diagr_intensity_to_spectrum

end Module double_resonant_raman

