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
! This routine performs migdal eliashberg calculations using the
!  symmetry of omega_n ---> -omega_n of the Green functions
!
! The grid of points q should be included in the k-points grid
! To do, the number of q-points must be contained in the k-point grid
!
!  Important! units:
!                      g_mu_red   =eV^2/bohr
!                      beta       =1/eV
!                      pn         = eV
!                      w2_interp   = eV**2
!                      theta      = eV
!                      gap        = eV  is actually phi_n
!                      Z          = adimensional = pn*Z_n
!                      mu*        = adimensional
!                      kernel     = adimensional
!                      gap_init   = entered in meV, converted in eV (gap_init_eV)
! ----------------------------------------------------------------------------------
!                      
!      Remember QE eigenvectors for g transformation are in rydberg !!!
!              Additional Ryd2eV prefactor
!
!        To obtain lambda from g_mu standard, we have to do:
!       
!           lambda= Ryd2eV * \sum_nu \sum_kn,qm |g_kn,k+qm|^2 *
!                        delta(E_kn) * delta(E_k+qm) /(omega_{q\nu}^2 N(0) N_k N_q)
!                        
!        This is equivalent at sayng that g_mu is
!
!              |g_mu|^2 = 2 \omega |g|^2 / Ryd2eV
!
!   Note: gap_old and gap_new in this routine are actually phi_old, phi_new,
!         namely the anomalous parts of the self-energy
!
!
!     by Matteo Calandra
!-------------------------------------------------------------------------------
!This is the main driver for the solution of the anisotropic Migdal-Eliashberg equation
subroutine migdal_eliashberg_symmetric (nrpts, nrpts_q, irvec, irvec_q, ndegen, ndegen_q, &
     g_int, real_lattice, recip_lattice, nel, nel_r, bands, efermi_calc, stdout)
  use w90_constants, only : pi,twopi, cmplx_0, cmplx_i, cmplx_1, bohr, ryd2eV, dp
  use migdal
  use computing_var, only : g_op_r
  use parallel_var, only : pe_id, nproc, irecvbuf, idispls
  use kq_points, only : nk_int, nq_int, xq_int, xk_int, nq, lnkfs, nk_tot_gen, imap_par_q
  use io_var, only : io_file_unit, io_time
  use cpu_timing, only : time_all, time_read_dynmat, time_interpolate, time_transf_g, &
                  time_me_loop, time_efermi
  use input_param, only : read_modes, interp_mode_file, interp_dyn_file, prefix, ef_from_input, theta, efermi, &
       Fourier_interp_dyn,wan_start,wan_end, fast_fourier
  use wannier_window, only : num_wann, gw_R, num_kpts, ham_r, num_kpts
  use espresso_dynamical_matrix, only : nat,amass,celldm,ntyp,ityp, nmodes, gridR, nR, force_c
  use utility, only : utility_frac_to_cart, define_band_string, transf_gcart_normal_modes_basis
  use quter_standalone, only : fftinterp_mat2
  !
  implicit none
  include 'mpif.h'
  INTEGER, PARAMETER :: memory_dyn=7392000 ! nmodes*(nmodes+1)*1000*16 slightly more than 7 Mega for nmodes=21
  integer :: nrpts, nrpts_q, stdout, isizevec
  integer :: irvec(3,3*num_kpts),irvec_q(3,3*nq)
  integer :: ndegen(3*num_kpts),ndegen_q(3*nq)
  real(kind=dp) :: nel, nel_r, efermi_calc
  real(kind=dp) :: real_lattice(3,3), recip_lattice(3,3),bands(num_wann,nk_int)
  complex(kind=dp) :: g_int(num_wann, num_wann, nmodes)
  !
  logical :: conv
  logical, allocatable :: kpq_on_Fsurface(:),k_on_Fsurface(:), wann_on_Fsurf(:,:)
  integer :: iqph, i, j, k , nu, mu, iom, jom, iqs, kpq_int, info, iqph_start_buf, iter
  integer :: num_k_on_Fsurface, num_kpq_on_Fsurface, ios, ikpq_on_Fsurf, lstr_iter
  integer :: idynunit, nq_buffer, dyn_buffer_size, ime_unit, ime_av_unit, ime_unit_partial, icnt  
  integer :: num_kpq_onFS_all, ig_unit_pe
  integer :: num_wann_redi, num_wann_redj, istride
  integer :: nproc_, nk_int_
  integer, allocatable :: imap_wann_i(:), imap_wann_j(:), numqall(:)
  real(kind=dp) :: pn_minus_pnp2, pn_plus_pnp2, dosef, gap_threshold_eV, dosweight
  real(kind=dp) :: pioverbeta, beta, pn, pnp, pnp2, twopioverbeta, dosweightall
  real(kind=dp) :: rerror, imerror,  gap_init_eV, sqrtryd2eV, ryd2eV2
  real(kind=dp) :: fracplus, fracminus, arg
  real(kind=dp) :: sigma_me_, ME_Fermi_thickness_
  real(kind=dp) :: xq_s(3), k_int(3), q_phonon(3)
  real(kind=dp), allocatable :: weight(:,:)
  real(kind=dp),allocatable :: eig_int(:), eig_int_q(:)
  REAL(kind=dp), ALLOCATABLE    ::  g2(:,:,:),w2_interp(:),twow(:)
  real(kind=dp), allocatable :: propagator(:), propagator_minus(:)
  complex(kind=dp), allocatable :: kernel(:,:), kernel_sc(:), kernel_minus(:,:)
  complex(kind=dp), allocatable :: zz_interp(:,:,:), dyn_interp(:,:,:)
  COMPLEX(kind=dp), ALLOCATABLE :: g_mu(:,:,:) , average_gap(:,:)
  complex(kind=dp), allocatable :: sqrt_factor(:)
  complex(kind=dp), allocatable :: g_mu_red(:,:,:)
  complex(kind=dp), allocatable :: scratchgap(:,:,:),scratchZ(:,:,:)
  complex(kind=dp), allocatable :: gap_old_scra(:,:), z_old_scra(:,:)
  complex(kind=dp), allocatable :: gap_new_scra(:,:), z_new_scra(:,:)
  complex(kind=dp),allocatable :: g_op_r_(:,:,:,:,:)
  complex(kind=dp),allocatable :: g_int_k(:,:,:,:)

  integer :: iscratchunit
  integer :: ir,irq

  character(len=4) :: stringiter
! functions
  real(kind=dp) :: dos_ef, w0gauss

!  ------------ This is to check lambda value -------------------
   real(kind=dp) :: lambda_check, lambda_check_sum 
!  ---------------------------------------------------------------
  wan_start=1
  wan_end=num_wann
  beta=1.d0/theta
  pioverbeta=pi/beta
  twopioverbeta=2.d0*pi/beta
  gap_init_eV=gap_init/1000.0
  gap_threshold_eV=gap_threshold/1000.0
  sqrtryd2eV=sqrt(ryd2eV)
  ryd2eV2=ryd2ev*ryd2eV
  g_op_r=g_op_r*sqrt(Ryd2eV)
  arg=celldm(1)*bohr/twopi

  allocate(irecvbuf(nproc))
  allocate(idispls(nproc))
  allocate(numqall(nproc))

  allocate(imap_wann_i(num_wann))
  allocate(imap_wann_j(num_wann))
  allocate(wann_on_Fsurf(num_wann,nk_int))
  allocate(eig_int(num_wann), eig_int_q(num_wann))
  allocate(g_mu(num_wann,num_wann,nmodes))
  allocate(g_mu_red(num_wann,num_wann,nmodes))
  allocate(g2(num_wann,num_wann,nmodes))
  allocate(propagator(nmodes))
  allocate(propagator_minus(nmodes))
  allocate(gap_old_scra(num_wann,nmatsu))
  allocate(z_old_scra(num_wann, nmatsu))
  allocate(gap_new_scra(num_wann,nmatsu))
  allocate(z_new_scra(num_wann,nmatsu))

  allocate(k_on_Fsurface(nk_int))
  allocate(kpq_on_Fsurface(nq_int))
  allocate(om_matsu(nmatsu))

  time_all(1)=io_time()

  write(stdout,*) 
  write(stdout,*) 'Migdal Eliashberg anysotropic calculation '
  write(stdout,*) 'Linearized Equations '
  write(stdout,*)
  if(.not.lnkfs) then
     write(stdout,'( " number of k-points ion the grid=",1i12 )') nk_tot_gen
  endif
  write(stdout,'( " number of k-points at e_f =",1i12 )') nk_int
  if(nq_int*nproc.eq.nk_int) then
     write(stdout,'( " number of k+q-points at e_f/pe =",1i12)') nq_int
  else
     write(stdout,'( " number of k+q-points at e_f - Breakdown over pe ")') 

     ios=0
     call mpi_allgather(nq_int, 1,   MPI_INTEGER,  numqall, 1 ,MPI_INTEGER, &
           MPI_COMM_WORLD, ios)
     if(ios.ne.0)  write(stdout,*) 'problem in mpi_allgather of nq_int '
     do i=1, nproc
       write(stdout,'(1i6,",")',advance='no') numqall(i)
     enddo
  endif

  write(stdout,'( " Temperature (K) =",1f12.6)') theta*11605.0
  write(stdout,'( " mustar=",1f16.8)') mustar 
  write(stdout,'( " number of matsubara frequencies =",1i8)') nmatsu 
  write(stdout,'( " smallest matsubara frequency =",1f12.6," (meV)")') pioverbeta*1000.d0
  write(stdout,'( " largest matsubara frequency =",1f12.6," (meV)")')  & 
       pioverbeta*(2*nmatsu-1.d0)*1000.d0 
  write(stdout,'( " Initial gap  kind = ",1a20)') initialize 
  write(stdout,'( " Initial gap size =",1f16.8," (meV)")') gap_init 
  write(stdout,'( " Threashold for gap  convergence (meV) =",1f16.8)') gap_threshold 
  write(stdout,'( " Smearing for dos (eV) =",1f16.8)') sigma_me 
  write(stdout,'( " Mixing  parameter is =",1f16.8)') alpha_mix_me 
  if(read_saved_g2) then 
    write(stdout,'( " Reading g2 matrix elements from file")') 
  endif

  write(stdout,*)

  deallocate(numqall)
  
  time_efermi(1)=io_time()

  !
  ! Open files for writing
  !  (warning, here only one processor should open the file)
  !
  
  dosef=dos_ef(0, sigma_me, efermi_calc, bands, nk_int, num_wann,.false.)& 
       *real(nk_int,dp)/real(nk_tot_gen,dp)/2.0 !per spin
   !questo fattore fa si che io rinormalizzi la dos correttamente contando il numero di punti k
   !che ho generato

  write(stdout,*) 'The DOS per spin at e_f (eV) is  ', dosef

  !
  ! determine which are the points k at e_f
  !  (only if the gap at e_f is needed)
  !

     
  wann_on_Fsurf=.false.
  k_on_Fsurface=.true.
  do k=1,nk_int
     do i=1,num_wann
        if(dabs(bands(i,k)-efermi_calc).lt.ME_Fermi_thickness) then
           wann_on_Fsurf(i,k)=.true.
        endif
     enddo
  enddo
  
  num_k_on_Fsurface=nk_int
  kpq_on_Fsurface=.true.
  num_kpq_on_Fsurface=nq_int
     
  ! ----- test on reshuffling-------
!  wann_on_Fsurf=.true.
  ! -----------------
 

  !
  !  calculate weights
  !


  allocate(weight(num_wann,num_kpq_on_Fsurface))

  weight=0.d0
  dosweight=0.d0
  ikpq_on_Fsurf=0
  do iqph=1,nq_int
     kpq_int=imap_par_q(iqph)
     if( kpq_on_Fsurface(iqph) ) then
        ikpq_on_Fsurf=ikpq_on_Fsurf+1
        icnt=0
        do i=1,num_wann
           if(wann_on_Fsurf(i,kpq_int)) then
              icnt=icnt+1
              weight(icnt,ikpq_on_Fsurf)=w0gauss( (bands(i, kpq_int) - efermi_calc  ) / sigma_me , 0) &
                   / sigma_me 
              dosweight=dosweight+weight(icnt,ikpq_on_Fsurf)
           endif
        enddo
     endif
  enddo

  dosweight=dosweight/dosef/real(nk_tot_gen,dp)
  write(stdout,*) '  Check on total dos (it should be 1 if run on single proc.)', dosweight 
  
  weight=weight/dosef/real(nk_tot_gen,dp)



  time_efermi(2)=io_time()-time_efermi(1)


  write(stdout,*) 'Elapsed time in calculating Fermi Energy and weights ', &
       time_efermi(2),' seconds'

  allocate(kernel(num_wann,num_wann))
  allocate(kernel_minus(num_wann,num_wann))
  allocate(kernel_sc(num_wann))
  allocate(sqrt_factor(num_wann))
  allocate(z_old(num_wann,nmatsu,nq_int))
  allocate(z_new(num_wann,nmatsu,nk_int))
  allocate(scratchgap(num_wann, nmatsu, nk_int))
  allocate(scratchZ(num_wann, nmatsu, nk_int))
  allocate(gap_old(num_wann, nmatsu,nq_int))
  allocate(gap_new(num_wann,nmatsu,nk_int))
  allocate(average_gap(nmatsu,3))

  ios=0
  call mpi_allgather(size(z_old), 1,   MPI_INTEGER,  irecvbuf, 1 ,MPI_INTEGER, &
           MPI_COMM_WORLD, ios)
  if(ios.ne.0)  write(stdout,*) 'problem in mpi_allgather of nq_int '

  idispls(1)=0
  do i=1,nproc-1
     idispls(i+1)=idispls(i)+irecvbuf(i)
  enddo

!  istride=num_wann*nmatsu*num_k_on_Fsurface
  !  gap_threshold_eV=gap_threshold_ev /real(istride,dp)

  !     here inizialize and z0 with their bare result:

  do iom=1,nmatsu
     pn=pioverbeta*(2.d0*iom-1)
     om_matsu(iom)=pn
     z_old(:,iom,:)=om_matsu(iom)*cmplx_1
     z_new(:,iom,:)=cmplx_0
     gap_old(:,iom,:)=cmplx_0
     gap_new(:,iom,:)=cmplx_0
  enddo


  !
  ! Initialize the gap function
  !
  if(trim(adjustl(initialize)).eq.'step') then
     call init_gap_step_k_symmetric(Gap_init_ev,nmatsu,num_wann, nk_int,nq_int, z_old, gap_old, om_matsu, &
          dosef, wann_on_Fsurf, kpq_on_Fsurface)


!
! collect contribution over the different processors
!

     scratchZ=cmplx_0
     
     call mpi_allgatherv(z_old, size(z_old),   MPI_DOUBLE_COMPLEX,  scratchZ, irecvbuf , idispls, MPI_DOUBLE_COMPLEX, &
           MPI_COMM_WORLD, ios)
     if(ios.ne.0)  write(stdout,*) 'problem in mpi_allgather of z_old '

     call mpi_allgatherv(gap_old, size(gap_old),   MPI_DOUBLE_COMPLEX,  scratchgap, irecvbuf, idispls, MPI_DOUBLE_COMPLEX, &
           MPI_COMM_WORLD, ios)
     if(ios.ne.0)  write(stdout,*) 'problem in mpi_allgather of gap_old '

     call calculate_average_gap_symmetric(num_wann, nmatsu, nk_int, xk_int, nk_tot_gen, scratchZ, scratchgap, om_matsu, &
          k_on_Fsurface, wann_on_Fsurf, bands, efermi_calc, sigma_me, dosef, average_gap)

     gap_old=gap_old/average_gap(1,1)*gap_init_eV
!
     scratchgap=cmplx_0

     call mpi_allgatherv(gap_old, size(gap_old),   MPI_DOUBLE_COMPLEX,  scratchgap, irecvbuf, idispls, MPI_DOUBLE_COMPLEX, &
          MPI_COMM_WORLD, ios)
     if(ios.ne.0)  write(stdout,*) 'problem in mpi_allgather of gap_old '


     call calculate_average_gap_symmetric(num_wann, nmatsu, nk_int, xk_int, nk_tot_gen, scratchZ, scratchgap, om_matsu, &
          k_on_Fsurface, wann_on_Fsurf, bands, efermi_calc, sigma_me, dosef, average_gap)


     elseif(trim(adjustl(initialize)).eq.'from_file') then
!        call read_z_and_gap_from_file(nmatsu, nk_int, nq_int, num_wann, num_k_on_Fsurface, k_on_Fsurface,&
!     num_kpq_on_Fsurface, theta, mustar, efermi_calc, bands, wann_on_Fsurf, om_matsu, z_old, gap_old, iunit, stdout)
        return
  elseif(trim(adjustl(initialize)).eq.'random') then
     write(stdout,*) 'gap random must be done'
     return
!     call init_gap_random_k(Gap_init_eV,nmatsu,nk_int,num_wann_red,gap_old)
  endif


  if(pe_id.eq.1) then
      iter=0
      ime_unit_partial=io_file_unit()
      call define_band_string(iter,stringiter,lstr_iter)
      open(unit=ime_unit_partial,file=trim(adjustl(prefix))//'_ME.iter_'//trim(adjustl(stringiter)),&
           status='unknown',form='formatted')

  else
        ime_unit_partial=stdout
!           open(unit=ime_unit_partial,file='/dev/null', status='unknown',form='formatted') 
  endif


  call dump_selfE_symmetric(nmatsu, nk_int, nq_int, nk_tot_gen, num_wann, k_on_Fsurface,&
                  theta, mustar, efermi_calc, bands, wann_on_Fsurf, om_matsu, &
                  scratchZ, scratchgap, gap_threshold_eV, ime_unit_partial)


if(pe_id.eq.1) close(ime_unit_partial)





!  nq_buffer=dyn_buffer_size(nq_int,nmodes,memory_dyn)


        allocate(zz_interp(nmodes,nmodes,1))
        allocate(w2_interp(nmodes))
allocate(twow(nmodes))

        !
        ! allocate dynamical matrices
        !


allocate(dyn_interp(nmodes,nmodes,1))   

        if(.not.Fourier_interp_dyn) then
idynunit=io_file_unit()
        open(unit=idynunit,file=trim(adjustl(interp_dyn_file)),&
                        status='unknown',form='formatted') 
rewind(idynunit) 
        endif

        !
        !
        !

        ! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        ! %%%%% main loop starting here %%%%%%
        ! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        time_read_dynmat(2)=io_time()
        time_interpolate(2)=io_time()
time_transf_g(2)=io_time()

#ifdef TIMING  
        time_fft_r2k_int(2)=io_time()
        time_get_Uint(2)=io_time()
time_UgU(2)=io_time()
#endif

        !
        ! I open one file per pe with the matrix elements
        !


        ig_unit_pe=io_file_unit()
        call define_band_string(pe_id,stringiter,lstr_iter)
open(unit=ig_unit_pe,file=trim(adjustl(prefix))//'_g2.pe_'//trim(adjustl(stringiter)),&
                status='unknown',form='unformatted')
rewind(ig_unit_pe)

        if(.not.read_saved_g2) then
        write(ig_unit_pe) nproc, nk_int, sigma_me, ME_Fermi_thickness 
        else
        read(ig_unit_pe) nproc_, nk_int_, sigma_me_, ME_Fermi_thickness_
        if(nproc_.ne.nproc) then
        write(stdout,*) ' Wrong number of processor in saved g2, recalculating!'
        read_saved_g2=.false.
        endif
        if(nk_int_.ne.nk_int) then
        write(stdout,*) ' Wrong number of k-points in saved g2, recalculating!'
        read_saved_g2=.false.
        endif
        if((sigma_me_-sigma_me).gt.1.d-6) then
        write(stdout,*) ' Wrong values of sigma  in saved g2, recalculating!'
        read_saved_g2=.false.
        endif
        if((ME_Fermi_thickness_-ME_Fermi_thickness).gt.1.d-6) then
        write(stdout,*) ' Wrong values of ME_Fermi_thickness in saved g2, recalculating!'
        read_saved_g2=.false.
        endif
        endif



! write(stdout,*)
        ! write(stdout,*) 'Initial choice for the average Gap over all Fermi sheets :'
! write(stdout,*)
        ! write(stdout,*) '   Re[Delta], Im[Delta], Re[phi], Im[phi], Re[Z], Im[Z]'
        ! write(stdout,*) '---------------------------------------------------------'
        ! write(stdout,'(6F12.8)')  (real(average_gap(1,j),dp),aimag(average_gap(1,j)),j=1,3)
        ! write(stdout,*) '---------------------------------------------------------'

        rerror=1000.0
        imerror=1000.0
 
  iter=1


  if(fast_fourier) then
    allocate(g_op_r_(num_wann,num_wann,nmodes,nrpts_q,nrpts))
    do i=1,num_wann
      do j=1,num_wann
        do mu=1,nmodes
          do ir=1,nrpts
            do irq=1,nrpts_q
              g_op_r_(i,j,mu,irq,ir) = g_op_r(i,j,mu,ir,irq)
            end do
          end do
        end do
      end do
    end do
    deallocate(g_op_r)
    allocate(g_int_k(num_wann,num_wann,nmodes,nrpts_q))
  end if   


  loop_scf: do while((rerror.gt.gap_threshold_eV.or.imerror.gt.gap_threshold_eV) &
       .and.iter.le.nitermax)
     

     z_new=cmplx_0
     gap_new=cmplx_0
     

! --------------------------------
!  This is to check lambda value
!     
     lambda_check=0.d0
!----------------------------------
     loop_on_k :    do k=1, nk_int
        if(k_on_Fsurface(k)) then        
           k_int=xk_int(:,k)

           !
           ! Determine which wannier functions at k are on the FS
           !     
           
           num_wann_redi=0
           imap_wann_i=0
           do i=1,num_wann
              if(dabs(bands(i,k)-efermi_calc).lt.ME_Fermi_thickness) then
                 num_wann_redi=num_wann_redi+1
                 imap_wann_i(num_wann_redi)=i
              endif
           enddo
           if(iter.eq.1.and..not.read_saved_g2) then
             if (fast_fourier) then
               time_interpolate(1)=io_time()
               call interp_on_k_before_q(k_int, irvec, ndegen, num_wann,nmodes,nrpts,nrpts_q, g_int_k,g_op_r_,num_kpts)
               time_interpolate(2)=time_interpolate(2)+io_time()-time_interpolate(1)
             end if
           end if
           
! ----------  test on reshuffling --------
!           num_wann_redi=num_wann
!           do i=1,num_wann
!              imap_wann_i(i)=i
!           enddo
! ---------------------------
           ikpq_on_Fsurf=0           
 
           time_me_loop(1)=io_time()
           loop_on_kplusq : do iqph=1,nq_int
              kpq_int=imap_par_q(iqph)
              if(kpq_on_Fsurface(iqph))  ikpq_on_Fsurf=ikpq_on_Fsurf+1
              if(kpq_on_Fsurface(iqph).and.kpq_int.ne.k) then   !I exclude gamma as both lambda and coulomb diverge

                 
                 !
                 ! Determine which wannier functions at kpq are on the FS
                 !
                 
                 num_wann_redj=0
                 imap_wann_j=0
                 do j=1,num_wann
                    if(dabs(bands(j,kpq_int)-efermi_calc).lt.ME_Fermi_thickness) then
                       num_wann_redj=num_wann_redj+1
                       imap_wann_j(num_wann_redj)=j
                    endif
                 enddo
! ----------  test on reshuffling--------
!                 num_wann_redj=num_wann
!                 do j=1,num_wann
!                    imap_wann_j(j)=j
!                 enddo
!---------------------------
                 !
                 !   Calculate dynamical matrices for point q
                 !
                 do j=1,3
                    q_phonon(j)=xq_int(j,iqph)-xk_int(j,k)
                 enddo

                 time_read_dynmat(1)=io_time()
                 
                 call utility_frac_to_cart(q_phonon,xq_s,recip_lattice)
		 
                 xq_s=xq_s*arg
                                                         
                 call fftinterp_mat2(xq_s,nat, nR, gridR, force_c, dyn_interp(1,1,1))
                 zz_interp(:,:,1)=dyn_interp(:,:,1)
                 call dyndia (xq_s,nmodes, nat, ntyp, ityp, amass, 0,&
                      zz_interp(1,1,1),w2_interp)
                 
                 w2_interp=w2_interp*ryd2eV2


                 time_read_dynmat(2)=time_read_dynmat(2)+io_time()-time_read_dynmat(1)
 

                 if((num_wann_redi.eq.0.or.num_wann_redj.eq.0).and.iter.eq.1) then
                    write(stdout,*) 'Problem in determining wannier at Ef'
                    write(stdout,*) 'Insulator ? Too few k/q points ?'
                    write(stdout,*) num_wann_redi, num_wann_redj
                    return
                 endif
                 
                 if(iter.eq.1.and..not.read_saved_g2) then

                    time_interpolate(1)=io_time()
                    if (fast_fourier) then
                      call interp_on_q_after_k(k_int, irvec, q_phonon,irvec_q,ndegen,ndegen_q, &
                      & num_wann,nmodes, ham_r ,nrpts,nrpts_q, g_int,g_int_k,g_op_r_,num_kpts, nq, &
                      & eig_int,eig_int_q)
                    else
                         !num_wann,nmodes, ham_r ,nrpts,nrpts_q, g_int,gw_R,num_kpts, nq, &
                      call interp_on_k_and_q(k_int, irvec, q_phonon,irvec_q,ndegen,ndegen_q, &
                         num_wann,nmodes, ham_r ,nrpts,nrpts_q, g_int,g_op_r,num_kpts, nq, &
                         eig_int,eig_int_q) 
                    end if
                    
                    time_interpolate(2)=time_interpolate(2)+io_time()-time_interpolate(1)
                    
                    time_transf_g(1)=io_time()
                    call transf_gcart_normal_modes_basis(num_wann,nmodes,&
                         zz_interp(1,1,1),g_int,g_mu)
                    
                    time_transf_g(2)=time_transf_g(2)+io_time()-time_transf_g(1)
                    
                    !
                    ! I reshuffle the g so that only the first num_wann_redi and num_wann_redj
                    !   are on the Fermi surface
                    !
                 
                 
                    call reshuffle_g(num_wann, num_wann_redi, num_wann_redj, imap_wann_i, imap_wann_j,nmodes, &
                         g_mu, g_mu_red)
                 
                    do i=1,num_wann_redi
                       do j=1,num_wann_redj
                          do mu=1,nmodes
                             g2(i,j,mu)=real(g_mu_red(i,j,mu)*conjg(g_mu_red(i,j,mu)),dp)
                          enddo
                       enddo
                    enddo
                    
                    
                    write(ig_unit_pe) (((g2(i,j,mu),mu=1,nmodes),j=1,num_wann_redj),i=1,num_wann_redi)
										do i=1,num_wann_redi
										do j=1,num_wann_redj
										do mu=1,nmodes
											write(500+pe_id,*) g2(i,j,mu)
										end do
										end do
										end do
										flush(500+pe_id)

                 else

                    g2=0.d0
                    read(ig_unit_pe) (((g2(i,j,mu),mu=1,nmodes),j=1,num_wann_redj),i=1,num_wann_redi)

                 endif
                 !----------------------------------------------------------------------------------------------------------
                 !   This for testing the value of lambda
                 !                
                 
                 
                 if(iter.eq.1) then
                    do i=1,num_wann_redi
                       do j=1,num_wann_redj
                          do mu=1,nmodes
                             
                             lambda_check=lambda_check+ g2(i,j,mu)/w2_interp(mu)    &
                                  /real(nk_tot_gen,dp)*weight(j,ikpq_on_Fsurf)*   &
                                  w0gauss( (bands(imap_wann_i(i), k) - efermi_calc  ) / sigma_me , 0) &
                                  / sigma_me
                          enddo
                          
                       enddo
                    enddo
                 endif
                 !----------------------------------------------------------------------------------------------------------              
                    
                 
                 call reshuffle_Z_and_gap_symmetric(num_wann, nmatsu, num_wann_redj, imap_wann_j, &
                      z_old_scra, gap_old_scra, z_old(:,:,iqph), gap_old(:,:,iqph))


                 z_new_scra=cmplx_0
                 gap_new_scra=cmplx_0
                 
                 
                 matsubara_nprime :do jom=1,nmatsu
                    pnp=om_matsu(jom)
                    pnp2=pnp*pnp
                    
                    
                    sqrt_factor=cmplx_0
                    do j=1,num_wann_redj
                       sqrt_factor(j)=pioverbeta*weight(j,ikpq_on_Fsurf)/(sqrt(real(z_old_scra(j,jom)*z_old_scra(j,jom)+ &
                            gap_old_scra(j,jom)*gap_old_scra(j,jom),dp)))
                    enddo
                    

                    !
                    ! Coulomb kernel
                    !
                    do j=1,num_wann_redj
                       kernel_sc(j)=-2.d0*mustar*sqrt_factor(j)
                    enddo

                    
                    matsubara_n : do iom=1,nmatsu
                       pn=om_matsu(iom)
                       pn_minus_pnp2=(pn-pnp)*(pn-pnp)
                       pn_plus_pnp2=(pn+pnp)*(pn+pnp)
                       
                       
                       !
                       !calculate phonon GF (propagator)
                       ! (here w2_interp are in eV**2 )
                       !
                       
                       do mu=1,nmodes
                          fracplus=1.d0/(pn_plus_pnp2+w2_interp(mu))
                          fracminus=1.d0/(pn_minus_pnp2+w2_interp(mu))
                          propagator(mu)= fracminus+fracplus
                          propagator_minus(mu)=fracminus-fracplus
                       enddo
                       
                       propagator=propagator*dosef
                       propagator_minus=propagator_minus*dosef

                       !
                       !calculate phonon kernel
                       !
                       
                       kernel=cmplx_0
                       kernel_minus=cmplx_0
                       do i=1,num_wann_redi
                          do j=1,num_wann_redj
                             do mu=1,nmodes
                                kernel(i,j)=kernel(i,j) +g2(i,j,mu)*propagator(mu)
                                kernel_minus(i,j)=kernel_minus(i,j) +g2(i,j,mu)*propagator_minus(mu)
                             enddo
                          enddo
                       enddo
                       
                       !
                       ! divide kernel for R square root factor
                       !
                       
                       do i=1,num_wann_redi
                          do j=1,num_wann_redj
                             kernel(i,j)=kernel(i,j)*sqrt_factor(j)
                             kernel_minus(i,j)=kernel_minus(i,j)*sqrt_factor(j)
                          enddo
                       enddo

                       !
                       ! update of z_new and gap_new.
                       !  pioverbeta factor and weight are included in sqrt_factor
                       !
                       
                       do i=1,num_wann_redi
                          do j=1,num_wann_redj
                             
                             z_new_scra(i,iom)=z_new_scra(i,iom)+kernel_minus(i,j)*z_old_scra(j,jom)
                             gap_new_scra(i,iom)=gap_new_scra(i,iom)+&
                                  (kernel(i,j)+kernel_sc(j))*gap_old_scra(j,jom)
                             
                          enddo
                       enddo
                       
                    enddo matsubara_n
                    
                 enddo matsubara_nprime

                 !
                 ! reshuffle back the gap
                 !
                 
                 do i=1, num_wann_redi
                    z_new(imap_wann_i(i),1:nmatsu,k)=z_new(imap_wann_i(i),1:nmatsu,k)+z_new_scra(i,1:nmatsu)
                    gap_new(imap_wann_i(i),1:nmatsu,k)=gap_new(imap_wann_i(i),1:nmatsu,k)+gap_new_scra(i,1:nmatsu)
                 enddo

                 
              endif
              
              
              time_me_loop(2)=time_me_loop(2)+io_time()-time_me_loop(1)


              
              
           enddo loop_on_kplusq


           
        endif
     
        


     enddo loop_on_k

     ios=0
     call mpi_barrier(MPI_COMM_WORLD,info)
     if(ios.ne.0)  write(stdout,*) 'problem in mpi_barrier '     

!  ------------------ This is for lambda check --------------
     if(iter.eq.1) then     
        ios=0
        lambda_check_sum=0.d0
        call mpi_allreduce(lambda_check,lambda_check_sum, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD,ios)
        if(ios.ne.0)  write(stdout,*) 'problem in mpi_allreduce of Z_new '     
        write(stdout,'(" Lambda with this k and q grid is ",1F22.12)') lambda_check_sum
     endif

!----------------------------------------------------
     !
     ! Here sum results over all processors
     !


     time_me_loop(1)=io_time()
     
     scratchZ=cmplx_0
     
     ios=0
     call MPI_allreduce( z_new, scratchZ,  size(z_new), MPI_DOUBLE_COMPLEX, MPI_SUM,  MPI_COMM_WORLD, ioS)
     if(ios.ne.0)  write(stdout,*) 'problem in mpi_allreduce of Z_new '
     ios=0
     !     CALL MPI_ALLREDUCE(sum, c, n, MPI_REAL, MPI_SUM, comm, ierr)
     !     call MPI_Bcast( scratchgap, size(scratchgap), MPI_REAL8, 0,MPI_COMM_WORLD, ios ) 
     !     if(ios.ne.0)  write(stdout,*) 'problem in bcast of Z_new'
     
     
     z_new=cmplx_0

     do k=1,nk_int
        do i=1,num_wann
           do iom=1,nmatsu
              z_new(i,iom,k)=om_matsu(iom)
           enddo
        enddo
     enddo

     do k=1,nk_int
        if(k_on_Fsurface(k)) then
           do i=1,num_wann
              if (wann_on_Fsurf(i,k)) then
                 do iom=1,nmatsu
                    z_new(i,iom,k)=z_new(i,iom,k)+scratchZ(i,iom,k)
                 enddo
              endif
           enddo
        endif
     enddo
     
     ios=0
     call mpi_barrier(MPI_COMM_WORLD,info)
     if(ios.ne.0)  write(stdout,*) 'problem in mpi_barrier '     
     
     scratchgap=cmplx_0
     
     ios=0
     
     call MPI_allReduce( gap_new, scratchgap,  size(gap_new), MPI_DOUBLE_COMPLEX, MPI_SUM,  MPI_COMM_WORLD, ios)
     if(ios.ne.0)  write(stdout,*) 'problem in mpi_allreduce of gap_old '
     
     gap_new=cmplx_0

     do k=1,nk_int
        if(k_on_Fsurface(k)) then
           do i=1,num_wann
              if (wann_on_Fsurf(i,k)) then
                 do iom=1,nmatsu
                    gap_new(i,iom,k)=scratchgap(i,iom,k)
                 enddo
              endif
           enddo
        endif
     enddo


     
     time_me_loop(2)=time_me_loop(2)+io_time()-time_me_loop(1)
     
     
     !
     !  Z_old(:,:,nq_int) is actually smaller than z_new(:,:,nk_int)
     !  gap_old(:,:,nq_int) is actually smaller than gap_new(:,:,nk_int)
     !  I have to redistribute them over the different processors
 !

     scratchgap=cmplx_0
     scratchZ=cmplx_0

     do j=1,nproc
        if(j.eq.pe_id) then
           do i=1,num_wann
              do iom=1,nmatsu
                 do iqph=1,nq_int
                    kpq_int=imap_par_q(iqph)
                    scratchgap(i,iom,iqph)=gap_new(i,iom,kpq_int)
                    scratchZ(i,iom,iqph)=Z_new(i,iom,kpq_int)
                 enddo
              enddo
           enddo
        endif
     enddo

     !
     ! Finally updating the gap
     !

     call calculate_error_migdal(rerror, imerror, k_on_Fsurface, num_wann, wann_on_Fsurf, &
	nmatsu, om_matsu, scratchgap, scratchZ, gap_old, z_old, stdout)
     
     call calculate_average_gap_symmetric(num_wann, nmatsu, nk_int, xk_int, nk_tot_gen, z_new, gap_new, om_matsu, &
     k_on_Fsurface, wann_on_Fsurf, bands, efermi_calc, sigma_me, dosef, average_gap)


  

     if(iter.eq.1) then
        write(stdout,*) 
        write(stdout,*) 'Iter,Re[Delta],Im[Delta],Re[phi],Im[phi],Re[Z],Im[Z],ErrRe[phi],ErrIm[phi]'
        write(stdout,*) '---------------------------------------------------------------------------'
     endif

     write(stdout,'(1i8,8F12.8)') iter, (real(average_gap(1,j),dp),aimag(average_gap(1,j)),j=1,3), &
           rerror, imerror

     if(mod(iter,niter_dump_me_self).eq.0) then

        if(pe_id.eq.1) then
           ime_unit_partial=io_file_unit()
           call define_band_string(iter,stringiter,lstr_iter)
           open(unit=ime_unit_partial,file=trim(adjustl(prefix))//'_ME.iter_'//trim(adjustl(stringiter)),&
                status='unknown',form='formatted') 

        else
           ime_unit_partial=stdout
!           open(unit=ime_unit_partial,file='/dev/null', status='unknown',form='formatted') 
        endif
        
        
        call dump_selfE_symmetric(nmatsu, nk_int, nq_int, nk_tot_gen, num_wann, k_on_Fsurface,&
             theta, mustar, efermi_calc, bands, wann_on_Fsurf, om_matsu, &
             z_new, gap_new, gap_threshold_eV, ime_unit_partial)           
        

        if(pe_id.eq.1) close(ime_unit_partial)

     endif

     !
     ! This has to be changed as now gap_new is larger
     !

     do i=1,num_wann
        do iom=1,nmatsu
           do iqph=1,nq_int
              gap_old(i,iom,iqph)=(1.d0-alpha_mix_me)*gap_old(i,iom,iqph)+alpha_mix_me*scratchgap(i,iom,iqph)
              Z_old(i,iom,iqph)=(1.d0-alpha_mix_me)*Z_old(i,iom,iqph)+alpha_mix_me*scratchZ(i,iom,iqph)
           enddo
        enddo
     enddo
     
     iter=iter+1

     rewind(ig_unit_pe)
     read(ig_unit_pe) nproc_, nk_int_, sigma_me_, ME_Fermi_thickness_

  enddo loop_scf


  close(ig_unit_pe)

  if(iter.lt.nitermax) then
     write(stdout,*) '---------------- CONVERGED --------------------'
  elseif(iter.ge.nitermax) then
     write(stdout,*) '       No convergence has been achieved        '
     write(stdout,*) '      stopping after nitermax iterations       '
     write(stdout,*)
  endif

    

  scratchgap=cmplx_0
  scratchZ=cmplx_0
  
  call mpi_allgatherv(z_old, size(z_old),   MPI_DOUBLE_COMPLEX,  scratchZ, irecvbuf, idispls, MPI_DOUBLE_COMPLEX, &
       MPI_COMM_WORLD, ios)
  if(ios.ne.0)  write(stdout,*) 'problem in mpi_allgather of z_old '
  call mpi_allgatherv(gap_old, size(gap_old),   MPI_DOUBLE_COMPLEX,  scratchgap, irecvbuf, idispls, MPI_DOUBLE_COMPLEX, &
       MPI_COMM_WORLD, ios)
  if(ios.ne.0)  write(stdout,*) 'problem in mpi_allgather of gap_old '

    
  gap_new=scratchgap
  Z_new=scratchZ

  
  !
  !  Write output
  !

  if(pe_id.eq.1) then
     ime_unit=io_file_unit()
    
     open(unit=ime_unit,file=trim(adjustl(prefix))//'_ME.d',&
          status='unknown',form='formatted') 

     ime_av_unit=io_file_unit()
     open(unit=ime_av_unit,file=trim(adjustl(prefix))//'_ME_avgap_FS.d',&
          status='unknown',form='formatted') 
  else
     ime_unit=stdout
     ime_av_unit=stdout
  endif

  call dump_selfE_symmetric(nmatsu, nk_int, nq_int, nk_tot_gen, num_wann, k_on_Fsurface,&
       theta, mustar, efermi_calc, bands, wann_on_Fsurf, om_matsu, &
       z_new, gap_new, gap_threshold_eV, ime_unit)           


  call calculate_average_gap_symmetric(num_wann, nmatsu, nk_int, xk_int, nk_tot_gen, z_new, gap_new, om_matsu, &
       k_on_Fsurface, wann_on_Fsurf, bands, efermi_calc, sigma_me, dosef, average_gap)



  write(ime_av_unit,*) '# pn, Re[Delta], Im[Delta], Re[phi], Im[phi], Re[Z], Im[Z], Err Re[phi] , Err Im[phi]'
  do iom=1,nmatsu
     write(ime_av_unit,'(7F22.16)') om_matsu(iom),  &
          (real(average_gap(iom,j),dp),aimag(average_gap(iom,j)),j=1,3)
  enddo
  write(ime_av_unit,*) 

  
  time_all(2)=io_time()-time_all(1)

  if(pe_id.eq.1) close(ime_av_unit)
  if(pe_id.eq.1) close(ime_unit)

  if(.not.Fourier_interp_dyn)  close(idynunit)


  if(fast_fourier) deallocate(g_int_k, g_op_r_)

  deallocate(idispls)
  deallocate(irecvbuf)
  deallocate(imap_wann_i)
  deallocate(imap_wann_j)
  deallocate(weight)
  deallocate(average_gap)
  deallocate(scratchZ)
  deallocate(scratchgap)
  deallocate(om_matsu)
  deallocate(propagator)
  deallocate(propagator_minus)
  deallocate(wann_on_Fsurf)
  deallocate(g2)

  deallocate(kernel, kernel_sc, kernel_minus)
  deallocate(sqrt_factor)
  deallocate(z_old,z_new, z_new_scra, z_old_scra)
  deallocate(gap_old,gap_new, gap_new_scra, gap_old_scra)
  deallocate(g_mu)
  deallocate(g_mu_red)

  deallocate(kpq_on_Fsurface)
  deallocate(k_on_Fsurface)

  deallocate(eig_int, eig_int_q)
  deallocate(zz_interp)
  if(.not.Fourier_interp_dyn.and..not.read_modes) deallocate(dyn_interp)

end subroutine migdal_eliashberg_symmetric

subroutine init_gap_step_k_symmetric(Gap_init,nmatsu,num_wann, nk,nq, zold, phiold, om_matsu, &
     dosef, wann_on_Fsurf,  kpq_on_Fsurface)
  use w90_constants, only : dp, pi, cmplx_0, cmplx_1
  use parallel_var , only : pe_id
  implicit none
  integer :: num_wann, nmatsu, nk, nq, num_kpq_on_Fsurface
  logical :: wann_on_Fsurf(num_wann, nk), kpq_on_Fsurface(nq)
  real(kind=dp) :: gap_init, dosef
  real(kind=dp) :: om_matsu(nmatsu)
  complex(kind=dp) :: zold(num_wann,nmatsu,nq)
  complex(kind=dp) :: phiold(num_wann,nmatsu,nq)
  ! internal
  integer :: iom, jom, ik, iqph, i, iqph_index

  phiold=cmplx_0

  do iqph=1,nq 
     iqph_index = (pe_id-1)*nq+iqph
     if(kpq_on_Fsurface(iqph)) then
        do i=1, num_wann
           if(wann_on_Fsurf(i,iqph_index)) then
              do iom=1,nmatsu
                 phiold(i,iom,iqph)=Gap_init*cmplx_1*dosef
              enddo
           endif
        enddo
     endif
  enddo

end subroutine init_gap_step_k_symmetric


subroutine reshuffle_Z_and_gap_symmetric(num_wann, nmatsu, num_wann_red, imap_wann, &
                   z_scra, gap_scra, z, gap)
  use w90_constants, only : dp, cmplx_0
  implicit none
  integer :: num_wann, nmatsu, num_wann_red
  integer :: imap_wann(num_wann)
  complex(kind=dp) :: z_scra(num_wann, nmatsu)
  complex(kind=dp) :: gap_scra(num_wann, nmatsu)
  complex(kind=dp) :: z(num_wann, nmatsu)
  complex(kind=dp) :: gap(num_wann, nmatsu)
!
  integer :: i

  z_scra=cmplx_0
  gap_scra=cmplx_0
  do i=1, num_wann_red
     z_scra(i,:)=z(imap_wann(i),:)
     gap_scra(i,:)=gap(imap_wann(i),:)
  enddo


  return
end subroutine reshuffle_Z_and_gap_symmetric


subroutine read_z_and_gap_from_file(nmatsu, nk_int, nq_int, num_wann, num_k_on_Fsurface, k_on_Fsurface,&
     num_kpq_on_Fsurface, theta, mustar, efermi_calc, bands, wann_on_Fsurf, om_matsu, z, gap, &
        ime_start_unit, stdout) 
   use w90_constants, only : dp
   use kq_points, only : xk_int
   use io_var, only : io_file_unit
   use migdal, only : selfE_start_file
   use parallel_var, only : nproc
   implicit none
   integer :: nmatsu, nk_int, num_wann, num_k_on_Fsurface, num_kpq_on_Fsurface, nq_int, stdout
   logical :: k_on_Fsurface(nk_int), wann_on_Fsurf(num_wann,nk_int)
   real(kind=dp) :: theta, mustar, efermi_calc
   real(kind=dp) :: om_matsu(nmatsu)
   real(kind=dp) :: bands(num_wann,nk_int)
   complex(kind=dp) :: z(num_wann,nmatsu,nk_int)    !check dimensions everywhere ans split over pe.
   complex(kind=dp) :: gap(num_wann,nmatsu,nk_int)
   !internal
   logical         :: lonFS
   logical, allocatable :: lwann(:)
   integer         :: ime_start_unit, info, nmatsu_, idummy
   integer         :: num_wann_, nk_int_, nq_int_, num_k_on_Fsurface_, num_kpq_on_Fsurface_
   real(kind=dp)   :: rdummy,  theta_, mustar_, efermi_calc_, p_n, zz, ggap
   real(kind=dp)   :: xk_(3)
   character(len=100) :: k_string
   !loops
   integer :: k,j,i, iom


   allocate(lwann(num_wann))

   ime_start_unit=io_file_unit()
    

   open(unit=ime_start_unit,file=selfE_start_file,&
          status='unknown',form='formatted') 
   rewind(ime_start_unit)

   read(ime_start_unit,*) k_string(1:33), num_wann_

   if(num_wann_.ne.num_wann) then
      write(stdout,*) 'num_wann from input = ', num_wann_
      write(stdout,*) 'INCONSISTENT !'
      call mpi_finalize(info)
      stop
   endif

   read(ime_start_unit,*)

   read(ime_start_unit,*) nk_int_, nq_int_

   if(nk_int_.ne.nk_int) then
         write(stdout,*) 'nk_int from input = ', nk_int
         write(stdout,*) 'INCONSISTENT !'
         call mpi_finalize(info)
         stop
   endif

   read(ime_start_unit,*)

   read(ime_start_unit,*) nmatsu_, theta_, mustar_, efermi_calc_

   if(nmatsu.lt.nmatsu_) then
      do k=1,nk_int
         read(ime_start_unit,*) (xk_(j),j=1,3),lonFS
         if(dabs(xk_(1)-xk_int(1,k)).gt.1.d-6.or.&
              dabs(xk_(2)-xk_int(2,k)).gt.1.d-6.or.&
              dabs(xk_(3)-xk_int(3,k)).gt.1.d-6) then
            write(stdout,*) 'Inconsistent k-points'
            call mpi_finalize(info)
            stop
         endif
         read(ime_start_unit,*) (lwann(i), i=1, num_wann)
         do i=1, num_wann
            read(ime_start_unit,*) idummy, rdummy
            do iom=1, nmatsu
               read(ime_start_unit,*) p_n, zz, ggap
               z(i,iom,k)=zz*om_matsu(iom)
               gap(i,iom,k)=ggap
            enddo
            do iom=nmatsu+1, nmatsu_
               Read(ime_start_unit,*) p_n, zz, ggap
            enddo
         enddo
      enddo
   else
      do k=1,nk_int
         read(ime_start_unit,*) (xk_(j),j=1,3),lonFS
         if(dabs(xk_(1)-xk_int(1,k)).gt.1.d-6.or.&
              dabs(xk_(2)-xk_int(2,k)).gt.1.d-6.or.&
              dabs(xk_(3)-xk_int(3,k)).gt.1.d-6) then
            write(stdout,*) 'Inconsistent k-points'
            call mpi_finalize(info)
            stop
         endif
         read(ime_start_unit,*) (lwann(i), i=1, num_wann)
         do i=1, num_wann
            read(ime_start_unit,*) idummy, rdummy
            do iom=1, nmatsu
               read(ime_start_unit,*) p_n, zz, ggap
               z(i,iom,k)=zz*om_matsu(iom)
               gap(i,iom,k)=ggap
            enddo
         enddo
      enddo
   end if
   
   close(ime_start_unit)
   deallocate(lwann)
   return
end subroutine read_z_and_gap_from_file

subroutine dump_selfE_symmetric(nmatsu, nk_int, nq_int, nk_tot_gen, num_wann, k_on_Fsurface,&
     theta, mustar, efermi_calc, bands, wann_on_Fsurf, om_matsu, z, gap, gap_threshold_eV, iunit)
 use w90_constants, only : dp
 use kq_points, only : xk_int
 use parallel_var, only : nproc
 implicit none
 integer :: nmatsu, nk_int, num_wann, iunit, num_k_on_Fsurface, num_kpq_on_Fsurface, nq_int
 integer :: nk_tot_gen
 logical :: k_on_Fsurface(nk_int), wann_on_Fsurf(num_wann,nk_int)
 real(kind=dp) :: theta, mustar, efermi_calc, gap_threshold_eV
 real(kind=dp) :: om_matsu(nmatsu)
 real(kind=dp) :: bands(num_wann,nk_int)
 complex(kind=dp) :: z(num_wann,nmatsu,nk_int)
 complex(kind=dp) :: gap(num_wann,nmatsu,nk_int)
 
! internal
 integer :: i,iom,k,j

 write(iunit,'("  #   Number of Wannier functions ",1i4)') num_wann
 write(iunit,'("  #   nk, nktot_gen")')
 write(iunit,'("     ",3i8)') nk_int, nk_tot_gen
 write(iunit,'("  #   n matsubara,   theta,   mustar,  efermi, gap_threshold(eV)")')
 write(iunit,'("      ",1i8, 4f16.8)') nmatsu, theta*11605.0, mustar, efermi_calc, &
    gap_threshold_eV
 write(iunit,'("  # iom, Zn, phi_n, gap_n=phi_n/Z_n")')
 

 do k=1, nk_int
    write(iunit,'(3f16.8, 1L8)')  (xk_int(j,k), j=1,3), k_on_Fsurface(k)
    if(k_on_Fsurface(k)) then
      write(iunit,'(30L8)') (wann_on_Fsurf(i,k), i=1,num_wann)
      do i=1, num_wann
         write(iunit,'(1i8, 1f16.8)') i , bands(i,k)
         do iom=1, nmatsu
            write(iunit,'(7f22.12)')  om_matsu(iom), z(i,iom,k)/om_matsu(iom), &
                 gap(i,iom,k),om_matsu(iom)*gap(i,iom,k)/z(i,iom,k)
         enddo
      enddo
    endif
 enddo
 
 
end subroutine dump_selfE_symmetric

 
subroutine calculate_average_gap_symmetric(num_wann, nmatsu, nk_int, xk_int, nk_tot_gen, z, gap, om_matsu, &
     k_on_Fsurface, wann_on_Fsurf, bands, efermi_calc, sigma, dosef, average_gap)
 use w90_constants, only : dp, cmplx_0
 implicit none
 integer :: nmatsu, nk_int, num_wann, nk_tot_gen
 logical :: k_on_Fsurface(nk_int), wann_on_Fsurf(num_wann, nk_int)
 real(kind=dp) :: efermi_calc, sigma, dosef
 real(kind=dp) :: xk_int(3,nk_int), om_matsu(nmatsu)
 real(kind=dp) :: bands(num_wann, nk_int)
 complex(kind=dp) :: z(num_wann, nmatsu, nk_int)
 complex(kind=dp) :: gap(num_wann, nmatsu, nk_int)
 complex(kind=dp) :: average_gap(nmatsu,3)
! iternal
 integer :: k, i, iom
 real(kind=dp) :: weight
 real(kind=dp) :: w0gauss

 average_gap=cmplx_0

 do k=1, nk_int
!   if(k_on_Fsurface(k)) then
       do i=1,num_wann
!         if(wann_on_Fsurf(i,k)) then
             weight=w0gauss( (bands(i, k) - efermi_calc  ) / sigma , 0) &
                   / sigma / real(nk_tot_gen,dp)
             do iom=1,nmatsu
                average_gap(iom,1)=average_gap(iom,1)+  &
                  om_matsu(iom)*gap(i,iom,k)/z(i,iom,k)*weight
                average_gap(iom,2)=average_gap(iom,2)+  &
                  gap(i,iom,k)*weight
                average_gap(iom,3)=average_gap(iom,3)+  &
                  z(i,iom,k)*weight
             enddo
!         ENDIF
       enddo
!   endif
 enddo

 average_gap=average_gap/dosef
 
end subroutine calculate_average_gap_symmetric


subroutine calculate_error_migdal(rerror, imerror, k_on_Fsurface, num_wann, wann_on_Fsurf, &
	nmatsu, om_matsu, gap_new, z_new, gap_old, z_old, stdout)
  use w90_constants, only : dp
  use kq_points, only : nk_int, nq_int, imap_par_q
  use parallel_var, only : pe_id, nproc
  implicit none
  include 'mpif.h'  
  integer :: num_wann, stdout, nmatsu
  logical :: k_on_Fsurface(nk_int), wann_on_Fsurf(num_wann, nk_int)
  real(kind=dp) :: rerror, imerror
  real(kind=dp) :: om_matsu(nmatsu)
  complex(kind=dp) :: gap_old(num_wann, nmatsu, nq_int)
  complex(kind=dp) :: z_old(num_wann, nmatsu, nq_int)
!
! Warning, Z_new has to be overdimensioned to nk_int although only the first
! nq_int elements are non-zero
!
  complex(kind=dp) :: gap_new(num_wann, nmatsu, nk_int)   
  complex(kind=dp) :: z_new(num_wann, nmatsu, nk_int)
  ! internal
  integer :: i,iom, ios, kpq_int,  iqph
  real(kind=dp) :: rerror_, imerror_
  real(kind=dp), allocatable :: total_rerror(:),total_ierror(:)

  
  allocate(total_rerror(nproc))
  allocate(total_ierror(nproc))
  
  
  rerror=0.d0
  imerror=0.d0
  
  !
  ! I calculate the largest error per processor
  !
  do iqph=1,nq_int
     kpq_int=imap_par_q(iqph)
     if(k_on_Fsurface(iqph)) then
        do i=1,num_wann
           if(wann_on_Fsurf(i,kpq_int)) then
              do iom=1,nmatsu               
                 rerror_=om_matsu(iom)*dabs(real(gap_new(i,iom,iqph)/z_new(i,iom,iqph)-gap_old(i,iom,iqph)/z_old(i,iom,iqph)))
!                imerror_=dabs(aimag(gap_new(i,iom,iqph)-gap_old(i,iom,iqph)))
                 if(rerror_.gt.rerror) rerror=rerror_
!                if(imerror_.gt.imerror) imerror=imerror_
              enddo
           endif
        enddo
     endif
  enddo

  call MPI_ALLGATHER(rerror,1,MPI_DOUBLE_PRECISION,total_rerror,1,MPI_DOUBLE_PRECISION,MPI_COMM_WORLD,ios)
  if(ios.ne.0) write(stdout,*) '   problem in mpi_allgather of rerror '
! call MPI_ALLGATHER(imerror,1,MPI_DOUBLE_PRECISION,total_ierror,1,MPI_DOUBLE_PRECISION,MPI_COMM_WORLD,ios)
! if(ios.ne.0) write(stdout,*) '   problem in mpi_allgather of imerror '

  rerror=maxval(total_rerror)
! imerror=maxval(total_ierror)
  
  imerror=0.d0

  deallocate(total_rerror)
  deallocate(total_ierror)

  return
end subroutine calculate_error_migdal


subroutine reshuffle_g(num_wann, num_wann_redi, num_wann_redj, imap_wann_i, imap_wann_j,nmodes, g_mu, g_mu_red)
  use w90_constants, only : dp, cmplx_0
  implicit none
  integer :: num_wann,num_wann_redi, num_wann_redj, nmodes
  integer :: imap_wann_i(num_wann), imap_wann_j(num_wann)
  complex(kind=dp) :: g_mu(num_wann, num_wann, nmodes)
  complex(kind=dp) :: g_mu_red(num_wann, num_wann, nmodes)
  ! internal
  integer :: i, j, icnt,jcnt
  
  g_mu_red=cmplx_0

  do i=1, num_wann_redi
     do j=1,num_wann_redj
        g_mu_red(i,j,:)=g_mu(imap_wann_i(i),imap_wann_j(j),:)
     enddo
  enddo


  return
end subroutine reshuffle_g
