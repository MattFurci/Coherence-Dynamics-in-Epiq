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
!  In this routine the symmetry omega_n ---> -omega_n is not exploited
!
! The grid of points q should be included in the k-points grid
! To do, thenumber of q-points must be contained in the k-point grid
!
!  Important! units:
!                      g_mu_red   =eV^2/bohr
!                      beta       =1/eV
!                      pn         = eV
!                      w_interp   = eV    
!                      theta      = eV
!                      gap        = eV  is actually phi_n
!                      Z          = adimensional = pn*Z_n
!                      mu*        = adimensional
!                      kernel     = adimensional
!                      gap_init   = entered in meV, converted in eV (gap_init_eV)
!                      
!      Remember QE eigenvectors for g transformation are in rydberg !!!
!              Additional Ryd2eV prefactor
!
!   Note: gap_old and gap_new in this routine are actually phi_old, phi_new,
!         namely the anomalous parts of the self-energy
!-------------------------------------------------------------------------------
subroutine migdal_eliashberg (nrpts, nrpts_q, irvec, irvec_q, ndegen, ndegen_q, &
     g_int, real_lattice, recip_lattice, nel, nel_r, stdout)
  use w90_constants, only : pi,twopi, cmplx_0, cmplx_i, cmplx_1, bohr, ryd2eV, dp
  use migdal
  use parallel_var, only : pe_id, nproc
  use kq_points, only : nk_int, nq_int, xq_int, xk_int, nq
  use io_var, only : io_file_unit, io_time
  use cpu_timing, only : time_all, time_read_dynmat, time_interpolate, time_transf_g, time_me_loop, time_efermi
  use input_param, only : read_modes, interp_mode_file, interp_dyn_file, prefix, ef_from_input, theta, efermi, &
       Fourier_interp_dyn
  use wannier_window, only : num_wann, gw_R, num_kpts, ham_r, num_kpts
  use espresso_dynamical_matrix, only : nat,amass,celldm,ntyp,ityp, nmodes
  use utility, only : utility_frac_to_cart, define_band_string
  !
  implicit none
  include 'mpif.h'
  INTEGER, PARAMETER :: memory_dyn=7392000 ! nmodes*(nmodes+1)*1000*16 slightly more than 7 Mega for nmodes=21
  integer :: nrpts, nrpts_q, stdout, isizevec
  integer :: irvec(3,3*num_kpts),irvec_q(3,3*nq)
  integer :: ndegen(3*num_kpts),ndegen_q(3*nq)
  real(kind=dp) :: nel, nel_r
  real(kind=dp) :: real_lattice(3,3), recip_lattice(3,3)
  complex(kind=dp) :: g_int(num_wann, num_wann, nmodes)
  !
  logical, allocatable :: kpq_on_Fsurface(:,:),k_on_Fsurface(:), wann_on_Fsurf(:,:)
  integer :: iqph, i, j, k , nu, mu, iom, jom, iqs, kpq_int, info, iqph_start_buf, iter
  integer :: num_k_on_Fsurface, num_kpq_on_Fsurface, ios, ikpq_on_Fsurf
  integer :: idynunit, nq_buffer, dyn_buffer_size, ime_unit, ime_av_unit, icnt
  integer :: num_kpq_onFS_all
  integer :: num_wann_redi, num_wann_redj
  integer, allocatable :: num_FS(:), imap_wann_i(:), imap_wann_j(:)
  real(kind=dp) :: pn_minus_pnp2, efermi_calc, dosef, gap_threashold_eV, dosweight
  real(kind=dp) :: pioverbeta, beta, pn, pnp, pnp2, pioverbetapn, dosweightall,threesigma
  real(kind=dp) :: rerror, imerror,  gap_init_eV, mustar_cut_eV, sqrtryd2eV
  real(kind=dp) :: xkq_(3), xq_s(3), k_int(3)
  real(kind=dp), allocatable :: weight(:,:),w2(:),twow(:)
  real(kind=dp),allocatable :: eig_int(:), eig_int_q(:), bands(:,:)
  REAL(kind=dp), ALLOCATABLE    :: w_interp(:,:), g2(:,:,:)
  real(kind=dp), allocatable :: propagator(:)
  real(kind=dp), allocatable :: kernel(:,:), kernel_sc(:)
  complex(kind=dp), allocatable :: zz_interp(:,:,:), dyn_interp(:,:,:)
  COMPLEX(kind=dp), ALLOCATABLE :: g_mu(:,:,:) , average_gap(:)
  complex(kind=dp), allocatable :: sqrt_factor(:)
  complex(kind=dp), allocatable :: g_mu_red(:,:,:)
  complex(kind=dp), allocatable :: scratchbuf(:,:,:)
  complex(kind=dp), allocatable :: gap_old_scra(:,:), z_old_scra(:,:)
  complex(kind=dp), allocatable :: gap_new_scra(:,:), z_new_scra(:,:)

  integer :: iscratchunit
! functions
  real(kind=dp) :: dos_ef, w0gauss

  beta=1.d0/theta
  pioverbeta=pi/beta
  gap_init_eV=gap_init/1000.0
  gap_threashold_eV=gap_threashold/1000.0
  threesigma=3*sigma_me
  mustar_cut_eV=mustar_cut/1000.d0
  sqrtryd2eV=sqrt(ryd2eV)

  allocate(imap_wann_i(num_wann))
  allocate(imap_wann_j(num_wann))
  allocate(wann_on_Fsurf(num_wann,nk_int))
  allocate(eig_int(num_wann), eig_int_q(num_wann))
  allocate(g_mu(num_wann,num_wann,nmodes))
  allocate(g_mu_red(num_wann,num_wann,nmodes))
  allocate(g2(num_wann,num_wann,nmodes))
  allocate(propagator(nmodes))
  allocate(gap_old_scra(num_wann,-nmatsu+1:nmatsu))
  allocate(z_old_scra(num_wann,-nmatsu+1:nmatsu))
  allocate(gap_new_scra(num_wann,-nmatsu+1:nmatsu))
  allocate(z_new_scra(num_wann,-nmatsu+1:nmatsu))
  allocate(w2(nmodes))
  allocate(twow(nmodes))

  allocate(bands(num_wann,nk_int))
  allocate(k_on_Fsurface(nk_int))
  allocate(kpq_on_Fsurface(nk_int,nq_int))
  allocate(om_matsu(-nmatsu+1:nmatsu))

  time_all(1)=io_time()
  
  write(stdout,*) '----------------------------------------------------------------'
  write(stdout,*) '          Migdal Eliashberg anisotropic calculation        '
  write(stdout,*) '                  Linearized Equations                     ' 
  write(stdout,*)
  write(stdout,'( "   number of k-points     =",1i12 )') nk_int
  write(stdout,'( "   number of q-points/pe  =",1i12)') nq_int
  write(stdout,'( "   Temperature         =",1f12.6)') theta*11605.0
  write(stdout,'( "   mustar=",1f16.8)') mustar
  write(stdout,'( "   cutoff for mustar (meV)=",1f16.8)') mustar_cut
  write(stdout,'( "   number of matsubara frequencies    =",1i8)') nmatsu
  write(stdout,'( "   smallest matsubara frequency    =",1f12.6," (meV)")') pioverbeta*1000.d0
  write(stdout,'( "   largest matsubara frequency    =",1f12.6," (meV)")') &
       pioverbeta*(2*nmatsu-1.d0)*1000.d0
  write(stdout,'( "   Initial gap kind= ",1a20)') initialize
  write(stdout,'( "   Initial gap size =",1f16.8," (meV)")') gap_init
  write(stdout,'( "   Threashold for gap convergence (meV) =",1f16.8)') gap_threashold
  write(stdout,'( "   Smearing for dos (eV)                =",1f16.8)') sigma_me
  write(stdout,*)

  if(Fourier_interp_dyn) then
     write(stdout,*) 'Fourier interpolation of dynamical matrices'
  elseif(.not.Fourier_interp_dyn.and.read_modes) then
     write(stdout,*) '  reading phonon modes from file' &
          ,trim(adjustl(interp_mode_file))
  elseif(.not.Fourier_interp_dyn.and..not.read_modes) then
     write(stdout,*) '  reading dynamical matrices from file',&
          trim(adjustl(interp_dyn_file))
  endif

  
  !
  ! Open files for writing
  !  (warning, here only one processor should open the file)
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

  !
  !  First I need to calculate the Fermi level on the interpolated mesh
  !        (interpolate_bands is identical to get_U_int except that it
  !           does not calculate eigenvectors)
  !  This is needed to establish which are the pointslying on FS.
  !

  time_efermi(1)=io_time()

  do k=1,nk_int
     call interpolate_bands(nrpts,ndegen,num_wann,xk_int(1,k),irvec,bands(1,k),ham_r)
  enddo
     

  if(ef_from_input) then
     efermi_calc=efermi
     write(stdout,*) '   The Fermi level (eV) is set from input to ',efermi_calc
  else
     call look_for_Fermi_level(nel,nel_r,num_wann,nk_int,wk,bands,efermi,efermi_calc,sigma_me,0)
     write(stdout,*) '  Number of electrons should be ',nel, '( Always check ! ) '
     write(stdout,'( "   Fermi level     =",1f16.8," (eV)")') efermi_calc
  endif

  dosef=dos_ef(0, sigma_me, efermi_calc, bands, nk_int, num_wann)/2.0 !per spin

  write(stdout,*) '  The DOS per spin at e_f (eV) is  ', dosef

  !
  ! determine which are the points k at e_f
  !  (only if the gap at e_f is needed)
  !

  allocate(num_FS(nproc))
  num_FS=0
  wann_on_Fsurf=.false.


  k_on_Fsurface  = .false.
  do k=1,nk_int
     do i=1,num_wann
        if(dabs(bands(i,k)-efermi_calc).lt.threesigma) then
           k_on_Fsurface(k)=.true.
           wann_on_Fsurf(i,k)=.true.
        endif
     enddo
  enddo

  num_k_on_Fsurface=0
  do k=1,nk_int
     if(k_on_Fsurface(k)) num_k_on_Fsurface=num_k_on_Fsurface+1
  enddo

  write(stdout,*) '  Number of k-points on the Fermi surface is',num_k_on_Fsurface
   
   
  !
  ! determine which are the points k+q at e_f
  !  (in any case, even if we don't want the gap at e_f)
  !


  kpq_on_Fsurface=.false.
  do iqph=1,nq_int
     do k=1,nk_int
        kpq_int=indexkpq_migdal(k,iqph)
        do i=1,num_wann
           if(dabs(bands(i,kpq_int)-efermi_calc).lt.threesigma) then
              kpq_on_Fsurface(k,iqph)=.true.
           endif
        enddo
     enddo
  enddo

  num_kpq_on_Fsurface=0
  do iqph=1,nq_int
     do k=1,nk_int
        if(kpq_on_Fsurface(k,iqph)) num_kpq_on_Fsurface=num_kpq_on_Fsurface+1       
     enddo
  enddo

  if(nproc.eq.1) then
     write(stdout,*) '  Number of k+q -points on the Fermi surface is',&
             real(num_kpq_on_Fsurface/nk_int,dp)
  endif

  if(nproc.gt.1) then
     ios=0
     call MPI_allreduce( num_kpq_on_Fsurface, num_kpq_onFS_all,  1, &
           MPI_INTEGER, MPI_SUM,  MPI_COMM_WORLD, ios)
     if(ios.ne.0)  write(stdout,*) '   problem in mpi_reduce of num_kpq_on_Fsurface '

     ios=0
     call MPI_GATHER(num_kpq_on_Fsurface,1,MPI_INTEGER,num_FS,1,MPI_INTEGER,0,MPI_COMM_WORLD,ios)
     if(ios.ne.0)  write(stdout,*) '   problem in mpi_gather of num_kpq_on_Fsurface '

     write(stdout,*) '  Number of k+q -points on the Fermi surface is',&
          num_kpq_on_Fsurface/nk_int
     write(stdout,*) '    Breakdown over processors (shold be uniform)'  
     write(stdout,*) '    pe,  num_kpq_on_Fsurface'
     write(stdout,*) '   --------------------------'
     do i=1,nproc
        write(stdout,*)'   ',  i, real(num_FS(i)/nk_int,dp)
     enddo
  endif

  deallocate(num_FS)


  !
  !  calculate weights
  !


  allocate(weight(num_wann,num_kpq_on_Fsurface))

  weight=0.d0

  ikpq_on_Fsurf=0
  do iqph=1,nq_int
     do k=1,nk_int
        if( kpq_on_Fsurface(k,iqph) ) then
           ikpq_on_Fsurf=ikpq_on_Fsurf+1
           kpq_int=indexkpq_migdal(k,iqph)
           icnt=0
           do i=1,num_wann
              if(dabs(bands(i, kpq_int)-efermi_calc).lt.threesigma) then
                 icnt=icnt+1
                 weight(icnt,ikpq_on_Fsurf)=w0gauss( (bands(i, kpq_int) - efermi_calc  ) / sigma_me , 0) &
                      / sigma_me 
              endif
           enddo
        endif
     enddo
  enddo

  weight=weight/dosef

  time_efermi(2)=io_time()-time_efermi(1)

  write(stdout,*) '  Elapsed time in calculating Fermi Energy and weights ', &
       time_efermi(2)-time_efermi(1),' seconds'

  allocate(kernel(num_wann,num_wann))
  allocate(kernel_sc(num_wann))
  allocate(sqrt_factor(num_wann))
  allocate(z_old(num_wann,-nmatsu+1:nmatsu,nk_int))
  allocate(z_new(num_wann,-nmatsu+1:nmatsu,nk_int))
  allocate(scratchbuf(num_wann,-nmatsu+1:nmatsu, nk_int))
  allocate(gap_old(num_wann,-nmatsu+1:nmatsu,nk_int))
  allocate(gap_new(num_wann,-nmatsu+1:nmatsu,nk_int))
  allocate(average_gap(-nmatsu+1:nmatsu))

  !     here inizialize and z0 with their bare result:

  do iom=-nmatsu+1,nmatsu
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
     write(stdout,*) '  Initizalizing gap with step function =', Gap_init_eV
     call init_gap_step_k(Gap_init_ev,nmatsu,num_wann, nk_int,nq_int, gap_old, &
          wann_on_Fsurf, indexkpq_migdal, kpq_on_Fsurface)

     call calculate_average_gap(num_wann, nmatsu, nk_int, xk_int, z_old, gap_old, om_matsu, &
          k_on_Fsurface, num_k_on_Fsurface, wann_on_Fsurf, average_gap)
     write(stdout,*) '  Average Gap at iom=0 :', real(average_gap(0)), aimag(average_gap(0))
  elseif(trim(adjustl(initialize)).eq.'random') then
     write(stdout,*) 'gap random must be done'
     return
!     call init_gap_random_k(Gap_init_eV,nmatsu,nk_int,num_wann_red,gap_old)
  endif

  !
  ! I determine the buffer size for reading the dynamical matrices.
  !
     
  
  nq_buffer=dyn_buffer_size(nq_int,nmodes,memory_dyn)
  
  write(stdout,*) '   Buffer size for dynamical matrix is nq_buffer=',nq_buffer
  
  allocate(w_interp(nmodes,nq_buffer))
  allocate(zz_interp(nmodes,nmodes,nq_buffer))

  !
  ! open file with interpolated phonon eigenmodes (reading)
  !
  if(.not.Fourier_interp_dyn) then
     if(read_modes) then 
        idynunit=io_file_unit()
        open(unit=idynunit,file=trim(adjustl(interp_mode_file)),&
             status='unknown',form='formatted') 
        rewind(idynunit) 
     else
        allocate(dyn_interp(nmodes,nmodes,nq_buffer))   
        idynunit=io_file_unit()
        open(unit=idynunit,file=trim(adjustl(interp_dyn_file)),&
             status='unknown',form='formatted') 
        rewind(idynunit) 
     endif
  endif
  
  !
  !
  !
  write(stdout,*) '----------------------------------------------------'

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
 
  write(stdout,*) 'Iteration, error Re phi, error Im phi, Re av gap, Im av Gap  '
  write(stdout,*) '-------------------------------------------------------------'
  rerror=1000.0
  imerror=1000.0
  
  iter=1

  do while((rerror.gt.gap_threashold_eV.or.imerror.gt.gap_threashold_eV) &
          .and.iter.le.nitermax)


     ikpq_on_Fsurf=0

     do iom=-nmatsu+1,nmatsu
        z_new(:,iom,:)=cmplx_0
        gap_new(:,iom,:)=cmplx_0
     enddo

     do iqph=1,nq_int
        
        !
        !   Read dynamical matrices for point q
        !

        if(mod(iqph-1,nq_buffer).eq.0) then
           call mpi_barrier(MPI_COMM_WORLD,info)
           time_read_dynmat(1)=io_time()
           iqph_start_buf=iqph-1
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
           time_read_dynmat(2)=time_read_dynmat(2)+io_time()-time_read_dynmat(1)
           

           call mpi_barrier(MPI_COMM_WORLD,info)
           
        endif


        w2(:)=w_interp(:,iqph-iqph_start_buf)*w_interp(:,iqph-iqph_start_buf)
        twow(:)=2.d0*w_interp(:,iqph-iqph_start_buf)
        
        do k=1, nk_int
           if(kpq_on_Fsurface(k,iqph)) ikpq_on_Fsurf=ikpq_on_Fsurf+1
           if(k_on_Fsurface(k).and.kpq_on_Fsurface(k,iqph)) then
              k_int=xk_int(:,k)
              kpq_int=indexkpq_migdal(k,iqph)
              time_interpolate(1)=io_time()
              call interp_on_k_and_q(k_int, irvec, xq_int(1,iqph),irvec_q,ndegen,ndegen_q, &
                   num_wann,nmodes, ham_r ,nrpts,nrpts_q, g_int,gw_R,num_kpts, nq, &
                   eig_int,eig_int_q) 
              
              time_interpolate(2)=time_interpolate(2)+io_time()-time_interpolate(1)
              
              time_transf_g(1)=io_time()
              call transf_gcart_normal_modes_basis(num_wann,nmodes,&
                   zz_interp(1,1,iqph-iqph_start_buf),g_int,g_mu)
              
              time_transf_g(2)=time_transf_g(2)+io_time()-time_transf_g(1)
         

              !
              ! Determine which wf are on the FS
              !

              num_wann_redj=0
              imap_wann_j=0
              do j=1,num_wann
                 if(dabs(bands(j,kpq_int)-efermi_calc).lt.threesigma) then
                    num_wann_redj=num_wann_redj+1
                    imap_wann_j(num_wann_redj)=j
                 endif
              enddo

              num_wann_redi=0
              imap_wann_i=0
              do i=1,num_wann
                 if(dabs(eig_int(i)-efermi_calc).lt.threesigma) then
                    num_wann_redi=num_wann_redi+1
                    imap_wann_i(num_wann_redi)=i
                 endif
              enddo

              if((num_wann_redi.eq.0.or.num_wann_redj.eq.0).and.iter.eq.0) then
                 write(stdout,*) 'Problem in determining wannier at Ef'
                 write(stdout,*) 'Insulator ? Too few k/q points ?'
                 return
              endif

              call reshuffle_g(num_wann, num_wann_redi, num_wann_redj, imap_wann_i, imap_wann_j,nmodes, &
                   g_mu, g_mu_red)
              
              g_mu_red=g_mu_red*sqrtryd2eV 

              do i=1,num_wann_redi
                 do j=1,num_wann_redj
                    do mu=1,nmodes
                       g2(i,j,mu)=real(g_mu_red(i,j,mu)*conjg(g_mu_red(i,j,mu)),dp)
                    enddo
                 enddo
              enddo

              call reshuffle_Z_and_gap(num_wann, nmatsu, num_wann_redj, imap_wann_j, &
                   z_old_scra, gap_old_scra, z_old(:,:,kpq_int), gap_old(:,:,kpq_int))
              

              z_new_scra=cmplx_0
              gap_new_scra=cmplx_0
              
              time_me_loop(1)=io_time()

              do jom=-nmatsu+1,nmatsu
                 pnp=om_matsu(jom)
                 pnp2=pnp*pnp

                 
                 sqrt_factor=cmplx_0
                 do j=1,num_wann_redj
                    sqrt_factor(j)=pioverbeta*weight(j,ikpq_on_Fsurf)/(sqrt(z_old_scra(j,jom)*z_old_scra(j,jom)+ &
                            gap_old_scra(j,jom)*gap_old_scra(j,jom)))
                 enddo
                 

                 !
                 ! Coulomb kernel
                 !
                 
                 if(abs(om_matsu(jom)).lt.mustar_cut_eV) then
                    do j=1,num_wann_redj
                       kernel_sc(j)=-mustar*sqrt_factor(j)*cmplx_1
                    enddo
                 else
                    kernel_sc=cmplx_0
                 endif
                 
                 
                 do iom=-nmatsu+1,nmatsu
                    pn=om_matsu(iom)
                    pn_minus_pnp2=(pn-pnp)*(pn-pnp)
                    
                    
                    !
                    !calculate phonon GF (propagator)
                    ! (here w_interp are in eV )
                    !

                    do mu=1,nmodes
                       propagator(mu)=twow(mu) &
                            /(pn_minus_pnp2+w2(mu))
                    enddo

                    propagator=propagator*dosef


                    !
                    !calculate phonon kernel
                    !

                    kernel=cmplx_0
                    do i=1,num_wann_redi
                       do j=1,num_wann_redj
                          do mu=1,nmodes
                             kernel(i,j)=kernel(i,j) +g2(i,j,mu)*propagator(mu)
                          enddo
                       enddo
                    enddo


                    !
                    ! divide kernel for R square root factor
                    !

                   do i=1,num_wann_redi
                      do j=1,num_wann_redj
                         kernel(i,j)=kernel(i,j)*sqrt_factor(j)
                      enddo
                   enddo

                   !
                   ! update of z_new and gap_new.
                   !  pioverbeta factor and weight are included in sqrt_factor
                   !

                    do i=1,num_wann_redi
                       do j=1,num_wann_redj
                                           
                          z_new_scra(i,iom)=z_new_scra(i,iom)+kernel(i,j)*z_old_scra(j,jom)
                          gap_new_scra(i,iom)=gap_new_scra(i,iom)+(kernel(i,j)+kernel_sc(j))*gap_old_scra(j,jom)

                       enddo
                    enddo

                    
                 enddo
              enddo

              !
              ! reshuffle back the gap
              !

              do i=1, num_wann_redi
                 z_new(imap_wann_i(i),:,k)=z_new(imap_wann_i(i),:,k)+z_new_scra(i,:)
                 gap_new(imap_wann_i(i),:,k)=gap_new(imap_wann_i(i),:,k)+gap_new_scra(i,:)
              enddo
              
           endif

           time_me_loop(2)=time_me_loop(2)+io_time()-time_me_loop(1)
           
        enddo
        
        
        
        
     enddo

        

  !
  ! Here sum results over all processors
  !

     time_me_loop(1)=io_time()

     scratchbuf=cmplx_0
     
     ios=0
     call MPI_allreduce( z_new, scratchbuf,  size(z_new), MPI_DOUBLE_COMPLEX, MPI_SUM,  MPI_COMM_WORLD, ios)
     if(ios.ne.0)  write(stdout,*) 'problem in mpi_allreduce of Z_new '
     ios=0
!     CALL MPI_ALLREDUCE(sum, c, n, MPI_REAL, MPI_SUM, comm, ierr)
!     call MPI_Bcast( scratchbuf, size(scratchbuf), MPI_DOUBLE_COMPLEX, 0,MPI_COMM_WORLD, ios ) 
!     if(ios.ne.0)  write(stdout,*) 'problem in bcast of Z_new'


     do k=1,nk_int
        if(k_on_Fsurface(k)) then
           do i=1,num_wann
              if (wann_on_Fsurf(i,k)) then
                 do iom=-nmatsu+1,nmatsu

                    z_new(i,iom,k)=om_matsu(iom)+scratchbuf(i,iom,k)
                 enddo
              endif
           enddo
        endif
     enddo

     
     
     
     scratchbuf=cmplx_0

     ios=0
     
     call MPI_allReduce( gap_new, scratchbuf,  size(gap_new), MPI_DOUBLE_COMPLEX, MPI_SUM,  MPI_COMM_WORLD, ios)
     if(ios.ne.0)  write(stdout,*) 'problem in mpi_allreduce of gap_old '
     
     gap_new=scratchbuf+trial_gap
  
  
     time_me_loop(2)=time_me_loop(2)+io_time()-time_me_loop(1)

     !
     ! Finally updating the gap
     !
     Call mpi_barrier(MPI_COMM_WORLD,info)

     call calculate_error_migdal(rerror, imerror, k_on_Fsurface, num_wann, wann_on_Fsurf, stdout)

     call calculate_average_gap(num_wann, nmatsu, nk_int, xk_int, z_new, gap_new, om_matsu, k_on_Fsurface, &
          num_k_on_Fsurface, wann_on_Fsurf, average_gap)



     write(stdout,*) iter, rerror, imerror, real(average_gap(0)), aimag(average_gap(0))

     gap_old=(1.d0-alpha_mix_me)*gap_old+alpha_mix_me*gap_new
     Z_old=(1.d0-alpha_mix_me)*Z_old+alpha_mix_me*Z_new


     
     iter=iter+1

  enddo

  if(iter.lt.nitermax) then
     write(stdout,*) '---------------- CONVERGED --------------------'
  elseif(iter.ge.nitermax) then
     write(stdout,*) '       No convergence has been achieved        '
     write(stdout,*) '      stopping after nitermax iterations       '
     write(stdout,*)
  endif

  
  !
  !  Write output
  !


  if(pe_id.eq.1) then
     call dump_selfE(nmatsu, nk_int, nq_int, num_wann, num_k_on_Fsurface, k_on_Fsurface,&
          num_kpq_on_Fsurface, theta, mustar, efermi_calc, wann_on_Fsurf, om_matsu, z_old, gap_old, ime_unit)
  endif

  call calculate_average_gap(num_wann, nmatsu, nk_int, xk_int, z_old, gap_old, om_matsu, k_on_Fsurface, &
       num_k_on_Fsurface, wann_on_Fsurf, average_gap)

  if(pe_id.eq.1) then
     do iom=-nmatsu+1,nmatsu
        write(ime_av_unit,*) om_matsu(iom),  average_gap(iom)
     enddo
     write(ime_av_unit,*) 
  endif


  if(pe_id.eq.1) close(ime_av_unit)
  if(pe_id.eq.1) close(ime_unit)
  close(idynunit)

  deallocate(imap_wann_i)
  deallocate(imap_wann_j)
  deallocate(weight)
  deallocate(average_gap)
  deallocate(scratchbuf)
  deallocate(om_matsu)
  deallocate(propagator)
  deallocate(wann_on_Fsurf)
  deallocate(g2)
  deallocate(w2)
  deallocate(twow)

  deallocate(indexkpq_migdal)
  deallocate(kernel, kernel_sc)
  deallocate(sqrt_factor)
  deallocate(z_old,z_new, z_new_scra, z_old_scra)
  deallocate(gap_old,gap_new, gap_new_scra, gap_old_scra)
  deallocate(g_mu)
  deallocate(g_mu_red)

  deallocate(bands)
  deallocate(kpq_on_Fsurface)
  deallocate(k_on_Fsurface)

  deallocate(eig_int, eig_int_q)
  deallocate(w_interp)
  deallocate(zz_interp)
  if(.not.Fourier_interp_dyn.and..not.read_modes) deallocate(dyn_interp)

end subroutine migdal_eliashberg

subroutine init_gap_step_k(Gap_init,nmatsu,num_wann, nk,nq, phiold, &
     wann_on_Fsurf, indexkpq_migdal, kpq_on_Fsurface)
  use w90_constants, only : dp, pi, cmplx_0, cmplx_1
  implicit none
  integer :: num_wann, nmatsu, nk, nq
  logical :: wann_on_Fsurf(num_wann, nk), kpq_on_Fsurface(nk,nq)
  integer :: indexkpq_migdal(nk,nq)
  real(kind=dp) :: gap_init
  complex(kind=dp) :: phiold(num_wann,-nmatsu+1:nmatsu,nk)
  integer :: iom, jom, ik, iqph, kpq_int,i

  phiold=cmplx_0

  do ik=1,nk
     do iqph=1,nq
        if(kpq_on_Fsurface(ik,iqph)) then
           kpq_int=indexkpq_migdal(ik,iqph)
           do i=1, num_wann
              if(wann_on_Fsurf(i,kpq_int)) then
                do iom=1,nmatsu/2
                  phiold(i,iom,kpq_int)=Gap_init*cmplx_1
                enddo
                do iom=1,nmatsu
                  jom=1-iom
                  phiold(i,jom,kpq_int)=phiold(i,iom,kpq_int)
               enddo
              endif
           enddo
        endif
     enddo
  enddo
     
end subroutine init_gap_step_k

subroutine init_gap_random_k(Gap_init,nmatsu,nk,num_wann,phiold)
  use w90_constants, only : dp, pi, cmplx_0, cmplx_1
  implicit none
  integer :: num_wann
  real(kind=dp) :: gap_init
  complex(kind=dp) :: phiold(num_wann,-nmatsu+1:nmatsu,nk)
  real(kind=dp), allocatable :: a(:),b(:)
  integer :: iom, jom,nmatsu, nk, ik, i
  
  phiold=cmplx_0

  allocate(a(nmatsu),b(nmatsu))

  call random_seed()



  do i=1, num_wann
    a=a*gap_init
    b=b*gap_init

! do iom=1,nmatsu/2
    do iom=1,nmatsu
     do ik=1,nk
        phiold(i,iom,ik)=cmplx(a(iom),b(iom))
     enddo
    enddo
  enddo
 
  do iom=1,nmatsu
     jom=1-iom
     phiold(:,jom,:)=phiold(:,iom,:)
  enddo
   

  deallocate(a,b)
  
end subroutine init_gap_random_k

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

subroutine reshuffle_Z_and_gap(num_wann, nmatsu, num_wann_red, imap_wann, &
                   z_scra, gap_scra, z, gap)
  use w90_constants, only : dp, cmplx_0
  implicit none
  integer :: num_wann, nmatsu, num_wann_red
  integer :: imap_wann(num_wann)
  complex(kind=dp) :: z_scra(num_wann, -nmatsu+1: nmatsu)
  complex(kind=dp) :: gap_scra(num_wann, -nmatsu+1: nmatsu)
  complex(kind=dp) :: z(num_wann, -nmatsu+1: nmatsu)
  complex(kind=dp) :: gap(num_wann, -nmatsu+1: nmatsu)
!
  integer :: i

  z_scra=cmplx_0
  gap_scra=cmplx_0
  do i=1, num_wann_red
     z_scra(i,:)=z(imap_wann(i),:)
     gap_scra(i,:)=gap(imap_wann(i),:)
  enddo


  return
end subroutine reshuffle_Z_and_gap


subroutine dump_selfE(nmatsu, nk_int, nq_int, num_wann, num_k_on_Fsurface, k_on_Fsurface,&
     num_kpq_on_Fsurface, theta, mustar, efermi_calc, wann_on_Fsurf, om_matsu, z, gap, iunit)
 use w90_constants, only : dp
 use kq_points, only : xk_int
 implicit none
 integer :: nmatsu, nk_int, num_wann, iunit, num_k_on_Fsurface, num_kpq_on_Fsurface, nq_int
 logical :: k_on_Fsurface(nk_int), wann_on_Fsurf(num_wann,nk_int)
 real(kind=dp) :: theta, mustar, efermi_calc
 real(kind=dp) :: om_matsu(-nmatsu+1:nmatsu)
 complex(kind=dp) :: z(num_wann,-nmatsu+1:nmatsu,nk_int)
 complex(kind=dp) :: gap(num_wann,-nmatsu+1:nmatsu,nk_int)
 
! internal
 integer :: i,iom,k,j

 write(iunit,'("  #   Number of Wannier functions ",1i4)') num_wann
 write(iunit,'("  #   nq, n. k on F. surface, n. k+q on F. surface")')
 write(iunit,'("     ",3i8, 1f16.8)') nk_int, nq_int, num_k_on_Fsurface, &
      real(num_kpq_on_Fsurface/nk_int,dp)
 write(iunit,'("  #   n matsubara,   theta,   mustar,  efermi")')
 write(iunit,'("      ",1i8, 3f16.8)') nmatsu, theta*11605.0, mustar, efermi_calc
 write(iunit,'("  # iom, pn*Zn, gap_n")')
 

 do k=1, nk_int
    if(k_on_Fsurface(k)) then
       write(iunit,'(3f16.8, 1L8)')  (xk_int(j,k), j=1,3), k_on_Fsurface(k)
       write(iunit,'(30L8)') (wann_on_Fsurf(i,k), i=1,num_wann)
       do i=1, num_wann
          if(wann_on_Fsurf(i,k)) then
             write(iunit,'(1i8)') i 
             do iom=-nmatsu+1, nmatsu
                write(iunit,'(5f16.8)')  om_matsu(iom), z(i,iom,k), &
                     om_matsu(iom)*gap(i,iom,k)/z(i,iom,k)
             enddo
          endif
       enddo
    endif
 enddo
 
 
end subroutine dump_selfE

 
subroutine calculate_average_gap(num_wann, nmatsu, nk_int, xk_int, z, gap, om_matsu, &
     k_on_Fsurface, num_k_on_Fsurface, wann_on_Fsurf, average_gap)
 use w90_constants, only : dp, cmplx_0
 implicit none
 integer :: nmatsu, nk_int, num_wann, num_k_on_Fsurface
 logical :: k_on_Fsurface(nk_int), wann_on_Fsurf(num_wann, nk_int)
 real(kind=dp) :: xk_int(3,nk_int), om_matsu(-nmatsu+1:nmatsu)
 complex(kind=dp) :: z(num_wann, -nmatsu+1:nmatsu, nk_int)
 complex(kind=dp) :: gap(num_wann, -nmatsu+1:nmatsu, nk_int)
 complex(kind=dp) :: average_gap(-nmatsu+1:nmatsu)
! internal
 integer :: k, i, iom

 average_gap=cmplx_0
 do k=1, nk_int
    if(k_on_Fsurface(k)) then
       do i=1,num_wann
          if(wann_on_Fsurf(i,k)) then
             do iom=-nmatsu+1,nmatsu
                average_gap(iom)=average_gap(iom)+  &
                  om_matsu(iom)*gap(i,iom,k)/z(i,iom,k)/real(num_k_on_Fsurface,dp)
             enddo
          ENDIF
       enddo
    endif
 enddo
 
end subroutine calculate_average_gap

