!    EPIq v 1.2, Electron-phonon interaction over k and q points
!    Copyright (C) 2022, Matteo Calandra, Gianni Profeta, Francesco Mauri, Giulio Volpato,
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


program epsilon
  use utility, only : utility_metric,utility_cart_to_frac,utility_frac_to_cart,&
       utility_recip_lattice
  use io_var, only : io_file_unit, io_time
  use w90_constants, only : pi,twopi,bohr,dp,ryd2ev,cmplx_0,cmplx_i, cmplx_1
  use wannier_window
  use kq_points, only : nk_int, xk_int,wk
  use cpu_timing
  IMPLICIT NONE
!
! Constants
!
  REAL(kind=dp), PARAMETER :: eps = 1.0d-6,                        &
                              ryd2cm1 = 13.6058*8065.5,            &
                              rydthz = 13.6058d0 * 241.796d0

!
! Integer variables
!
  LOGICAL ::       have_gamma,count_pts
  LOGICAL ::       lfound,lchimat, ef_from_input, ltransitions
  LOGICAL, allocatable :: compute_k(:)
!
! Integer variables
!
  integer                       :: nrpts,iom,nq,iqph,iqph_ref, nq_int,stdout, iou_trans
  integer                       :: lstr_i,lstr_j,lstr_format,ngauss,nsigma,nsigma_dos,iq,nt, nqs_
  INTEGER                       :: i,j,k,l,m,n,mu,nu,ialpha,isigma,icar,jcar,na,nb
  INTEGER                       :: ir,ios, counteri,counterj,counter
  INTEGER                       :: iounit,iounit2
  INTEGER                       :: nk_r,  nbnd_r,nbnd,ngauss_ph
  INTEGER                       :: nk1,nk2,nk3,npoints, loop_rpt
  INTEGER                       :: nntot  ! nntot=total number of neighbours per k point

  INTEGER, ALLOCATABLE          :: indexk(:),indexkpq(:)
  integer, ALLOCATABLE          :: irvec(:,:)
  integer, ALLOCATABLE          :: ndegen(:), kpq(:,:), g_kpq(:,:,:)

!
! Real variables and arrays
!

  REAL(kind=dp)                 :: efermi,dom,omega,eta, theta,beta, fac,rdotk, sigma_dos_min, sigma_dos_max
  real(kind=dp)                 :: real_lattice(3,3), recip_lattice(3,3), &
                                   real_metric(3,3), recip_metric(3,3)
  REAL(kind=dp)                 :: nel_r,nel,nel_from_input,E_min, E_max,  degauss,desigma_dos,celldm,volume
  REAL(kind=dp)                 :: k_int(3),sh(3),xkq_int(3)
  REAL(kind=dp)                 :: cart(3),reduced(3),xq_mom(3),xq_mom_bohr(3),dummy_lat(3,3)
  REAL(kind=dp)                 :: desigma, sigma_min, sigma_max, coulomb
  REAL(kind=dp)                 :: w0gauss,wgauss,efermig_monospin,dos_ef  !functions for smearing from PWSCF
  REAL(KIND=DP), ALLOCATABLE    :: mod_R(:)
  REAL(KIND=DP), ALLOCATABLE    :: eig(:,:), xq_int(:,:),efermi_calc(:),efermi_calc_dos(:),eig_int(:),eig_int_q(:)
  REAL(kind=dp), ALLOCATABLE    :: kpt_latt(:,:),sum_mod(:),bands(:,:),dosef(:),dos(:,:), kpt_all_plusq(:,:)
  REAL(kind=dp)                 :: om_trans_min,om_trans_max
  real(kind=dp)          :: drand1
!  real(kind=dp)                      :: rand

!
! Complex variables and arrays
!

  COMPLEX(kind=dp), ALLOCATABLE :: m_matrix(:,:,:,:)       ! m_matrix in wannierisation
  COMPLEX(kind=dp), ALLOCATABLE :: chi_mat_QE(:,:,:)     ! chimat from QE
  COMPLEX(kind=dp), ALLOCATABLE :: chi_mat_SCRA(:,:,:)   ! scratch
  COMPLEX(kind=dp), ALLOCATABLE :: chi_mat_DIS(:,:,:)    ! chimat disentangled
  COMPLEX(kind=dp), ALLOCATABLE :: chi_mat_R(:,:,:)    ! chimat disentangled
  COMPLEX(kind=dp), ALLOCATABLE :: chi_bare_nomat(:,:)    ! chimat disentangled
  COMPLEX(kind=dp), ALLOCATABLE :: chi_bare_mat(:,:)    ! chimat disentangled
  COMPLEX(kind=dp), ALLOCATABLE :: chi_mat_int(:,:)    ! chimat disentangled
  COMPLEX(kind=dp), ALLOCATABLE :: chi_RPA_nomat(:,:)    ! chimat disentangled
  COMPLEX(kind=dp), ALLOCATABLE :: chi_RPA_mat(:,:)    ! chimat disentangled
  COMPLEX(kind=dp), ALLOCATABLE :: epsilon_RPA_nomat(:,:)    ! chimat disentangled
  COMPLEX(kind=dp), ALLOCATABLE :: epsilon_RPA_mat(:,:)    ! chimat disentangled
  COMPLEX(kind=dp), ALLOCATABLE :: complex_id_WAN(:,:)    ! chimat disentangled
  
  
!
! Character variables and arrays
!

  CHARACTER*20                  :: prefix,postfix
  CHARACTER*3                   :: band_j, qlabel
  CHARACTER*20                  :: k_string,q_string
  character(len=30)             :: calculation
  character(len=33)             :: header_wan
  character(len=20)             :: checkpoint
  character(len=4)              :: verbosity

  namelist / input_chi / prefix,            &
                            theta,           &
                            nel_from_input,    &
                            E_min,E_max,npoints, &
                            verbosity , &
                            calculation,  &
                            sigma_min, sigma_max,nsigma,&
                            sigma_dos_min,sigma_dos_max,nsigma_dos , &
                            ngauss,  &
                            xq_mom, lchimat,&
                            celldm, &
                            ef_from_input, &
                            efermi, &
                            ltransitions, &
                            om_trans_min, om_trans_max

  !-----------------------------------------	
  ! Namelist defaults
  !-----------------------------------------	

  eta=0.01
  theta=300.0/11605
  nel_from_input=-1.0
  E_min=100
  E_max=-100
  npoints=1000
  verbosity='high'
  ngauss=0
  lchimat=.false.
  om_trans_min=-110.0
  om_trans_max=-100.0
  ltransitions=.false.
  !-----------------------------------------	
  !          read input..,                 |
  !-----------------------------------------

  read(5,input_chi,err=200,iostat=ios)
  
200 continue
  if(ios.ne.0) then 
     write(6,*) 'error in reading input',ios
     stop
  endif


  !-----------------------------------------	
  ! Some constants
  !-----------------------------------------	

  theta=theta/11605
  beta=1.d0/theta
  stdout=6
  iqph_ref=0

  if(ltransitions.and.om_trans_min.lt.0.d0.and.om_trans_max.lt.0.d0) then
     write(6,*) 'With ltransitions=.true. please specify om_trans_min,om_trans_max'
     stop
  endif

  if(ltransitions.and.om_trans_min.gt.om_trans_max) then
     write(6,*) 'om_trans_max must be bigger than om_trans_min'
     stop
  endif
  !-----------------------------------------
  !write header
  !-----------------------------------------

  call header_chi()

  !-----------------------------------------	
  !          read U_mn(k) from wannier     |
  !-----------------------------------------

    write(stdout,*) 'Reading Wannier information'
    !  call read_U_from_wannier(real_lattice, recip_lattice, old_format_dat,prefix,stdout)


  call param_read_chkpt_and_eig(real_lattice, recip_lattice, prefix)

  call wannier_report(real_lattice, recip_lattice, num_bands, num_wann, num_kpts, &
       have_disentangled, omega_invariant, wannier_centres, wannier_spreads, stdout)

  deallocate(wannier_centres)
  deallocate(wannier_spreads)  

  !-------------------------------------------------
  !Then I read chimat@<
  !-------------------------------------------------

  allocate(indexkpq(num_kpts))
  allocate(g_kpq(3,num_kpts,num_kpts))
  allocate(chi_mat_QE(num_bands,num_bands,num_kpts))
  allocate(xq_int(3,num_kpts))
!  allocate(kpq(num_kpts,num_kpts))

  xq_int=kpt_all
  write(6,*) 'xqmom=',xq_mom(1:3)
  write(6,*) 'lchimat=',lchimat
      write(6,*) 'prefix==',prefix

!  if(lchimat)  call read_chimat(num_kpts,num_bands,xq_int,xq_mom,indexkpq,&
!       g_kpq,chi_mat_QE,prefix,iqph_ref,real_lattice,celldm,stdout)

      if(lchimat)  call read_chimat_q(num_kpts,num_bands,xq_int,xq_mom,indexkpq,&
           g_kpq,chi_mat_QE,prefix,iqph_ref,real_lattice,celldm,stdout)
  
  if(lchimat) then
     write(6,*) 'iqph_ref=',iqph_ref
     write(6,*) xq_int(1:3,iqph_ref)
!     write(6,*) '--'
!     do i=1,num_kpts
!        write(6,*) i,indexkpq(i,iqph_ref)
!     enddo
  endif

  ! -----------------------------------------
  !   reading k=points for interpolation
  !------------------------------------------


  read(5,*) k_string
  !REMEMBER k-points in reduced coordinates.
  if(trim(adjustl(k_string)).eq.'automatic'.or.trim(adjustl(k_string)).eq.'AUTOMATIC') then
     read(5,*) nk1,nk2,nk3, sh(1),sh(2),sh(3)
     if(sh(1).lt.0.d0.or.sh(2).lt.0.d0.or.sh(3).lt.0.d0)   call rand_init(1234)
     if(sh(1).lt.0.d0) sh(1)=drand1()
     if(sh(2).lt.0.d0) sh(2)=drand1()
     if(sh(3).lt.0.d0) sh(3)=drand1()
     nk_int=nk1*nk2*nk3
     allocate(xk_int(3,nk_int))
     do i=0,nk1-1
        do j=0,nk2-1
           do k=0,nk3-1
              !  this is nothing but consecutive ordering
              n = k + j*nk3 + i*nk2*nk3 + 1
              !  xkg are the components of the complete grid in crystal axis
              xk_int(1,n) = DBLE(i)/nk1 + sh(1)/2.0/nk1
              xk_int(2,n) = DBLE(j)/nk2 + sh(2)/2.0/nk2
              xk_int(3,n) = DBLE(k)/nk3 + sh(3)/2.0/nk3
           end do
        end do
     end do
  else
     write(6,*) 'Wrong string for k-points, it should be automatic'
     stop
  endif


!----------------------------------------------------------------------
!  READING IS FINISHED 
!----------------------------------------------------------------------


  ALLOCATE(kpt_latt(3,num_kpts)) 
  ALLOCATE(u_matrix(num_wann,num_wann,num_kpts))
  ALLOCATE(u_matrix_q(num_wann,num_wann,num_kpts,num_kpts))
  ALLOCATE(u_matrix_opt(num_bands,num_wann,num_kpts))
  ALLOCATE(u_matrix_q_opt(num_bands,num_wann,num_kpts,num_kpts))
  ALLOCATE(indexk(num_kpts))


  
  do n=1,num_kpts
     indexk(n)=n
  enddo

  
!-------------------------
!   ...just a re-labelling
!-------------------------
  do k=1,num_kpts
     u_matrix_opt(:,:,k)=u_opt(:,:,indexk(k))
     u_matrix(:,:,k)=u_mat(:,:,indexk(k))
     kpt_latt(:,k)=kpt_all(:,indexk(k)) 
  enddo

  if(lchimat) then
     do iqph=1,num_kpts
        do k=1,num_kpts
           u_matrix_q_opt(:,:,k,iqph)=u_opt(:,:,indexkpq(k))
           u_matrix_q(:,:,k,iqph)=u_mat(:,:,indexkpq(k))     
        enddo
     enddo
  endif



  have_gamma=.false.
  
  do k=1,num_kpts
     if (all(kpt_latt(:,k)<0.000001)) have_gamma=.true.       
  end do
  if(.not. have_gamma) then
       write(6,'(1x,a)') '!!!! Kpoint grid does not include Gamma. Interpolation is incorrect. !!!!'
       stop
  endif
  
  allocate(irvec(3,3*num_kpts))  
  allocate(ndegen(3*num_kpts))   
  
  
  
  ! Find the number of points in the Wigner-Seitz cell
  
  call utility_metric(real_lattice,recip_lattice,real_metric,recip_metric)
     
  count_pts=.true.
  
  call wigner_seitz_copy(nrpts,num_kpts,ndegen,irvec,mp_grid,real_metric,count_pts)
  

  ! Set up the wigner_seitz vectors and transform Hamiltonian to WF basis
  count_pts=.false.
  call wigner_seitz_copy(nrpts,num_kpts,ndegen,irvec,mp_grid,real_metric,count_pts)



  if(verbosity.eq.'high') then
  !
  !    Calculate |R|
  !
    allocate(mod_R(nrpts))
  
    do ir=1,nrpts
       do i=1,3
          cart(i)=real_lattice(1,i)*irvec(1,ir) + &
                  real_lattice(2,i)*irvec(2,ir) + &
                  real_lattice(3,i)*irvec(3,ir) 
       end do
       mod_R(ir)=sqrt(cart(1)**2+cart(2)**2+cart(3)**2)
    enddo
  endif

!--------------------------------------------------
!        Disentangle    the Hamiltonian           |
!-------------------------------------------------
  write(6,*) 'Disentangling hamiltonian ...'
  allocate(eig_ham_wann(num_wann,num_kpts))
  allocate(eig(num_bands,num_kpts))


  if(have_disentangled) then
     
     ! slim down eigval to contain states within the outer window

     do k=1,num_kpts
        counter=0
        do j=1,num_bands
           if(lwindow(j,k)) then
              counter=counter+1
              eig(counter,k)=eigval(j,k)
           end if
        end do
     end do
     
     ! rotate eigval into the optimal subspace
     ! in general eigval would be a matrix at each kpoints
     ! but we choose u_matrix_opt such that the Hamiltonian is
     ! diagonal at each kpoint. (I guess we should check it here)
     
     eig_ham_wann=0.d0
     do k=1,num_kpts
        do i=1,num_wann
           do m=1,ndimwin(indexk(k))
!              eig_ham_wann(i,:)=eig_ham_wann(i,:)+eig(m,:)*Ryd2eV*&
!                   conjg(u_matrix_opt(m,i,:))*u_matrix_opt(m,i,:)
!              eig_ham_wann(i,k)=eig_ham_wann(i,k)+eig(m,k)*&
!                   conjg(u_mat(m,i,k))*u_mat(m,i,k)
                  eig_ham_wann(i,k)=eig_ham_wann(i,k)+eig(m,k)*&
                       conjg(u_opt(m,i,k))*u_opt(m,i,k)

           enddo
        enddo
     enddo
     deallocate(u_opt)
  else
     eig_ham_wann(1:num_wann,:)=eigval(1:num_wann,:)
  endif

 

!--------------------------------------------------
!        Here we disentangle chimat               |
!--------------------------------------------------

  if(lchimat) then

     write(6,*) 'have_disentagled=',have_disentangled
     if(have_disentangled) then
        allocate(chi_mat_scra(num_bands,num_bands,num_kpts))
        allocate(chi_mat_DIS(num_wann,num_wann,num_kpts))
        
        chi_mat_scra=cmplx_0
        chi_mat_dis=cmplx_0
        
        
        do k=1,num_kpts
           counteri=0
           do i=1,num_bands
              if(lwindow(i,k)) then
                 counteri=counteri+1
                 counterj=0
                 do j=1,num_bands
                    if(lwindow(j,indexkpq(k))) then
                       counterj=counterj+1
                       chi_mat_scra(counteri,counterj,k)=chi_mat_QE(i,j,k)
                    endif
                 enddo
              endif
           enddo
        enddo
 
        
        do k=1,num_kpts
           do i=1,num_wann
              do j=1,num_wann
                 do n=1,ndimwin(indexkpq(k))
                    do m=1,ndimwin(k)
                       chi_mat_DIS(i,j,k)=chi_mat_DIS(i,j,k)+ &
                            conjg(u_matrix_opt(m,i,k))*chi_mat_scra(m,n,k)*u_matrix_opt(n,j,indexkpq(k))
!                            conjg(u_matrix_opt(m,i,indexkpq(k)))*chi_mat_scra(m,n,k)*u_matrix_opt(n,j,k)
!                            u_matrix_opt(n,i,indexkpq(k))*chi_mat_scra(m,n,k)*conjg(u_matrix_opt(m,j,k))
!                            conjg(u_matrix_opt(m,i,indexkpq(k)))*chi_mat_scra(m,n,k)*u_matrix_opt(n,j,k)
!                            conjg(u_matrix_q_opt(m,i,k,iqph_ref))*chi_mat_scra(m,n,k)*u_matrix_opt(n,j,k)
                    enddo    
                 enddo	     
              enddo	     
           enddo	     
        enddo		     
        deallocate(chi_mat_scra)
!        write(6,*) 'chi_mat_DIS'
!        do iqph=1,num_kpts
!           do i=1,num_wann
!              do j=1,num_wann
!                 write(6,*) iqph,i,j,chi_mat_DIS(i,j,iqph)
!              enddo
!           enddo
!        enddo
!        stop
     else
        chi_mat_DIS=chi_mat_QE
     endif
  endif

  
  deallocate(chi_mat_QE)
  deallocate(lwindow,ndimwin,eigval)
  
!--------------------------------------------------
!        Transform g_op and H in gw_R and H_R     |
!--------------------------------------------------  
  
  allocate(ham_r(num_wann,num_wann,nrpts))

  write(6,*) 'Performing Fourier transform of H...'

  call plot_get_Hamil(num_kpts,num_wann,nrpts,irvec,ndegen, &
                      eig_ham_wann,kpt_all,u_mat,ham_r)


  write(6,*) '... done  '
   

   


  if(lchimat) then
     write(stdout,*) '---------------------------------'
     write(stdout,*) '        Performing Fourier transform of chimat...'
     write(stdout,*)
     write(stdout,*) ' number of points in R_el wigner seitz cell = ', nrpts
     write(stdout,*)
     
     allocate(chi_mat_R(num_wann, num_wann, nrpts))
     
!     call plot_get_Or(nrpts,num_kpts,num_wann,kpt_all,u_matrix,u_matrix_q &
     !          ,irvec,1,chi_mat_DIS,chi_mat_R)  !sss

     ALLOCATE(kpt_all_plusq(3,num_kpts))

     do n=1,num_kpts
        kpt_all_plusq(:,n)=kpt_all(:,n)+xq_int(:,iqph_ref)
     enddo
    
! This one localizes 
    call plot_get_Or_forchi(nrpts,num_kpts,num_wann,kpt_all_plusq,u_matrix_q(1,1,1,iqph_ref),u_matrix, &
         irvec,1,chi_mat_DIS,chi_mat_R)
!this one not

     deallocate(kpt_all_plusq)
     deallocate(chi_mat_DIS)
  endif

  DEALLOCATE(u_mat)
  DEALLOCATE(kpt_all)

  if(verbosity.eq.'high') then
     
     iounit=io_file_unit()
     
     open(unit=iounit,file=trim(prefix)//'_h_R.dat',status='unknown',form='formatted')
     rewind(iounit)
     
     write(iounit,*) '#|R|    Sum_ij |H_ij(R)|^2 '
     do ir=1,nrpts
        reduced=0.d0
        do i=1,num_wann
           do j=1,num_wann
              reduced(1)=reduced(1)+ &
                   sqrt(real(ham_r(i,j,ir)*conjg(ham_r(i,j,ir))))
              
           enddo
        enddo
        write(iounit,*) mod_R(ir), reduced(1)
        
     enddo
     
     close(iounit)


     if(lchimat) then
        iounit=io_file_unit()
        
        open(unit=iounit,file=trim(prefix)//'_chi_R.dat',status='unknown',form='formatted')
        rewind(iounit)
        
!        write(iounit,*) '#|R|    Sum_ij |chi_ij(R)|^2 '
!        do ir=1,nrpts
!           reduced=0.d0
!           do i=1,num_wann
!              do j=1,num_wann
!                 reduced(1)=reduced(1)+ &
!                      sqrt(real(chi_mat_R(i,j,ir)*conjg(chi_mat_R(i,j,ir))))
!              
!              enddo
!           enddo
!           write(iounit,*) mod_R(ir), reduced(1)
        !     enddo

        write(iounit,*) '#|R|    |chi_ij(R)|^2 '

           do i=1,num_wann
              do j=1,num_wann
                 write(iounit,*) '#i,j=',i,j
                 do ir=1,nrpts
                    write(iounit,*) mod_R(ir), sqrt(real(chi_mat_R(i,j,ir)*conjg(chi_mat_R(i,j,ir))))
                 enddo
                 write(iounit,*)
              enddo
           enddo


        close(iounit)
        DEALLOCATE (mod_R)
     endif

  endif


 
!=====================================================
!            Main loop of interpolation              |
!====================================================  
  
  write(6,*) '==================================='
  write(6,*) '         Begin interpolation       '
  write(6,*) '==================================='
  

!  write(6,*) 'calculation=',TRIM(ADJUSTL(calculation))



     
  write(6,*) '-------------------------------------'
  write(6,*) '   chi_bare_nomat calculation     '
  write(6,*) '      (no matrix elements)           '
  if(lchimat) then
     write(6,*) '  for q = ',xq_int(1:3,iqph_ref)
  else
     write(6,*) '  for q = ',xq_mom(1:3)
  endif
  write(6,*) '-------------------------------------'

  !
  !  First I need to calculate the Fermi level on the interpolated mesh
  !        (interpolate_bands is identical to get_U_int except that it
  !           does not calculate eigenvectors)
  !
  allocate(dosef(nsigma_dos))
  allocate(dos(npoints,nsigma_dos))
  allocate(bands(num_wann,nk_int))
  allocate(compute_k(nk_int))
  allocate(chi_bare_nomat(npoints, nsigma))
  allocate(chi_bare_mat(npoints, nsigma))
  allocate(eig_int(num_wann), eig_int_q(num_wann))  
  
  time_efermi(1)=io_time()

  do k=1,nk_int
     call interpolate_bands(nrpts,ndegen,num_wann,xk_int(1,k),irvec,bands(1,k),ham_r)
  enddo

  
  allocate(efermi_calc_dos(nsigma_dos))
  allocate(efermi_calc(nsigma))
  
  
  desigma_dos=(sigma_dos_max-sigma_dos_min)/real(nsigma_dos,dp)
  desigma=(sigma_max-sigma_min)/real(nsigma,dp)

  dom=(E_max-E_min)/npoints



  if(ef_from_input) then
     do isigma=1,nsigma
        efermi_calc(isigma)=efermi
     enddo
     do isigma=1,nsigma_dos
        efermi_calc_dos(isigma)=efermi
     enddo
     nel=nel_from_input
  else
     nel_r=nel_from_input
     degauss=sigma_dos_min
     call look_for_Fermi_level(nel,nel_r,num_wann,nk_int,wk,bands,efermi,efermi_calc_dos(1),degauss,ngauss)
     write(6,*) 'The number of electrons should be ',nel
     do isigma=2,nsigma_dos
        degauss=sigma_dos_min+desigma_dos*(isigma-1)
        efermi_calc_dos(isigma)=efermig_monospin(bands,num_wann,nk_int,wk,nel,degauss,ngauss,.false.)
     enddo
     do isigma=1,nsigma
        degauss=sigma_min+desigma*(isigma-1)
        efermi_calc(isigma)=efermig_monospin(bands,num_wann,nk_int,wk,nel,degauss,ngauss,.false.)
     enddo
  endif

  degauss=sigma_dos_min
  dosef(1)=dos_ef(ngauss, degauss, efermi_calc_dos(1), bands, nk_int num_wann,.false.)/2.0 !per spin
  
  dos=0.d0
  ngauss=0
  do iom=1,npoints
     omega=E_min+(iom-1)*dom
     dos(iom,1)=dos_ef(ngauss, degauss, efermi_calc_dos(1)+omega , bands, nk_int, num_wann,.false.)/2.0
  enddo
  

  write(6,*) 'The fermi level is (smallest smearing) ',efermi_calc(1)

  do isigma=2,nsigma_dos
     degauss=sigma_dos_min+desigma_dos*(isigma-1)
     do iom=1,npoints
        omega=E_min+(iom-1)*dom
        dos(iom,isigma)=dos_ef(ngauss, degauss, efermi_calc_dos(isigma)+omega, &
           bands, nk_int, num_wann,.false.)/2.0
     enddo
  enddo
     
     

  
  time_efermi(2)=io_time()
  write(6,*) 'Elapsed time in calculating Fermi Energy ', &
       time_efermi(2)-time_efermi(1),' sesconds'
  
  if(lchimat) then
     allocate(chi_mat_int(num_wann,num_wann))
     chi_mat_int=cmplx_0
  endif

  if(ltransitions.and..not.lchimat) then
     allocate(complex_id_WAN(num_wann,num_wann))
     complex_id_wan=cmplx_0
     do i=1,num_wann
        complex_id_wan(i,i)=cmplx_1
     enddo
  endif

  if(ltransitions) then
     iou_trans=io_file_unit()
     call define_band_string(iqph_ref, qlabel,lstr_i)
     open(unit=iou_trans,file=trim(adjustl(prefix))//'.transitions'//trim(adjustl(qlabel)),status='unknown',form='formatted')
  endif
  
  chi_bare_nomat=cmplx_0
  chi_bare_mat=cmplx_0

  DO k=1,nk_int      
     !        if(compute_k(k)) then
     
     time_interpolate(1)=io_time()
     

     call interpolate_bands(nrpts,ndegen,num_wann,xk_int(1,k),irvec,eig_int,ham_r)
     
     xkq_int(:)=xk_int(:,k)+xq_mom(:)

        
     call interpolate_bands(nrpts,ndegen,num_wann,xkq_int,irvec,eig_int_q,ham_r)
        
!     eig_int=eig_int/ryd2eV
!     eig_int_q=eig_int_q/ryd2eV
     
     call calculate_bare_chi_nomat(sigma_min,sigma_max,nsigma,ngauss,num_wann,nk_int, &
          eig_int,eig_int_q,efermi_calc,theta,E_min,E_max,npoints,chi_bare_nomat)

     if(lchimat) then
        call interp_chi_on_k(k, xk_int(1,k), irvec, ndegen, num_wann, &
             xq_mom,ham_r ,nrpts,chi_mat_int,chi_mat_R,num_kpts, &
                eig_int,eig_int_q)


        call calculate_bare_chi_mat(sigma_min,sigma_max,nsigma,ngauss,num_wann,nk_int, &
             eig_int,eig_int_q,efermi_calc,theta,E_min,E_max,npoints,chi_mat_int,chi_bare_mat)
     endif
     if(ltransitions.and.lchimat) then
        call dump_transitions(num_wann,xk_int(1,k),eig_int, eig_int_q,om_trans_min,om_trans_max, &
             chi_mat_int, theta, efermi_calc(1), iou_trans)
     elseif(ltransitions.and..not.lchimat) then
        call dump_transitions(num_wann,xk_int(1,k),eig_int, eig_int_q,om_trans_min,om_trans_max, &
             complex_id_wan, theta, efermi_calc(1), iou_trans)
     endif

  enddo !loop on k points
     
  if(lchimat) deallocate(chi_mat_int)

  
  iounit=io_file_unit()
  open(unit=iounit,file=trim(adjustl(prefix))//'.dos',status='unknown',form='formatted')
  
  write(iounit,*) '# Energy(eV), dos(ev/spin)'
  desigma=(sigma_dos_max-sigma_dos_min)/real(nsigma_dos,dp)
  dom=(E_max-E_min)/npoints
  do isigma=1,nsigma_dos
     degauss=sigma_dos_min+desigma_dos*(isigma-1)
     write(iounit,*) '# smearing=',degauss,'(eV)'
     write(iounit,*) '# E_f=',efermi_calc_dos(1),'(eV)' 
     do iom=1,npoints
        omega=E_min+(iom-1)*dom
        write(iounit,*) omega,dos(iom,isigma)
     enddo
     write(iounit,*)
  enddo
  
  close(iounit)
  
  
     
  call define_band_string(iqph_ref, qlabel,lstr_i)

  iounit=io_file_unit()
  open(unit=iounit,file=trim(adjustl(prefix))//'.chibare_nomat'//trim(adjustl(qlabel)),status='unknown',form='formatted')
  
  write(iounit,*) '# Energy(eV), chi_barenomat(a.u.)'
  desigma=(sigma_max-sigma_min)/real(nsigma,dp)
  do isigma=1,nsigma
     degauss=sigma_min+desigma*(isigma-1)
     write(iounit,*) '# smearing=',degauss,'(eV)' 
     do iom=1,npoints
        omega=E_min+(iom-1)*dom
        write(iounit,*) omega,real(chi_bare_nomat(iom,isigma),dp),aimag(chi_bare_nomat(iom,isigma))
     enddo
     write(iounit,*)
  enddo
  
  close(iounit)


  iounit=io_file_unit()
  open(unit=iounit,file=trim(adjustl(prefix))//'.chibare_mat'//trim(adjustl(qlabel)),status='unknown',form='formatted')
  
  write(iounit,*) '# Energy(eV), chi_barnomat(ev/spin)'
  desigma=(sigma_max-sigma_min)/real(nsigma,dp)
  do isigma=1,nsigma
     degauss=sigma_min+desigma*(isigma-1)
     write(iounit,*) '# smearing=',degauss,'(eV)' 
     do iom=1,npoints
        omega=E_min+(iom-1)*dom
        write(iounit,*) omega,real(chi_bare_mat(iom,isigma),dp),aimag(chi_bare_mat(iom,isigma))
     enddo
     write(iounit,*)
  enddo


  allocate(chi_RPA_nomat(npoints,nsigma))
  allocate(chi_RPA_mat(npoints,nsigma))
  allocate(epsilon_RPA_nomat(npoints,nsigma))
  allocate(epsilon_RPA_mat(npoints,nsigma))
  !
  ! Calculate chi_RPA , epsilon_RPA
  !

  call utility_frac_to_cart(xq_mom,xq_mom_bohr,recip_lattice)
  xq_mom_bohr=xq_mom_bohr*bohr

  write(6,*)'xq(bohr-1)=', xq_mom_bohr
  
  !-------------------------------------------------------------
  ! 3d Coulomb
  !
  ! Conversion:
  !   4*pi*e^2/Omega/q^2 = (8*pi/Omega_b/q^2_b)  * (e^2/2 a_0) =
  !                      = (8*pi/Omega_b/q^2_b)  *13.6058
  ! where Omega_b = unit cell volume in Bohr
  !       q_b     = q-vector in bohr-1
  !
  !-------------------------------------------------------------

  call utility_recip_lattice (real_lattice,dummy_lat,volume)

  volume=volume/bohr/bohr/bohr

  write(6,*)'volume(bohr)=',volume 

  coulomb=8*pi*Ryd2ev/(xq_mom_bohr(1)**2+xq_mom_bohr(2)**2+xq_mom_bohr(3)**2)/volume 

  write(6,*)'coulomb*2*Ryd2eV/volume(bohr-1)=',coulomb 
  
  !
  ! epsilon neglecting matrix elements
  !
  
  do iom=1,npoints
     do isigma=1,nsigma
        chi_RPA_nomat(iom,isigma)=chi_bare_nomat(iom,isigma)/(1.d0-coulomb*chi_bare_nomat(iom,isigma)) !Vignale 5.33
     enddo
  enddo

  do iom=1,npoints
     do isigma=1,nsigma
        epsilon_RPA_nomat(iom,isigma)=1.d0+coulomb*chi_RPA_nomat(iom,isigma)
     enddo
  enddo

  iounit=io_file_unit()
  open(unit=iounit,file=trim(adjustl(prefix))//'.chi_RPA_nomat'//trim(adjustl(qlabel)),status='unknown',form='formatted')
  
  write(iounit,*) '# Energy(eV), chi_barnomat(a.u.)'
  desigma=(sigma_max-sigma_min)/real(nsigma,dp)
  do isigma=1,nsigma
     degauss=sigma_min+desigma*(isigma-1)
     write(iounit,*) '# smearing=',degauss,'(eV)' 
     do iom=1,npoints
        omega=E_min+(iom-1)*dom
        write(iounit,*) omega,real(chi_RPA_nomat(iom,isigma),dp),aimag(chi_RPA_nomat(iom,isigma))
     enddo
     write(iounit,*)
  enddo
  close(iounit)

  iounit=io_file_unit()
 
  open(unit=iounit,file=trim(adjustl(prefix))//'.epsilonM1_RPA_nomat'//trim(adjustl(qlabel)),status='unknown',form='formatted')  
  write(iounit,*) '# Energy(eV), epsilonM1_RPA_nomat'
  desigma=(sigma_max-sigma_min)/real(nsigma,dp)
  do isigma=1,nsigma
     degauss=sigma_min+desigma*(isigma-1)
     write(iounit,*) '# smearing=',degauss,'(eV)' 
     do iom=1,npoints
        omega=E_min+(iom-1)*dom
        write(iounit,*) omega,real(epsilon_RPA_nomat(iom,isigma),dp),aimag(epsilon_RPA_nomat(iom,isigma))
     enddo
     write(iounit,*)
  enddo
  close(iounit)

  iounit=io_file_unit()

  open(unit=iounit,file=trim(adjustl(prefix))//'.epsilon_RPA_nomat'//trim(adjustl(qlabel)),status='unknown',form='formatted') 
  write(iounit,*) '# Energy(eV), epsilon_RPA_nomat(ev/spin)'
  desigma=(sigma_max-sigma_min)/real(nsigma,dp)
  do isigma=1,nsigma
     degauss=sigma_min+desigma*(isigma-1)
     write(iounit,*) '# smearing=',degauss,'(eV)' 
     do iom=1,npoints
        omega=E_min+(iom-1)*dom
        epsilon_RPA_nomat(iom,isigma)=1.d0/epsilon_RPA_nomat(iom,isigma)
        write(iounit,*) omega,real(epsilon_RPA_nomat(iom,isigma),dp),aimag(epsilon_RPA_nomat(iom,isigma))
     enddo
     write(iounit,*)
  enddo
  close(iounit)


  
  !
  ! epsilon with matrix elements (actually epsilon is here epsilon-1)
  !
  if(lchimat) then
     do iom=1,npoints
        do isigma=1,nsigma
           chi_RPA_mat(iom,isigma)=chi_bare_mat(iom,isigma)/(1.d0-coulomb*chi_bare_mat(iom,isigma))
        enddo
     enddo

     do iom=1,npoints
        do isigma=1,nsigma
           epsilon_RPA_mat(iom,isigma)=1.d0+coulomb*chi_RPA_mat(iom,isigma)
        enddo
     enddo

     iounit=io_file_unit()
     open(unit=iounit,file=trim(adjustl(prefix))//'.chi_RPA_mat'//trim(adjustl(qlabel)),status='unknown',form='formatted')

     write(iounit,*) '# Energy(eV), chi_RPA_mat(a.u.)'
     desigma=(sigma_max-sigma_min)/real(nsigma,dp)
     do isigma=1,nsigma
        degauss=sigma_min+desigma*(isigma-1)
        write(iounit,*) '# smearing=',degauss,'(eV)'
        do iom=1,npoints
           omega=E_min+(iom-1)*dom
           write(iounit,*) omega,real(chi_RPA_mat(iom,isigma),dp),aimag(chi_RPA_mat(iom,isigma))
        enddo
        write(iounit,*)
     enddo
     close(iounit)

    open(unit=iounit,file=trim(adjustl(prefix))//'.epsilonM1_RPA_mat'//trim(adjustl(qlabel)),status='unknown',form='formatted')
    write(iounit,*) '# Energy(eV), epsilonM1_RPA (a.u.)'
    desigma=(sigma_max-sigma_min)/real(nsigma,dp)
    do isigma=1,nsigma
       degauss=sigma_min+desigma*(isigma-1)
       write(iounit,*) '# smearing=',degauss,'(eV)'
       do iom=1,npoints
        omega=E_min+(iom-1)*dom
        write(iounit,*) omega,real(epsilon_RPA_mat(iom,isigma),dp),aimag(epsilon_RPA_mat(iom,isigma))
       enddo
       write(iounit,*)
    enddo
    close(iounit)

    iounit=io_file_unit()

    open(unit=iounit,file=trim(adjustl(prefix))//'.epsilon_RPA_mat'//trim(adjustl(qlabel)),status='unknown',form='formatted')
    write(iounit,*) '# Energy(eV), epsilon_RPA (a.u.)'
    desigma=(sigma_max-sigma_min)/real(nsigma,dp)
    do isigma=1,nsigma
     degauss=sigma_min+desigma*(isigma-1)
     write(iounit,*) '# smearing=',degauss,'(eV)'
     do iom=1,npoints
        omega=E_min+(iom-1)*dom
        epsilon_RPA_mat(iom,isigma)=1.d0/epsilon_RPA_mat(iom,isigma)
        write(iounit,*) omega,real(epsilon_RPA_mat(iom,isigma),dp),aimag(epsilon_RPA_mat(iom,isigma))
     enddo
     write(iounit,*)
  enddo
  close(iounit)


  endif

     
  write(6,*) '==================================='
  write(6,*) '         End interpolation       '
  write(6,*) '==================================='
  
  
  
  
  
  deallocate(u_matrix)
  deallocate(irvec,ndegen)
  deallocate(kpt_latt)
  deallocate(eig_ham_wann)
  deallocate(xk_int)
  
  
  
  
end program epsilon







!
! in this routine the k-points must enter in crystalline coordinates
!
subroutine identify_kpq_general_grid(num_kpts,kpt_all,indexk,indexkpq,xq)
  use w90_constants, only : dp
  implicit none
  integer :: num_kpts,nk_int
  integer :: indexk(num_kpts),indexkpq(num_kpts)
  real(kind=dp) :: xq(3)
  real(kind=dp) kpt_all(3,num_kpts)
!
  !internal
  logical :: exst
  integer :: i,j,k,n,iqs,iqbig
  real(kind=dp) Gvec(3)

  do n=1,num_kpts
     indexk(n)=n
  enddo

  !
  ! I verify that all the k+q of the small belongs to the grid
  !

  indexkpq=0

  do iqbig=1,num_kpts
     do iqs=1,num_kpts
        if(dabs(kpt_all(1,iqbig)-xq(1)-kpt_all(1,iqs)).lt.1.d-6.and. &
             dabs(kpt_all(2,iqbig)-xq(2)-kpt_all(2,iqs)).lt.1.d-6.and. &
             dabs(kpt_all(3,iqbig)-xq(3)-kpt_all(3,iqs)).lt.1.d-6) then
           indexkpq(iqs)=iqbig
           goto 734
           
        else
           do i=-4,4
              do j=-4,4
                 do k=-4,4
                    Gvec(1)=i+kpt_all(1,iqs)+xq(1)
                    Gvec(2)=j+kpt_all(2,iqs)+xq(2)
                    Gvec(3)=k+kpt_all(3,iqs)+xq(3)
                    if(dabs(kpt_all(1,iqbig)-Gvec(1)).lt.1.d-6.and. &
                         dabs(kpt_all(2,iqbig)-Gvec(2)).lt.1.d-6.and. &
                         dabs(kpt_all(3,iqbig)-Gvec(3)).lt.1.d-6) then
                       indexkpq(iqs)=iqbig
                       goto 734
                    endif
                 enddo
              enddo
           enddo
        endif
     enddo
     write(6,*) 'ERROR,cannot find k+q'
     stop
734 continue
  enddo
  
  
                 


end subroutine identify_kpq_general_grid



subroutine define_band_string(index,string,lstr)
  implicit none
  integer index,lstr
  character*3 string

! here put a check on the string length  

  string=' '
  if(index < 10) then
     WRITE( string(1:1), '(I1)' ) index
     lstr=1
  elseif(index < 100) then
     WRITE( string(1:2), '(I2)' ) index
     lstr=2
  elseif(index < 1000) then
     WRITE( string(1:3), '(I3)' ) index
     lstr=3
  endif
 
  string=trim(adjustl(string))
end subroutine define_band_string


subroutine transf_g_normal_modes_basis(num_wann,nmodes,zz,dyn,zz_scra,g_int,g_mu)
  use w90_constants, only : dp, cmplx_0,cmplx_1
  use utility,    only : utility_zgemm
  implicit none
  integer           ::num_wann,nmodes
  COMPLEX(kind=dp)  :: g_mu(num_wann,num_wann,nmodes)
  complex(kind=dp)  :: g_int(num_wann,num_wann,nmodes)
  complex(kind=dp) :: dyn(nmodes,nmodes), zz(nmodes,nmodes),zz_scra(nmodes,nmodes)
  !internal 
  integer           :: i,j,mu,nu,ialpha


  !
  ! Now we go transform to the normal modes basis
  !

  call utility_zgemm(zz_scra,zz,'C',dyn,'N',nmodes)

!  call zgemm('C','N',nmodes,nmodes,nmodes,cmplx_1,zz,nmodes,dyn,nmodes,&
!       cmplx_0,zz_scra,nmodes)


!  ZGEMM(TRANSA,TRANSB,M,N,K,ALPHA,A,LDA,B,LDB,BETA,C,LDC)
  call zgemm('N','N',num_wann*num_wann,nmodes,nmodes,cmplx_1,g_int(1,1,1),&
       num_wann*num_wann,dyn,nmodes,cmplx_0,g_mu,num_wann*num_wann)

! which is the same as this
! 
!  g_mu=(0.d0,0.d0)
!  do j=1,num_wann
!     do i=1,num_wann
!        do mu=1,nmodes
!           do nu=1,nmodes
!              do ialpha=1,nmodes
!                 g_mu(i,j,mu)=g_mu(i,j,mu)+g_int(i,j,ialpha)*conjg(zz(nu,ialpha))&
!                      *dyn(nu,mu)
!              enddo
!           enddo
!        enddo
!     enddo
!  enddo

end subroutine transf_g_normal_modes_basis

!
! The routine below is never used here but it can be useful
!  (in the case it is needs to be rewritten with dgemm
!
subroutine transf_g_cartesian_basis(num_wann,nmodes,zz,g_int,g_mu)
  use w90_constants, only : dp, cmplx_0,cmplx_1
  use utility,    only : utility_zgemm
  implicit none
  integer           ::num_wann,nmodes
  COMPLEX(kind=dp)  :: g_mu(num_wann,num_wann,nmodes)
  complex(kind=dp)  :: g_int(num_wann,num_wann,nmodes)
  complex(kind=dp) ::  zz(nmodes,nmodes)
  !internal 
  integer           :: i,j,mu,nu,ialpha


  !
  ! Now we go transform to the normal modes basis
  !

  g_mu=(0.d0,0.d0)
  do j=1,num_wann
     do i=1,num_wann
        do mu=1,nmodes
           do ialpha=1,nmodes
              g_mu(i,j,mu)=g_mu(i,j,mu)+g_int(i,j,ialpha)*conjg(zz(nu,ialpha))
           enddo
        enddo
     enddo
  enddo

!
! optimization with dgemv possible
!

end subroutine transf_g_cartesian_basis



  

subroutine look_for_fermi_level(nel,nel_r,num_wann,nk_int,wk,bands,efermi,efermi_calc,degauss,ngauss)
  use w90_constants, only :dp
  implicit none
  integer       :: nk_int,num_wann,ngauss
  real(kind=dp) :: nel,nel_r,degauss
  real(kind=dp) :: efermi,efermi_calc
  real(kind=dp) :: bands(num_wann,nk_int)
  real(kind=dp) :: wk(nk_int)
  !internal
  integer       :: i,ifermi
  integer       :: nef
  real(kind=dp) :: nel_try, efermig_monospin,efscr
  real(kind=dp), allocatable :: ef_tower(:)

  nef=int(nel_r)

!  write(6,*) 'nel_r=',nel_r,' nef=',nef

  allocate(ef_tower(1:nef))

  ef_tower=0.0
  
  do i=1,nef
     nel_try=nel_r-nef+i
     if(nel_try.eq.2*num_wann) then
        ef_tower(i)=maxval(bands)
     elseif(nel_try.gt.2*num_wann) then
        ef_tower(i)=maxval(bands)+100.0
     else
        ef_tower(i)=efermig_monospin(bands,num_wann,nk_int,wk,nel_try,degauss,ngauss)
     endif
  enddo

  efscr=minval(abs(ef_tower-efermi))

  do i=1,nef
     if(abs(abs(ef_tower(i)-efermi)-efscr).lt.1.d-6) then
        nel=nel_r-nef+i
        exit
     endif
  enddo
  efermi_calc=ef_tower(nint(nel))

  deallocate(ef_tower)

end subroutine look_for_fermi_level
  





subroutine calculate_nesting_factor(sigma_min, sigma_max, nsigma,ngauss,num_wann,nk_int,&
     eig_int,eig_int_q,efermi,double_delta)
  use w90_constants, only : dp,pi,ryd2eV
  implicit none
  integer        :: nsigma,ngauss,num_wann,nk_int
  real(kind=dp)  :: sigma_min, sigma_max
  real(kind=dp)  :: eig_int(num_wann),eig_int_q(num_wann)
  real(kind=dp)  :: double_delta(nsigma)
  real(kind=dp)  :: efermi(nsigma)
  ! internal
  integer        :: isigma,i,j,mu
  real(kind=dp)  :: degauss,w0g1,w0g2,w0g3,arg,g2
  ! functions
  real(kind=dp)  :: wgauss,w0gauss,dos_ef,desigma


  !     arg=2.d0/real(nk_int)*ryd2ev*ryd2ev  !weights are normalized to 2.0 (see pwscf)
  arg=2.d0/real(nk_int)  !weights are normalized to 2.0 (see pwscf)
  desigma=(sigma_max-sigma_min)/nsigma

  g2=1.0

  
  do isigma=1,nsigma   ! LOOP ON SMEARING
     degauss=desigma*(isigma-1)
     
     do i=1,num_wann
        w0g1 = w0gauss ( (efermi(isigma) - eig_int(i) ) / degauss, ngauss) &
             / degauss
        do j=1,num_wann
           w0g2 = w0gauss ( (efermi(isigma) - eig_int_q(j) ) / degauss, ngauss) &
                / degauss

           double_delta(isigma)=double_delta(isigma)+arg*w0g1*w0g2 
           
        enddo
     enddo
  enddo  !loop on smearing



end subroutine calculate_nesting_factor



subroutine calculate_bare_chi_nomat(sigma_min,sigma_max,nsigma,ngauss,num_wann,nk_int, &
     eig_int,eig_int_q,efermi,theta,omega_min,omega_max,nomega,chi_bare_nomat)
  use w90_constants, only : dp,pi,ryd2eV,cmplx_0
  implicit none
  REAL(kind=dp), PARAMETER :: eps = 1.0d-5
  integer        :: ngauss,num_wann,nmodes,nk_int,nsigma,nomega
  real(kind=dp)  :: sigma_min,sigma_max
  real(kind=dp)  :: sigma,efermi(nsigma),eta,omega_min,omega_max,omega,theta
  real(kind=dp)  :: eig_int(num_wann),eig_int_q(num_wann)
  complex(kind=dp) :: chi_bare_nomat(nomega,nsigma)
  ! internal
  integer        :: isigma,i,j,ipert,jpert,ibeta,iomega
  real(kind=dp)  :: degauss,wg1,wgp,wk,domega
  real(kind=dp)  :: w0g,desigma,de
  complex(kind=dp) :: deltae
  ! functions
  real(kind=dp)  :: wgauss,dummy(2)
  real(kind=dp)  :: w0gauss


  desigma=(sigma_max-sigma_min)/nsigma
  if(nomega.eq.1.and.abs(omega_min).lt.eps.and.abs(omega_max).lt.eps) then
     write(6,*) 'omega=0'
     wk=2.d0/real(nk_int)  !weights are normalized to 2.0 (see pwscf)
     domega=(omega_max-omega_min)/real(nomega,dp)
     do isigma=1,nsigma
        degauss=sigma_min+(isigma-1)*desigma
        do i=1,num_wann
           wg1 = wgauss ((efermi(isigma) - eig_int(i)) / theta, -99)          !<----  here we should actually have beta
           w0g = w0gauss ((efermi - eig_int(i)) / degauss, ngauss) &
                     / degauss
           do j=1,num_wann
              wgp = wgauss ((efermi(isigma) - eig_int_q(j)) / theta, -99)     !<----  here we should actually have beta
              deltae = CMPLX(eig_int_q(j) - eig_int(i),-degauss)
              de=eig_int_q(j) - eig_int(i)
              if(abs(eig_int_q(j) - eig_int(i)).lt.eps) then
                 ! functions
                 dummy(1)=-wk*w0g
                 dummy(2)=de*(wgp - wg1)*pi
              else
                 dummy(1)=wk*(wgp - wg1)/(eig_int_q(j) - eig_int(i))
                 dummy(2)=+real(cmplx((0.0,1.0)*wk*(wgp - wg1)*de))
              endif
              chi_bare_nomat(1,isigma) = chi_bare_nomat (1, isigma)+ CMPLX(dummy(1),dummy(2))
              

           enddo
        enddo
     enddo
     
  else
     wk=2.d0/real(nk_int)  !weights are normalized to 2.0 (see pwscf)
     domega=(omega_max-omega_min)/real(nomega,dp)
     do isigma=1,nsigma
        degauss=sigma_min+(isigma-1)*desigma
        do i=1,num_wann
           wg1 = wgauss ((efermi(isigma) - eig_int(i)) / theta, -99)          !<----  here we should actually have beta
           !     w0g = w0gauss ((efermi - eig_int(i)) / degauss, ngauss) &
           !          / degauss
           do j=1,num_wann
              wgp = wgauss ((efermi(isigma) - eig_int_q(j)) / theta, -99)     !<----  here we should actually have beta
              do iomega=1,nomega
                 omega=omega_min+(iomega-1)*domega
                 deltae = CMPLX(eig_int_q(j) - eig_int(i)-omega,-degauss)
                 chi_bare_nomat(iomega,isigma) = chi_bare_nomat (iomega, isigma)&
                      + wk*(wgp - wg1) / deltae       !(f_k+q  - f_k)/(e_k+q-e_k-omega-idelta)  : see vignale 4.1
              enddo
           enddo
        enddo
     enddo

  endif

        
end subroutine calculate_bare_chi_nomat


subroutine calculate_bare_chi_mat(sigma_min,sigma_max,nsigma,ngauss,num_wann,nk_int, &
     eig_int,eig_int_q,efermi,theta,omega_min,omega_max,nomega,g_int,chi_bare_mat)
  use w90_constants, only : dp,pi,ryd2eV
  implicit none
  integer        :: ngauss,num_wann,nmodes,nk_int,nsigma,nomega
  real(kind=dp)  :: sigma,efermi(nsigma),eta,omega_min,omega_max,omega,theta
  real(kind=dp)   :: sigma_min,sigma_max
  real(kind=dp)  :: eig_int(num_wann),eig_int_q(num_wann)
  complex(kind=dp) :: chi_bare_mat(nomega,nsigma),g_int(num_wann,num_wann)
  ! internal
  integer        :: isigma,i,j,ipert,jpert,ibeta,iomega
  real(kind=dp)  :: degauss,wg1,wgp,wk,domega,desigma
!  real(kind=dp)  :: w0g
  complex(kind=dp) :: weight,deltae
  ! functions
  real(kind=dp)  :: wgauss
!  real(kind=dp)  :: w0gauss



  wk=2.d0/real(nk_int)  !weights are normalized to 2.0 (see pwscf)
  domega=(omega_max-omega_min)/real(nomega,dp)
  desigma=(sigma_max-sigma_min)/nsigma
  do isigma=1,nsigma
     degauss=sigma_min+(isigma-1)*desigma
     do i=1,num_wann
        wg1 = wgauss ((efermi(isigma) - eig_int(i)) / theta, -99)          !<----  here we should actually have beta
        !     w0g = w0gauss ((efermi - eig_int(i)) / degauss, ngauss) &
        !          / degauss
        do j=1,num_wann
           wgp = wgauss ((efermi(isigma) - eig_int_q(j)) / theta, -99)     !<----  here we should actually have beta
           do iomega=1,nomega
              omega=omega_min+(iomega-1)*domega
              deltae = CMPLX(eig_int_q(j) - eig_int(i)-omega,-degauss)
               chi_bare_mat(iomega,isigma) = chi_bare_mat (iomega, isigma)+ &
                    g_int(i,j)*conjg(g_int(i,j))*wk*(wgp - wg1) / deltae
           enddo
        enddo
     enddo
  enddo
  
        
end subroutine calculate_bare_chi_mat

subroutine dump_transitions(num_wann, xk_int,eig_int, eig_int_q,om_trans_min,om_trans_max, chi_mat_int, theta, efermi,iounit)
  use w90_constants, only : dp,pi,ryd2eV
  implicit none
  integer :: num_wann, iounit
  real(kind=dp) :: om_trans_min, om_trans_max,theta, efermi
  real(kind=dp) :: xk_int(3)
  complex(kind=dp) :: chi_mat_int(num_wann,num_wann)
  real(kind=dp) :: eig_int(num_wann), eig_int_q(num_wann)
  ! internal
  integer:: i,j
  real(kind=dp) :: wgi,wgj
  real(kind=dp)  :: wgauss
  
  do i=1,num_wann
     wgi = wgauss ((efermi - eig_int(i)) / theta, -99)
     do j=1,num_wann
        wgj = wgauss ((efermi - eig_int_q(j)) / theta, -99)
        if(dabs(wgj-wgi).gt.1.d-5.and.(eig_int_q(j)-eig_int(i).lt.om_trans_max).and.&
             (eig_int_q(j)-eig_int(i).gt.om_trans_min)) then
           write(iounit,*) xk_int(1:3), eig_int(i), eig_int_q(j),eig_int_q(j)-eig_int(i),&
                (wgj-wgi)*chi_mat_int(i,j)*conjg(chi_mat_int(i,j))
        endif
     enddo
  enddo

  
     
end subroutine dump_transitions
  
