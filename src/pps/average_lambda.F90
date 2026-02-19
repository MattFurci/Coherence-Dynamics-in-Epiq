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


program average_lambda
  use w90_constants, only :dp,ryd2eV,pi
  use kq_points,     only : xq_int,nq_int,wq_int
  use io_var, only : io_file_unit
  implicit none
  !
  !  real lattice as in wannier and in angstrom
  !  
  !
  ! input variables
  !
  integer                       :: nsigma, n_mustar
  real(kind=dp)                 :: sigma_min, sigma_max 
  real(kind=dp)                 :: chosen_sigma, omega_cut,omega_cut_high 
  real(kind=dp)                 :: celldm1, mu_min, mu_max
  CHARACTER(len=20)             :: prefix
  
  !
  ! logical
  !
  !
  
  logical                       :: lfound, lkp_sequential
  !
  ! integer variables
  !
  integer                       :: ios, ilambdaunit, nlines
  integer                       :: iqs,i, mu, iqph, isigma,j, imu
  integer                       :: nmodes
  
  !
  ! real variables
  !
  
  real(kind=dp)                 :: dmu,mc_millan,mustar,mc_millan_na,lam_partial
  real(kind=dp)                 :: dummy,  conv_factor_lw, degauss, dsigma
  real(kind=dp)                 :: nesting_factor, lamq_o_nesting, lamq_o_nesting_av
  real(kind=dp), allocatable    :: sigma_(:), lambda_av(:), lambda_om_av(:)
  real(kind=dp), allocatable    :: av_log(:), av_om_log(:), lambda(:,:)
  real(kind=dp), allocatable    :: gamma_allen(:,:), gamma_fermi(:,:),gamma_se(:,:)
  real(kind=dp), allocatable    :: double_delta(:),dosef(:),efermi_calc(:)
  real(kind=dp), allocatable    :: omega_ph(:), gamma_factor(:), av_nesting(:)
  real(kind=dp), allocatable    :: lam_over_nesting(:)
  
  
  
  !
  ! real variables
  !
  
  character(len=256)                 :: kline
  
  namelist / input_lambda / prefix, sigma_min, sigma_max, nsigma, &
       celldm1, mu_min, mu_max, n_mustar, lkp_sequential, omega_cut, &
       omega_cut_high
  
  !
  ! Namelist defaults
  !
  
  prefix=' '
  lkp_sequential=.false.
  celldm1=1.d0
  
  sigma_min=-5.d0
  sigma_max=-5.d0
  nsigma=-1
  omega_cut=1.0 
  omega_cut_high=20000.0 
  
  !
  ! some constants
  !
  
  conv_factor_lw=ryd2eV*1000.d0
  
  !
  ! read namelist
  !
  
  read(5,input_lambda,err=200,iostat=ios)
  
200 continue
  if(ios.ne.0) then 
     write(6,*) 'error in reading input',ios
     stop
  endif
  
  
  
  if(prefix.eq.' ') then
     write(6,*) 'Prefix missing!'
     stop
  endif
  
  if(sigma_min.lt.0.or.sigma_max.lt.0.d0) then
     write(6,*) 'Please specify sigma_min and sigma_max'
     stop
  endif
  
  sigma_min=sigma_min*ryd2eV
  sigma_max=sigma_max*ryd2eV
  
  call read_q_points_av_lambda(celldm1)
  
  !
  !   The I verify that the sum over the weights is one, otherwise
  !   I renormalize the weights
  !
  dummy=0.d0
  do iqs=1,nq_int
    if(dabs(xq_int(1,iqs)).gt.1.d-8.or.dabs(xq_int(2,iqs)).gt.1.d-8 &
         .or.dabs(xq_int(3,iqs)).gt.1.d-8) then
       dummy=dummy+wq_int(iqs)
    endif
  enddo
  
  write(6,*) ' sum of weights is ',dummy
  wq_int=wq_int/dummy
  
  write(6,*) ' renormalized to ',sum(wq_int)
  
  
  write(6,*) '-------------------------------------'
  write(6,*) ' Electron-phonon coupling calculation'
  write(6,*) '      (average over a grid)  '
  write(6,*) '-------------------------------------'
  
  ilambdaunit=io_file_unit()
  open(unit=ilambdaunit,file=trim(adjustl(prefix))//'_lambda.d',status='unknown',form='formatted')
  rewind(ilambdaunit)
  
  !
  !   How many lines in file ?
  !
  
  call file_count_line(ilambdaunit,nlines)
  write(6,*) trim(adjustl(prefix))//'_lambda.d has ',nlines,' lines'
  rewind(ilambdaunit)
  
  !
  !   How many modes in file ?
  !
  
  nmodes=0
  do i=1,nlines
     read(ilambdaunit,'(a)') kline
     !if(kline(1:14)=='#  mode number') then
     if(kline(1:15)==' #  mode number') then
	!read(kline(15:),*) mu
	read(kline(16:),*) mu
        if(mu.gt.nmodes) then
          nmodes=mu
        else
          exit
	endif
     endif
  enddo

  write(6,*) 'Number of modes is ',nmodes
  
  allocate(sigma_(nsigma))
  allocate(lambda_av(nsigma),lambda_om_av(nsigma))
  allocate(av_log(nsigma),av_om_log(nsigma),lam_over_nesting(nsigma))
  allocate(lambda(nsigma,nmodes))
  allocate(gamma_allen(nsigma,nmodes),gamma_fermi(nsigma,nmodes),gamma_se(nsigma,nmodes))
  allocate(double_delta(nsigma),dosef(nsigma),efermi_calc(nsigma))     
  allocate(omega_ph(nmodes))
  allocate(gamma_factor(nmodes))
  allocate(av_nesting(nsigma))
  lambda_av=0.d0
  lambda_om_av=0.d0
  av_log=0.d0
  av_om_log=0.d0
  lam_over_nesting=0.d0
  
  rewind(ilambdaunit)    
  av_nesting=0.d0
  lamq_o_nesting_av=0.d0 
  do iqph=1,nq_int
     !
     !      first I look
     !
     
     call find_q_in_lambda_file(xq_int(1,iqph),sigma_,nsigma,nmodes,gamma_allen,gamma_se,&
          gamma_fermi,lambda,double_delta,dosef,efermi_calc,omega_ph,nlines,&
          ilambdaunit,lfound,lkp_sequential,6)
     
     
     if(.not.lfound) then 
	write(6,*) 'not all the q-points are in lambda file'
        write(6,*) 'As an example number ', iqph,' :'
        write(6,*)  (xq_int(j,iqph),j=1,3)
        write(6,*) 'is not included. I cannot continue'
        stop
     endif

     av_nesting=av_nesting+double_delta*wq_int(iqph)

     lamq_o_nesting=0.d0    
     do mu=1,nmodes
        if(omega_ph(mu).gt.omega_cut.and.omega_ph(mu).lt.omega_cut_high) then
           do isigma=1,nsigma
              gamma_factor(mu)=1000.d0/(pi*omega_ph(mu)*omega_ph(mu)*dosef(isigma))
              lambda_av(isigma)=lambda_av(isigma)+lambda(isigma,mu)*wq_int(iqph)
              lambda_om_av(isigma)=lambda_om_av(isigma)+& 
                   gamma_fermi(isigma,mu)*gamma_factor(mu)*wq_int(iqph)
              av_log(isigma)=av_log(isigma)+dlog(omega_ph(mu))* &
                   lambda(isigma,mu)*wq_int(iqph)
              av_om_log(isigma)=av_om_log(isigma)+dlog(omega_ph(mu))* &
                   gamma_fermi(isigma,mu)*gamma_factor(mu)*wq_int(iqph)
              nesting_factor=double_delta(isigma)/2.d0
             
              if(lambda(isigma,mu).gt.1.d-4.and.nesting_factor.gt.1.d-4) then 
                 lam_over_nesting(isigma)=lam_over_nesting(isigma)+&
                      0.5d0*lambda(isigma,mu)/nesting_factor*dosef(isigma)**2
                 if(isigma.eq.40) then
                      lamq_o_nesting=lamq_o_nesting+&
                     0.5d0*lambda(isigma,mu)/nesting_factor*dosef(isigma)**2
                 endif
              endif
              
!             if(isigma.eq.41.and.nesting_factor.gt.1.d-5) then
!                lamq_o_nesting=lamq_o_nesting+&
!                     0.5d0*lambda(isigma,mu)/nesting_factor*dosef(isigma)**2
!             elseif(isigma.eq.41.and.nesting_factor.lt.1.d-5) then
!                lamq_o_nesting=lamq_o_nesting+&
!                     0.5d0*lambda(isigma,mu)*dosef(isigma)**2/(1.d-5)
!             
!             endif
           enddo
        endif
     enddo


     lamq_o_nesting_av=lamq_o_nesting_av+lamq_o_nesting 
        


  enddo

  av_log=av_log/lambda_av 
  do isigma=1,nsigma
     av_log(isigma)=dexp(av_log(isigma))
  enddo
  
  av_om_log=av_om_log/lambda_om_av 
  do isigma=1,nsigma
     av_om_log(isigma)=dexp(av_om_log(isigma))
  enddo
  
  close(ilambdaunit)
  
  ilambdaunit=io_file_unit()
  open(unit=ilambdaunit,file=trim(adjustl(prefix))//'_average_lambda.d',status='unknown',form='formatted')
  rewind(ilambdaunit)
  !
  !     McMillan/Dynes formula
  !
  
  
  dmu=(mu_max-mu_min)/(n_mustar-1)
  if(nsigma.ne.1) then
     dsigma=(sigma_max-sigma_min)/(nsigma-1)
  else
     dsigma=0.d0
  endif
  
  do imu=1,n_mustar
     mustar=mu_min+(imu-1)*dmu
     
     write(ilambdaunit,'("# ")')
     write(ilambdaunit,'("# mustar= ",F12.8)'), mustar
     write(ilambdaunit,'("# number of q_points = ",1I8)'),nq_int
     write(ilambdaunit,&
          '("# sigma,lam_ad, lam_ad/nest*N^2(0), N(0), sqrt(nest), E_f,om_log,Tc(ad)")')
  !        '("# sigma,lam_ad,lam_na, lam_ad/nest*N^2(0), N(0), sqrt(nest), E_f,om_log,om_log_na,Tc(ad),Tc(na)")')
     write(ilambdaunit,&
          '("# --------------------------------------------------------------")')

     do isigma=1,nsigma
        
        degauss=sigma_min+(isigma-1)*dsigma
        
        mc_millan=av_log(isigma)/1.2d0* &
             dexp(-1.04d0*(1.d0+lambda_av(isigma))/&
             (lambda_av(isigma)-mustar*(1.d0+0.62*lambda_av(isigma))))
        
        mc_millan_na=av_om_log(isigma)/1.2d0* &
             dexp(-1.04d0*(1.d0+lambda_om_av(isigma))/&
             (lambda_om_av(isigma)-mustar*(1.d0+0.62*lambda_om_av(isigma))))
! NA VARIABLES: lambda_om_av(isigma),av_om_log(isigma),mc_millan_na
        if (((mc_millan_na*11605.d0/1000.d0).le.10000).and.((mc_millan*11605.d0/1000.d0).le.10000)) then
        write(ilambdaunit,'(11f15.8)') degauss,lambda_av(isigma),&
             lam_over_nesting(isigma), &
             dosef(isigma),sqrt(av_nesting(isigma)*0.5d0),efermi_calc(isigma),&
             av_log(isigma), mc_millan*11605.d0/1000.d0
  elseif (((mc_millan_na*11605.d0/1000.d0).gt.10000).and.((mc_millan*11605.d0/1000.d0).gt.10000)) then
        write(ilambdaunit,'(9f15.8,2A5)') degauss,lambda_av(isigma),&
             lam_over_nesting(isigma), &
             dosef(isigma),sqrt(av_nesting(isigma)*0.5d0),efermi_calc(isigma),&
             av_log(isigma), 'NaN'

     elseif (((mc_millan*11605.d0/1000.d0).gt.10000).and.(mc_millan_na*11605/1000.d0.le.10000)) then
         write(ilambdaunit,'(9f15.8,A5,f15.8)') degauss,lambda_av(isigma),&
             lam_over_nesting(isigma), &
             dosef(isigma),sqrt(av_nesting(isigma)*0.5d0),efermi_calc(isigma),&
             av_log(isigma),'NaN'
     elseif (((mc_millan*11605.d0/1000.d0).le.10000).and.(mc_millan_na*11605/1000.d0.gt.10000)) then
         write(ilambdaunit,'(10f15.8,A5)') degauss,lambda_av(isigma),&
             lam_over_nesting(isigma), &
             dosef(isigma),sqrt(av_nesting(isigma)*0.5d0),efermi_calc(isigma),&
             av_log(isigma),mc_millan*11605.d0/1000.d0
        end if
     enddo
     write(ilambdaunit,*)
  enddo
  
  close(ilambdaunit)
  
  deallocate(sigma_)
  deallocate(lambda_av,lambda_om_av,av_log,av_om_log)
  deallocate(lambda)
  deallocate(gamma_allen,gamma_fermi,gamma_se)
  deallocate(double_delta,dosef, efermi_calc)
  deallocate(omega_ph)
  deallocate(gamma_factor) 
  
  
end program average_lambda




subroutine read_q_points_av_lambda(celldm)
  use w90_constants, only : dp
  use w90_constants, only : twopi,bohr
  use utility,   only : utility_cart_to_frac
  use kq_points,     only : xq_int,nq_int,wq_int
  implicit none

  integer                :: k,n,i,j,start_k,nq1_int,nq2_int,nq3_int
  real(kind=dp)          :: xq_s(3),dummy,sh(3), celldm
  real(kind=dp)          :: real_lattice(3,3)
  real(kind=dp) ,allocatable::xq_int_(:,:)
  CHARACTER(len=20)      ::k_string

 !
 ! here I should read the lattice vectors
 ! 

        k_string=' '
        read(5,*) k_string
    if(trim(adjustl(k_string)).eq.'automatic'.or.trim(adjustl(k_string)).eq.'AUTOMATIC') then
      !        if(nproc.gt.1) then
      !           write(stdout,*) 'not implemented in parallel case !'
      !           call mpi_finalize(info)
      !        endif
      write(6,*) 'automatic generation q-points'
      read(5,*) nq1_int,nq2_int,nq3_int, sh(1),sh(2),sh(3)
      nq_int=nq1_int*nq2_int*nq3_int
      if((sh(1).lt.0.d0.or.sh(2).lt.0.d0.or.sh(3).lt.0.d0)) then
        write(6,*) 'please specify the q-points using the random using the CRYSTAL option'
        stop
      else
        sh=0.d0
      endif
      allocate(xq_int(3,nq_int))
      allocate(wq_int(nq_int))
      allocate(xq_int_(3,nq1_int*nq2_int*nq3_int))

      do i=0,nq1_int-1
        do j=0,nq2_int-1
          do k=0,nq3_int-1
            !  this is nothing but consecutive ordering
            n = k + j*nq3_int + i*nq2_int*nq3_int 
            !  xkg are the components of the complete grid in crystal axis
            if (n.gt.0) then
            xq_int_(1,n) = DBLE(i)/nq1_int  + sh(1)/2.0/nq1_int 
            xq_int_(2,n) = DBLE(j)/nq2_int  + sh(2)/2.0/nq2_int 
            xq_int_(3,n) = DBLE(k)/nq3_int  + sh(3)/2.0/nq3_int 
            end if
          end do
        end do
      end do
      nq_int= nq_int-1
      wq_int=1.0/DBLE(nq1_int*nq2_int*nq3_int)
      xq_int=xq_int_
      deallocate(xq_int_)

      elseif(trim(adjustl(k_string)).eq.'crystal'.or.trim(adjustl(k_string)).eq.'CRYSTAL') then
        read(5,*) nq_int
        start_k=2
        allocate(xq_int(3,nq_int))
        allocate(wq_int(nq_int))
        read(5,*) (xq_int(i,1),i=1,3),wq_int(1)
        if(dabs(xq_int(1,1)).lt.1.d-6.and. &        
        dabs(xq_int(2,1)).lt.1.d-6.and. &        
        dabs(xq_int(3,1)).lt.1.d-6) then
        nq_int= nq_int-1
        start_k = 1
        endif
        do k=start_k,nq_int
        read(5,*) (xq_int(i,k),i=1,3),wq_int(k)
        enddo
  elseif(trim(adjustl(k_string)).eq.'tpiba'.or. &
       trim(adjustl(k_string)).eq.'TPIBA') then
      read(5,*) (real_lattice(1,i), i=1,3)  
      read(5,*) (real_lattice(2,i), i=1,3)
      read(5,*) (real_lattice(3,i), i=1,3)     
     read(5,*) nq_int
     allocate(xq_int(3,nq_int))
     allocate(wq_int(nq_int))
     do k=1,nq_int
        read(5,*) (xq_int(i,k),i=1,3),wq_int(k)
     enddo
     xq_int=xq_int*twopi/celldm/bohr
     do n=1,nq_int
        call utility_cart_to_frac(xq_int(:,n),xq_s,real_lattice)
        xq_int(:,n)=xq_s(:)
     enddo
  endif

  return
end subroutine read_q_points_av_lambda
