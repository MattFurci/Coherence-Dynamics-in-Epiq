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
  use w90_constants, only :dp,ryd2eV,pi, bohr, twopi
  use utility, only : utility_frac_to_cart, utility_recip_lattice
  use kq_points,     only : xq_int,nq_int,wq_int
  use io_var, only : io_file_unit
  implicit none
  !
  !  real lattice as in wannier and in angstrom
  !  
  !
  ! input variables
  !
  integer                       :: nsigma
  real(kind=dp)                 :: sigma_min, sigma_max 
  real(kind=dp)                 :: chosen_sigma, omega_cut,omega_cut_high 
  real(kind=dp)                 :: celldm1
  CHARACTER(len=20)             :: prefix
  
  !
  ! logical
  !
  !
  
  logical                       :: lfound, lkp_sequential
  !
  ! integer variables
  !
  integer                       :: ios, ilambdaunit, iwriteunit,nlines
  integer                       :: iqs,i, mu, iqph, isigma,j, imu
  integer                       :: nmodes,ichosensigma,n
  
  !
  ! real variables
  !
  
  real(kind=dp)                 :: dmu,mc_millan,mustar,mc_millan_na,lam_partial
  real(kind=dp)                 :: dummy,  conv_factor_lw, degauss, dsigma,qdist
  real(kind=dp)                 :: nesting_factor, volume
  real(kind=dp)                 :: real_lattice(3,3),recip_lat(3,3)
  real(kind=dp), allocatable    :: sigma_(:), xq_tpiba(:,:)
  real(kind=dp), allocatable    :: lambda(:,:)
  real(kind=dp), allocatable    :: gamma_allen(:,:), gamma_fermi(:,:),gamma_se(:,:)
  real(kind=dp), allocatable    :: double_delta(:),dosef(:),efermi_calc(:)
  real(kind=dp), allocatable    :: omega_ph(:), gamma_factor(:)
  
  
  
  !
  ! real variables
  !
  
  character(len=256)                 :: kline
  
  namelist / input_lambda / prefix, sigma_min, sigma_max, nsigma, &
       celldm1,  lkp_sequential, omega_cut, chosen_sigma, &
       omega_cut_high
  
  !
  ! Namelist defaults
  !
  real_lattice(:,:)=0d0
  real_lattice(1,1)=1d0
  real_lattice(2,2)=1d0
  real_lattice(3,3)=1d0
  prefix=' '
  lkp_sequential=.false.
  celldm1=1.d0
  chosen_sigma=0.01
  sigma_min=-5.d0
  sigma_max=-5.d0
  nsigma=-1
  omega_cut=-10.0 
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
  
  call read_q_points_av_lambda_real_latt(celldm1,real_lattice)
 
  call utility_recip_lattice (real_lattice,recip_lat,volume)

  allocate(xq_tpiba(3,nq_int))

  do n=1, nq_int
    call utility_frac_to_cart(xq_int(:,n),xq_tpiba(:,n),recip_lat)
  enddo

  xq_tpiba=xq_tpiba/(twopi/celldm1/bohr)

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

  iwriteunit=io_file_unit()
  open(unit=iwriteunit,file=trim(adjustl(prefix))//'_lw_path.d',status='unknown',form='formatted')
  rewind(iwriteunit)
  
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
     if(kline(1:15)==' #  mode number') then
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
  allocate(lambda(nsigma,nmodes))
  allocate(gamma_allen(nsigma,nmodes),gamma_fermi(nsigma,nmodes),gamma_se(nsigma,nmodes))
  allocate(double_delta(nsigma),dosef(nsigma),efermi_calc(nsigma))     
  allocate(omega_ph(nmodes))
  
  rewind(ilambdaunit)    

  qdist=0.d0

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

     chosen_sigma=chosen_sigma*Ryd2eV
     if(iqph.eq.1) then
       ichosensigma=0
       do isigma=1,nsigma
         if(dabs(chosen_sigma-sigma_(isigma)).lt.1.d-4) then
           ichosensigma=isigma
           exit
         endif
       enddo
       if( ichosensigma.eq.0 ) then
         write(6,*) 'Value of sigma=',chosen_sigma,'  not included in lambda file'
         do isigma=1,nsigma
            write(6,'(f14.8)') sigma_(isigma)
         enddo
         stop
       else
         write(6,*) 'chosen_sigma= ', sigma_(ichosensigma)
       endif
       write(iwriteunit,*) '# '
       write(iwriteunit,*) '# linewidth over a path'
       write(iwriteunit,*) '# sigma=',sigma_(ichosensigma)
       write(iwriteunit,*) '# '
       write(iwriteunit,*) '# q_dist, omega, gamma_allen, lambda, double_delta'
       write(iwriteunit,*) '# '
     endif

     if(iqph.eq.1) then
         qdist=sqrt(xq_tpiba(1,iqph)**2+xq_tpiba(2,iqph)**2+xq_tpiba(3,iqph)**2)
     else
         qdist=qdist+sqrt((xq_tpiba(1,iqph)-xq_tpiba(1,iqph-1))**2+ &
           & (xq_tpiba(2,iqph)-xq_tpiba(2,iqph-1))**2+&
           & (xq_tpiba(3,iqph)-xq_tpiba(3,iqph-1))**2)
     endif

     do mu=1,nmodes
        if(omega_ph(mu).gt.omega_cut.and.omega_ph(mu).lt.omega_cut_high) then
        write(iwriteunit,'(5f16.8)' ) qdist, omega_ph(mu),gamma_allen(ichosensigma,mu), &
                   lambda(ichosensigma,mu),double_delta(ichosensigma)

        endif
     enddo


        


  enddo

  
  close(ilambdaunit)
  close(iwriteunit)
  
  
  deallocate(sigma_)
  deallocate(lambda)
  deallocate(gamma_allen,gamma_fermi,gamma_se)
  deallocate(double_delta,dosef, efermi_calc)
  deallocate(omega_ph)
  
  
end program average_lambda




subroutine read_q_points_av_lambda_real_latt(celldm,real_lattice)
  use w90_constants, only : dp
  use w90_constants, only : twopi,bohr
  use utility,   only : utility_cart_to_frac
  use kq_points,     only : xq_int,nq_int,wq_int
  implicit none

  integer                :: k,n,i,j
  real(kind=dp)          :: xq_s(3),dummy,sh(3), celldm
  real(kind=dp)          :: real_lattice(3,3)
  CHARACTER(len=20)      ::k_string

 !
 ! here I should read the lattice vectors
 ! 

    read(5,*) (real_lattice(1,i), i=1,3)  
    read(5,*) (real_lattice(2,i), i=1,3)
    read(5,*) (real_lattice(3,i), i=1,3)     
  k_string=' '
  read(5,*) k_string

  if(trim(adjustl(k_string)).eq.'crystal'.or.trim(adjustl(k_string)).eq.'CRYSTAL') then
          read(5,*) nq_int
     allocate(xq_int(3,nq_int))
     
     allocate(wq_int(nq_int))
     do k=1,nq_int
        read(5,*) (xq_int(i,k),i=1,3),wq_int(k)
     enddo
  elseif(trim(adjustl(k_string)).eq.'tpiba'.or. &
       trim(adjustl(k_string)).eq.'TPIBA') then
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
end subroutine read_q_points_av_lambda_real_latt
