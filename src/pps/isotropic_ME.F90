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
! Z is actually pn*z
!
Program isotropic_ME
  use w90_constants, only : dp, pi, twopi, cmplx_i, cmplx_1, cmplx_0
  use io_var, only : io_file_unit
  implicit none

  logical :: half_a2F, verbosity, diagonal_screening
  logical :: cut_low_E_modes

  integer :: iunit, ios
  integer ::  nom, nitermax
  integer :: nenergy     ! # energy points in a2F
  integer :: nkz        ! # number k_z slices
  !integer :: io_file_unit
  integer :: iter

  real(kind=dp) :: dos_ef_per_spin , pioverbeta
  real(kind=dp) :: theta, beta, mustarn
  real(kind=dp) :: alpha ! # mixing parameter
  real(kind=dp) :: Gap_init, mustar
  real(kind=dp) :: pn,pnp, threashold, e_cut, typical_freq

  real(kind=dp), allocatable :: energy(:), a2F(:), lambda(:,:)
  real(kind=dp), allocatable :: rerror(:,:) !convergence parameter
  real(kind=dp), allocatable :: imerror(:,:) !convergence parameter

  complex(kind=dp), allocatable :: sqrtfac
  complex(kind=dp), allocatable :: gap_old(:,:), gap_new(:,:)
  complex(kind=dp), allocatable :: Z_old(:,:), phi_old(:,:) 
  complex(kind=dp), allocatable :: Z_new(:,:), phi_new(:,:) 
  
  character(LEN=40) :: afname
  character(LEN=20) :: initialize
  character(LEN=40) :: prefix
! loops
  integer :: iom, jom, ikz, jkz,i

!  alpha, dos_ef_per_spin,&

  NAMELIST / input_me / nenergy, nom, nkz, &
       Theta, Gap_init,initialize, threashold, mustar,&
       prefix, afname, nitermax, half_a2f, verbosity, &
       diagonal_screening, cut_low_E_modes, &
       e_cut,  typical_Freq

!
! Defaults
! 

  nom=50
  nitermax=-100
  half_a2f=.false.
  verbosity=.false.
  diagonal_screening=.false.
  cut_low_e_modes=.false.
  typical_freq=-10.d0

!
! Read Input File
!

  ios=0
  READ( 5, input_me, ERR = 20, IOSTAT = ios )

20 continue

  if(ios.ne.0) then
     write(6,*) 'error in reading input',ios
     stop
  endif

  if(nitermax.le.0) nitermax=1000000

  theta=theta/11605*1000.0
  beta=1.d0/theta   ! beta in meV-1
  pioverbeta=pi/beta

  call write_summary(nom,nkz,theta, mustar, afname, half_a2F, Gap_init, initialize,pioverbeta,&
       threashold, diagonal_screening, cut_low_E_modes, e_cut)



!
! Allocate variables
!

  allocate(Z_old(-nom+1:nom,nkz),phi_old(-nom+1:nom,nkz))
  allocate(Z_new(-nom+1:nom,nkz),phi_new(-nom+1:nom,nkz))
  allocate(a2F(nenergy),energy(nenergy))
  allocate(lambda(-nom+1:nom,-nom+1:nom))
  allocate(gap_old(-nom+1:nom,nkz))
  allocate(gap_new(-nom+1:nom,nkz))
  allocate(rerror(-nom+1:nom,nkz))
  allocate(imerror(-nom+1:nom,nkz))

  call read_a2F(nenergy,energy,a2F,afname, half_a2F, cut_low_E_modes, e_cut, mustar, pioverbeta,&
     typical_freq,nom)

!  do i=1,nenergy
!     write(77,*) energy(i),a2F(i)
!  enddo

  iunit=io_file_unit()
  open(iunit,file=trim(adjustl(prefix))//'Z_and_phi.d',form='formatted')
  rewind(iunit)

  !
  ! divide a2F for the density of states per spin
  !

  !     here inizialize and z0 with their bare result:

  do iom=-nom+1,nom
     pn=pioverbeta*(2.d0*iom-1)
     z_old(iom,:)=pn*cmplx_1
     z_new(iom,:)=cmplx_0
     phi_old(iom,:)=cmplx_0
     phi_new(iom,:)=cmplx_0
  enddo

    

  ! here I inizialize the gap with a gaussian
  if(trim(adjustl(initialize)).eq.'step') then
     call init_gap_step(Gap_init,nom,nkz,phi_old)
  elseif(trim(adjustl(initialize)).eq.'random') then
     call init_gap_random(Gap_init,nom,nkz,phi_old)
  endif

!  do ikz=1,nkz
!     do iom=-nom+1,nom
!        pn=pioverbeta*(2.d0*iom-1)
!        write(77,*) pn,real(phi_old(iom,ikz)), aimag(phi_old(iom,ikz))
!     enddo
!  enddo
!  stop
  do ikz=1,nkz
     do iom=-nom+1,nom
        pn=pioverbeta*(2.d0*iom-1)
        gap_old(iom,ikz)=pn*phi_old(iom,ikz)/Z_old(iom,ikz)
!        write(77,*) pn, real(gap_old(iom,ikz)),aimag(gap_old(iom,ikz))&
!             , real(Z_old(iom,ikz)),aimag(Z_old(iom,ikz))
     enddo
  enddo
 

  !     start self consistent loop.

  iter=0

  rerror=1000.d0
  imerror=1000.d0

! call write_gap(nom,pioverbeta,gap_old(:,1),z_old(:,1),phi_old(:,1),88)

  call calculate_lambdaep(nenergy,energy,a2F,nom,pioverbeta,lambda,&
            cut_low_E_modes,e_cut)

  if(verbosity) then
     write(6,*) '====================================================================================================='
     write(6,*) '== frequency,  lambda integrals'
     do iom=-nom+1,nom
        pn=pioverbeta*(2.d0*iom-1)
        write(6,'(2f16.8)')  pn, lambda(1,iom)
     enddo
     write(6,*)
     write(6,*) '====================================================================================================='
  endif

  write(6,*)
  write(6,*)
  write(6,*) ' Iter, Re Gap(0), Im Gap(0), max error Re Gap, max error Im Gap, min error Re Gap, min error Im Gap '
  write(6,*) '====================================================================================================='

  if(diagonal_screening) then

     do while((maxval(rerror).gt.threashold.or.maxval(imerror).gt.threashold) &
          .and.iter.lt.nitermax)
        
        !
        ! Zn is catually ipn*Zn
        !
        iter=iter+1
        do iom=-nom+1,nom
           pn=pioverbeta*(2.d0*iom-1)
           !        do jom=-nom+1,nom
           !           pnp=pioverbeta*(2.d0*jom-1)
           !           write(77,*) pn-pnp,lambda(jom)
           !        enddo
           !        write(77,*)
           do ikz=1,nkz
              z_new(iom,ikz)=pn
              do jom=-nom+1,nom
                 pnp=pioverbeta*(2.d0*jom-1)
                 if(abs(pnp).gt.typical_freq) then 
                      mustarn=0.d0
                 else
                      mustarn=mustar
                 endif
                 do jkz=1,nkz
                    sqrtfac=1.d0/sqrt(Z_old(jom,jkz)*Z_old(jom,jkz)&
                         +phi_old(jom,jkz)*phi_old(jom,jkz))
                    
                    z_new(iom,ikz)=z_new(iom,ikz)-pioverbeta*&
                         (lambda(iom,jom)+mustarn)*Z_old(jom,jkz)*sqrtfac
                    
                    
                    phi_new(iom,ikz)=phi_new(iom,ikz)-pioverbeta*&
                         (lambda(iom,jom)+mustarn)*phi_old(jom,jkz)*sqrtfac
                    
                    
                 enddo
              enddo
           enddo
        enddo
        
        do ikz=1,nkz
           do iom=-nom+1,nom
              pn=pioverbeta*(2.d0*iom-1)
              gap_new(iom,ikz)=pn*phi_new(iom,ikz)/Z_new(iom,ikz)
           enddo
        enddo
        
        do ikz=1,nkz
           do iom=-nom+1,nom
              rerror(iom,ikz)=dabs(real(gap_old(iom,ikz)-real(gap_new(iom,ikz))))
              imerror(iom,ikz)=dabs(aimag(gap_old(iom,ikz)-aimag(gap_new(iom,ikz))))
           enddo
        enddo
        
        
        write(6,'(1i6,6f14.8)') iter,real(gap_new(1,1)),aimag(gap_new(1,1)),maxval(rerror),maxval(imerror),&
             minval(rerror),minval(imerror)
        
        
        
        !    write(88,*) 
        !    call write_gap(nom,pioverbeta,gap_new(:,1),z_new(:,1),phi_new(:,1),88)
        !
        ! update
        !
        
        phi_old=phi_new
        Z_old=Z_new
        gap_old=gap_new
        
        phi_new=cmplx_0
        Z_new=cmplx_0
        gap_new=cmplx_0
        
     enddo
     
  else

     do while((maxval(rerror).gt.threashold.or.maxval(imerror).gt.threashold) &
          .and.iter.lt.nitermax)
        
        !
        ! Zn is catually ipn*Zn
        !
        
        iter=iter+1
        do iom=-nom+1,nom
           pn=pioverbeta*(2.d0*iom-1)
           !        do jom=-nom+1,nom
           !           pnp=pioverbeta*(2.d0*jom-1)
           !           write(77,*) pn-pnp,lambda(jom)
           !        enddo
           !        write(77,*)
           do ikz=1,nkz
              z_new(iom,ikz)=pn
              do jom=-nom+1,nom
                 pnp=pioverbeta*(2.d0*jom-1)
                 if(abs(pnp).gt.typical_freq) then
                      mustarn=0.d0
                 else
                      mustarn=mustar
                 endif

                 do jkz=1,nkz
                    sqrtfac=1.d0/sqrt(Z_old(jom,jkz)*Z_old(jom,jkz)&
                         +phi_old(jom,jkz)*phi_old(jom,jkz))
                    
                    z_new(iom,ikz)=z_new(iom,ikz)-pioverbeta*&
                         lambda(iom,jom)*Z_old(jom,jkz)*sqrtfac
                    
                    
                    phi_new(iom,ikz)=phi_new(iom,ikz)-pioverbeta*&
                         (lambda(iom,jom)+mustarn)*phi_old(jom,jkz)*sqrtfac
                    
                    
                 enddo
              enddo
           enddo
        enddo
        
        do ikz=1,nkz
           do iom=-nom+1,nom
              pn=pioverbeta*(2.d0*iom-1)
              gap_new(iom,ikz)=pn*phi_new(iom,ikz)/Z_new(iom,ikz)
           enddo
        enddo
        
        do ikz=1,nkz
           do iom=-nom+1,nom
              rerror(iom,ikz)=dabs(real(gap_old(iom,ikz)-real(gap_new(iom,ikz))))
              imerror(iom,ikz)=dabs(aimag(gap_old(iom,ikz)-aimag(gap_new(iom,ikz))))
           enddo
        enddo
        
        
        write(6,'(1i6,6f14.8)') iter,real(gap_new(1,1)),aimag(gap_new(1,1)),maxval(rerror),maxval(imerror),&
             minval(rerror),minval(imerror)
        
        
        
        !    write(88,*) 
        !    call write_gap(nom,pioverbeta,gap_new(:,1),z_new(:,1),phi_new(:,1),88)
        !
        ! update
        !
        
        phi_old=phi_new
        Z_old=Z_new
        gap_old=gap_new
        
        phi_new=cmplx_0
        Z_new=cmplx_0
        gap_new=cmplx_0
        
     enddo

  endif



     write(6,*) '%%===============CONVERGED!!!!!!!===================='
     write(6,'(" FINALGAP   ",2f16.8)') real(gap_old(1,1)),&
     aimag(gap_old(1,1))
  write(6,*) '%%==================================================='
  write(iunit,'("#FINALGAP   ",2f16.8)') real(gap_old(1,1)),&
     aimag(gap_old(1,1))
  write(iunit,*)'#==================================================='


  do ikz=1,nkz
     write(iunit,*)
     call write_gap(nom,pioverbeta,gap_old(:,ikz),z_old(:,ikz),phi_old(:,ikz),iunit)
  enddo


  close(iunit)
  
  deallocate(rerror, imerror)

  deallocate(gap_old, gap_new)
  deallocate(lambda)
  deallocate(a2F, energy)
  deallocate(Z_old, phi_old)
  deallocate(Z_new, phi_new)


end Program isotropic_ME

subroutine read_a2F(nenergy,energy,a2F,afname, half_a2f, cut_low_E_modes, e_cut, mustar, pioverbeta,typical_freq,nom)
  use w90_constants, only : dp
  use io_var, only : io_file_unit
  implicit none
  logical:: half_a2f, cut_low_E_modes
  integer, INTENT(IN) :: nenergy, nom
  real(kind=dp) :: e_cut, mustar, pioverbeta
  real(kind=dp) :: energy(nenergy), a2F(nenergy)
  character(LEN=40) :: afname
  !integer :: io_file_unit
! internal
  integer :: ie, iunit, iom
  real(kind=dp) :: lambda, f_1,f_2, lambda_red, omega_log, typical_freq
  real(kind=dp) :: omega_log_red, Tc, Tc_red
  real(kind=dp) :: a2f_mom1, a2f_mom2, a2f_mom1_red, a2f_mom2_red
  real(kind=dp) :: bar_a2f_mom1, bar_a2f_mom2, bar_a2f_mom1_red, bar_a2f_mom2_red
  real(kind=dp) :: mustarn

  iunit=io_file_unit()
  open(iunit,file=trim(adjustl(afname)),form='formatted')
  do ie=1,nenergy
     read(iunit,*) energy(ie),a2F(ie)
  enddo

  close(iunit)

  if(half_a2F) then
     a2F=a2F/2.0
  endif

  !
  ! As a check I calculate the electron-phonon coupling
  !

  lambda=0.d0

  do ie=2,nenergy
     f_1=a2F(ie-1)/energy(ie-1)
     f_2=a2F(ie)/energy(ie)
     lambda=lambda+(f_1+f_2)*(energy(ie)-energy(ie-1))
  enddo

  !
  ! I calculate omega_log
  !

  omega_log=0.d0
  do ie=2,nenergy
     f_1=a2F(ie-1)/energy(ie-1)*log(energy(ie-1))
     f_2=a2F(ie-1)/energy(ie)*log(energy(ie))
     omega_log=omega_log+(f_1+f_2)*(energy(ie)-energy(ie-1))
  enddo
  omega_log=omega_log/lambda
  omega_log=exp(omega_log)

  Tc=omega_log/1.2d0*  &
       dexp(-1.04d0*(1.d0+lambda)/&
       (lambda-mustar*(1.d0+0.62*lambda)))/1000.0*11605


  !
  ! I calculate the first momentum of alpha2F
  !

  a2f_mom1=0.d0

  do ie=2,nenergy
     f_1=a2F(ie-1)
     f_2=a2F(ie)
     a2f_mom1=a2f_mom1+(f_1+f_2)*(energy(ie)-energy(ie-1))
  enddo

  bar_a2f_mom1=a2f_mom1

  !
  ! I calculate the second momentum of alpha2F
  !

  a2f_mom2=0.d0

  do ie=2,nenergy
     f_1=a2F(ie-1)*energy(ie-1)
     f_2=a2F(ie)*energy(ie)
     a2f_mom2=a2f_mom2+(f_1+f_2)*(energy(ie)-energy(ie-1))
  enddo

  bar_a2f_mom2=sqrt(a2f_mom2)


  if(cut_low_E_modes) then
    lambda_red=0.d0
    do ie=2,nenergy
       if(energy(ie-1).gt.e_cut) then
         f_1=a2F(ie-1)/energy(ie-1)
         f_2=a2F(ie)/energy(ie)
         lambda_red=lambda_red+(f_1+f_2)*(energy(ie)-energy(ie-1))
       endif
    enddo

    omega_log_red=0.d0
    do ie=2,nenergy
       if(energy(ie-1).gt.e_cut) then
          f_1=a2F(ie-1)/energy(ie-1)*log(energy(ie-1))
          f_2=a2F(ie-1)/energy(ie)*log(energy(ie))
          omega_log_red=omega_log_red+(f_1+f_2)*(energy(ie)-energy(ie-1))
       endif
    enddo
    omega_log_red=omega_log_red/lambda_red
    omega_log_red=exp(omega_log_red)

    Tc_red=omega_log_red/1.2d0*  &
       dexp(-1.04d0*(1.d0+lambda_red)/&
       (lambda_red-mustar*(1.d0+0.62*lambda_red)))/1000.0*11605

    !
    ! I calculate the first momentum of alpha2F
    !
    
    a2f_mom1_red=0.d0

    do ie=2,nenergy
       f_1=a2F(ie-1)
       f_2=a2F(ie)
       a2f_mom1_red=a2f_mom1_red+(f_1+f_2)*(energy(ie)-energy(ie-1))
    enddo
    
    bar_a2f_mom1_red=a2f_mom1_red

    !
    ! I calculate the second momentum of alpha2F
    !
    
    a2f_mom2_red=0.d0

    do ie=2,nenergy
       f_1=a2F(ie-1)*energy(ie-1)
       f_2=a2F(ie)*energy(ie)
       a2f_mom2_red=a2f_mom2_red+(f_1+f_2)*(energy(ie)-energy(ie-1))
    enddo

    bar_a2f_mom2_red=sqrt(a2f_mom2_red)

    
 endif

 !

 write(6,'("=        The average electron-phonon coupling is lambda=",1F12.8)')lambda
 write(6,'("=        Logarithmic average of phonon frequencies is  =",1F12.8," (meV)")')omega_log
 write(6,'("=        McMillan-Dynes critical temperature is  =",1F12.8," K")')Tc
 write(6,'("=        The first momentum of a2F is =",1F18.12)') a2f_mom1
 write(6,'("=        The second momentum of a2F is =",1F18.12)') a2f_mom2
 write(6,'("=        The square root of the second momentum of a2F is =",1F18.12)') bar_a2f_mom2
 write(6,'("=        The Allen-Dynes lower rimit for matsubara frequencies is =",1F18.12)') 8*bar_a2f_mom2

 if(typical_freq.lt.0.d0.and..not.cut_low_E_modes)  typical_freq=8*bar_a2f_mom2 
 
 if(cut_low_E_modes) then
    write(6,'("=        Eliminating low energy modes from ",1F12.8," (meV) lambda=",1F12.8)')&
         e_cut, lambda_red
    write(6,'("=        Logarithmic average of phonon frequencies without low E is  =",1F12.8, " (meV)")')omega_log_red
    write(6,'("=        McMillan-Dynes critical temperature without low E modes is  =",1F12.8, " K")')Tc_red
    write(6,'("=        The first momentum of a2F is =",1F12.8)') a2f_mom1_red
    write(6,'("=        The second momentum of a2F is =",1F12.8)') a2f_mom2_red
    write(6,'("=        The square root of the second momentum of a2F is =",1F12.8)') bar_a2f_mom2_red
    write(6,'("=        The Allen-Dynes lower rimit for matsubara frequencies is =",1F12.8)') 8*bar_a2f_mom2_red

   if(typical_freq.lt.0.d0) typical_freq=8*bar_a2f_mom2_red 
 endif

 
 write(6,'("========================================================================")')
 write(6,*)

 !
 ! Refefine mustar
 !

! write(6,*) bar_a2f_mom2_red, pioverbeta
 
! do ie=1,100000
!    write(6,*) 1.d0/(1.d0/mustar+ log(bar_a2f_mom2_red/ (pioverbeta*(2*ie-1.d0))))
! enddo


! stop

 if(cut_low_e_modes) then
    do iom=-nom+1, nom
      mustarn=1.d0/(1.d0/mustar+ log(bar_a2f_mom2_red/ (pioverbeta*(2*nom-1.d0))))
    enddo
 else
    do iom=-nom+1, nom
      mustarn=1.d0/(1.d0/mustar+ log(bar_a2f_mom2/ (pioverbeta*(2*nom-1.d0))))
    enddo
 endif

 write(6,'("= mu* not rescaled from ",1F12.8, " to ",1F12.8 )') mustar, mustarn

!mustar=mustarn
 write(6,*)
 write(6,'("========================================================================")')
end subroutine read_a2F

subroutine init_gap_step(Gap_init,nom,nkz,phiold)
  use w90_constants, only : dp, pi, cmplx_0, cmplx_1
  use io_var, only : io_file_unit
  implicit none
  real(kind=dp) :: gap_init
  complex(kind=dp) :: phiold(-nom+1:nom,nkz)
  integer :: iom, jom,nom, nkz, ikz
  
  phiold=cmplx_0

! do iom=1,nom/2
  do iom=1,nom
     do ikz=1,nkz
        phiold(iom,ikz)=Gap_init*cmplx_1
     enddo
  enddo
  
  do iom=1,nom
     jom=1-iom
     phiold(jom,:)=phiold(iom,:)
  enddo
    
end subroutine init_gap_step

subroutine init_gap_random(Gap_init,nom,nkz,phiold)
  use w90_constants, only : dp, pi, cmplx_0, cmplx_1
  use io_var, only : io_file_unit
  implicit none
  real(kind=dp) :: gap_init
  complex(kind=dp) :: phiold(-nom+1:nom,nkz)
  real(kind=dp), allocatable :: a(:),b(:)
  integer :: iom, jom,nom, nkz, ikz
  
  phiold=cmplx_0

  allocate(a(nom),b(nom))

  call random_seed()

  call random_number(a)
  call random_number(b)

  a=a*gap_init
  b=b*gap_init

! do iom=1,nom/2
  do iom=1,nom
     do ikz=1,nkz
        phiold(iom,ikz)=cmplx(a(iom),b(iom))
     enddo
  enddo
  
  do iom=1,nom
     jom=1-iom
     phiold(jom,:)=phiold(iom,:)
  enddo
   

  deallocate(a,b)
 
end subroutine init_gap_random



subroutine calculate_lambdaep(nenergy, energy, a2F, nom, &
      pioverbeta, lambda, cut_low_e_modes, e_cut)
  use w90_constants, only : dp
  use io_var, only : io_file_unit
  implicit none
  logical :: cut_low_e_modes
  integer :: nenergy, nom
  real(kind=dp) :: pioverbeta, e_cut
  real(kind=dp) :: energy(nenergy), a2F(nenergy)
  real(kind=dp) :: lambda(-nom+1:nom,-nom+1:nom)
! internal
  integer :: iom, jom,ie, ie_start
  real(kind=dp) :: pnp, f_1, f_2, pn

!
! Integrale con regola dei trapezi: deltaE*(f_1+f_2)/2
! ecco perchè manca un 2 nella definizione di a2F
!


  lambda=0.d0


  if(.not.cut_low_e_modes) e_cut=-10000.0
     
  do iom=-nom+1,nom
     pn=pioverbeta*(2.d0*iom-1)
     do jom=-nom+1,nom
       pnp=pioverbeta*(2.d0*jom-1)
       do ie=2,nenergy
          if(energy(ie-1).gt.e_cut) then
             f_1=energy(ie-1)*a2F(ie-1)/&
                  ( (pn-pnp)*(pn-pnp) + energy(ie-1)*energy(ie-1) )
             f_2=energy(ie)*a2F(ie)/&
                  ( (pn-pnp)*(pn-pnp) + energy(ie)*energy(ie) )

             lambda(iom,jom)=lambda(iom,jom)+(f_1+f_2)*(energy(ie)-energy(ie-1))
          endif
       enddo
    enddo
  enddo

  lambda=-lambda


end subroutine calculate_lambdaep

subroutine write_gap(nom,pioverbeta,gap,z,phi,iunit)
  use w90_constants, only : dp
  implicit none
  integer :: iunit, nom
  complex(kind=dp) :: z(-nom+1:nom), gap(-nom+1:nom), phi(-nom+1:nom)
  integer :: iom
  real(kind=dp) :: pioverbeta,pn

  do iom=-nom+1,nom
    pn=pioverbeta*(2.d0*iom-1)
    write(iunit,'(7F16.8)') pn,real(gap(iom)), aimag(gap(iom)),&
       real(phi(iom)), aimag(phi(iom)),&
       real(z(iom)),aimag(z(iom))

  enddo


end subroutine write_gap


subroutine write_summary(nom,nkz,theta, mustar, afname, half_a2F, Gap_init, initialize, pioverbeta,&
  threashold, diagonal_screening, cut_low_E_modes, e_cut)
  use w90_constants, only : dp
  implicit none
  logical :: half_a2F,diagonal_screening, cut_low_e_modes
  integer :: nom, nkz
  real(kind=dp) :: theta, mustar, Gap_init, pioverbeta, threashold, e_cut
  character(LEN=40) :: afname
  character(LEN=20) :: initialize
  
  
  write(6,'("========================================================================")')
  write(6,'("=        Temperature=",1f16.8," meV =",1f16.8," K")') theta, theta/1000.0*11605
  write(6,'("=        mustar=",1f16.8)') mustar
  write(6,'("=        Number of Matsubara frequencies =",1i10)') nom
  write(6,'("=        Smallest Matsubara frequencies =",1f16.8," meV")') pioverbeta
  write(6,'("=        Largest Matsubara frequencies =",1f16.8, "meV")') pioverbeta*(2*nom-1.d0)
  if(nkz.ne.1) then
     write(6,'("=        Number of k_z slices=",1i10)') nkz
  endif
  write(6,'("=        Reading a2F from file ",1a20)') afname
  if(half_a2F)   write(6,'("=        a2F is divided by a factor of two ")') 
  write(6,'("=        Initial gap kind= ",1a20)') initialize
  write(6,'("=        Initial gap size =",1f16.8," (meV)")') gap_init
  write(6,'("=        Threashold for gap convergence (meV) =",1f16.8)') threashold
  if(diagonal_screening) then
	write(6,'("=        mu* included also in normal state Green function")')
  else
	write(6,'("=        mu* included only in anomalous Green function")')
  endif

  if(cut_low_e_modes) then
        write(6,'("=        cutting low energy modes in a2F at ",1f16.8)') e_cut
  endif

end subroutine write_summary
  
