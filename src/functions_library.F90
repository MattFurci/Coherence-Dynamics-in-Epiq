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


! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
! %%%%%%%  BELOW HERE ONLY FUNCTIONS  %%%%%%%%%%%%%%%
! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

!This module contains code adapted from PWSCF and CP groups
!
!
!-----------------------------------------------------------------------
function bose_occupation (e,T)
  !-----------------------------------------------------------------------
!  USE kinds
  USE w90_constants, only : dp,pi
  implicit none
  real(kind=dp) :: bose_occupation, e,T,x
  ! output: the value of the function
  ! input: the point where to compute the function

  x = e/T

  if (x.gt.36.0) then
    ! in order to avoid problems for large values of x in the e
    bose_occupation = 0.d0
  elseif (x.lt.-36.0) then
    bose_occupation = -1.d0
  else
    bose_occupation = 1.0d0 / (exp ( x) - 1.0)
  endif

end function bose_occupation

!-----------------------------------------------------------------------
function w0gauss (x, n)
  !-----------------------------------------------------------------------
  !
  !     the derivative of wgauss:  an approximation to the delta function
  !
  ! --> (n>=0) : derivative of the corresponding Methfessel-Paxton wgauss
  !
  ! --> (n=-1 ): derivative of cold smearing:
  !              1/sqrt(pi)*exp(-(x-1/sqrt(2))**2)*(2-sqrt(2)*x)
  !
  ! --> (n=-66 ): Lorentzian
  !              1.0d0 / (1.0 +  x*x ) / pi
  !
  ! --> (n=-99): derivative of Fermi-Dirac function: 0.5/(1.0+cosh(x))
  !
!  USE kinds
  USE w90_constants, only : dp,pi
  implicit none
  real(kind=dp) :: w0gauss, x
  ! output: the value of the function
  ! input: the point where to compute the function

  integer :: n
  ! input: the order of the smearing function
  !
  !    here the local variables
  !
  real(kind=dp) :: a, arg, hp, hd
  ! the coefficients a_n
  ! the argument of the exponential
  ! the hermite function
  ! the hermite function
  ! pi

  integer :: i, ni
  ! counter on n values
  ! counter on 2n values

  ! Fermi-Dirac smearing
  if (n.eq. - 99) then
     if (abs (x) .le.36.0) then
        w0gauss = 1.0d0 / (2.0 + exp ( - x) + exp ( + x) )
        ! in order to avoid problems for large values of x in the e
     else
        w0gauss = 0.d0
     endif
     return

  endif
  ! Lorentzian smearing
  if (n.eq. - 66) then
    ! in order to avoid problems for large values of x in the e
     if (abs (x) .le.1e6) then
        w0gauss = 1.0d0 / (1.0 +  x* x ) / pi
     else
        w0gauss = 0.d0
     endif
     return

  endif
  ! cold smearing  (Marzari-Vanderbilt)
  if (n.eq. - 1) then
     arg = min (200.d0, (x - 1.0d0 / sqrt (2.0d0) ) **2)
     w0gauss = 1.0d0 / sqrt (pi) * exp ( - arg) * (2.0d0 - sqrt ( &
          2.0d0) * x)
     return

  endif
  ! Methfessel-Paxton
  arg = min (200.d0, x**2)
  w0gauss = exp ( - arg) / sqrt (pi)
  if (n.eq.0) return
  hd = 0.0d0
  hp = exp ( - arg)
  ni = 0
  a = 1.0 / sqrt (pi)
  do i = 1, n
     hd = 2.0d0 * x * hp - 2.0d0 * DBLE (ni) * hd
     ni = ni + 1
     a = - a / (DBLE (i) * 4.0d0)
     hp = 2.0d0 * x * hd-2.0d0 * DBLE (ni) * hp
     ni = ni + 1
     w0gauss = w0gauss + a * hp
  enddo
  return
end function w0gauss

!
!
!-----------------------------------------------------------------------
function wgauss (x, n)
  !-----------------------------------------------------------------------
  !
  !     this function computes the approximate theta function for the
  !     given order n, at the point x.
  !
  ! --> (n>=0) : Methfessel-Paxton case. See PRB 40, 3616 (1989).
  !
  ! --> (n=-1 ): Cold smearing (Marzari-Vanderbilt). See PRL 82, 3296 (1999)
  !       1/2*erf(x-1/sqrt(2)) + 1/sqrt(2*pi)*exp(-(x-1/sqrt(2))**2) + 1/2
  !
  ! --> (n=-99): Fermi-Dirac case: 1.0/(1.0+exp(-x)).
  !
!  USE kinds
  USE w90_constants, only : dp
  implicit none
  real(kind=dp) :: wgauss, x
  ! output: the value of the function
  ! input: the argument of the function
  integer :: n
  ! input: the order of the function
  !
  !    the local variables
  !

  real(kind=dp) :: a, hp, arg, maxarg, hd, pi, gauss_freq, erf, xp
  ! the coefficient a_n
  ! the hermitean function
  ! the argument of the exponential
  ! maximum value for the argument of the exponen
  ! the hermitean function
  ! pi
  ! the freq function
  ! the erf function
  ! auxiliary variable (cold smearing)
  integer :: i, ni
  ! counter on the n indices
  ! counter on 2n
  external gauss_freq, erf

  parameter (maxarg = 200.d0)

  pi = 3.14159265358979d0
  ! Fermi-Dirac smearing
  if (n.eq. - 99) then
     if (x.lt. - maxarg) then
        wgauss = 0.d0
     elseif (x.gt.maxarg) then
        wgauss = 1.d0
     else
        wgauss = 1.0d0 / (1.0 + exp ( - x) )
     endif
     return

  endif
  ! Cold smearing
  if (n.eq. - 1) then
     xp = x - 1.0d0 / sqrt (2.0d0)
     arg = min (maxarg, xp**2)
     wgauss = 0.5d0 * erf (xp) + 1.0d0 / sqrt (2.0d0 * pi) * exp ( - &
          arg) + 0.5d0
     return

  endif
  ! Methfessel-Paxton
  wgauss = gauss_freq (x * sqrt (2.0d0) )
  if (n.eq.0) return
  hd = 0.d0
  arg = min (maxarg, x**2)
  hp = exp ( - arg)
  ni = 0
  a = 1.d0 / sqrt (pi)
  do i = 1, n
     hd = 2.0d0 * x * hp - 2.0d0 * DBLE (ni) * hd
     ni = ni + 1
     a = - a / (DBLE (i) * 4.0d0)
     wgauss = wgauss - a * hd
     hp = 2.0d0 * x * hd-2.0d0 * DBLE (ni) * hp
     ni = ni + 1
  enddo
  return
end function wgauss

!
!
!---------------------------------------------------------------------
real(8) function erf (x)  
  !---------------------------------------------------------------------
  !
  !     Error function - computed from the rational approximations of
  !     W. J. Cody, Math. Comp. 22 (1969), pages 631-637.
  !
  !     for abs(x) le 0.47 erf is calculated directly
  !     for abs(x) gt 0.47 erf is calculated via erf(x)=1-erfc(x)
  !
  implicit none  
  real(8) :: x, x2, p1 (4), q1 (4)
  real(8), external :: erfc  
  data p1 / 2.42667955230532d2, 2.19792616182942d1, &
       6.99638348861914d0, -3.56098437018154d-2 /
  data q1 / 2.15058875869861d2, 9.11649054045149d1, &
       1.50827976304078d1, 1.00000000000000d0 /
  !
  if (abs (x) .gt.6.d0) then  
     !
     !  erf(6)=1-10^(-17) cannot be distinguished from 1 with 16-byte words
     !
     erf = sign (1.d0, x)  
  else  
     if (abs (x) .le.0.47d0) then  
        x2 = x**2  
        erf = x * (p1 (1) + x2 * (p1 (2) + x2 * (p1 (3) + x2 * p1 ( &
             4) ) ) ) / (q1 (1) + x2 * (q1 (2) + x2 * (q1 (3) + x2 * q1 ( &
             4) ) ) )
     else  
        erf = 1.d0 - erfc (x)  
     endif
  endif
  !
  return  
end function erf
!
!---------------------------------------------------------------------
real(8) function erfc (x)  
  !---------------------------------------------------------------------
  !
  !     erfc(x) = 1-erf(x)  - See comments in erf
  !
  implicit none  
  real(8) :: x, ax, x2, xm2, p2 (8), q2 (8), p3 (5), q3 (5), pim1
  real(8), external :: erf  
  data p2 / 3.00459261020162d2, 4.51918953711873d2, &
       3.39320816734344d2, 1.52989285046940d2, 4.31622272220567d1, &
       7.21175825088309d0, 5.64195517478974d-1, -1.36864857382717d-7 /
  data q2 / 3.00459260956983d2, 7.90950925327898d2, &
       9.31354094850610d2, 6.38980264465631d2, 2.77585444743988d2, &
       7.70001529352295d1, 1.27827273196294d1, 1.00000000000000d0 /
  data p3 / -2.99610707703542d-3, -4.94730910623251d-2, &
       -2.26956593539687d-1, -2.78661308609648d-1, -2.23192459734185d-2 &
       /
  data q3 / 1.06209230528468d-2, 1.91308926107830d-1, &
       1.05167510706793d0, 1.98733201817135d0, 1.00000000000000d0 /

  data pim1 / 0.564189583547756d0 /  
  !        ( pim1= sqrt(1/pi) )
  ax = abs (x)  
  if (ax.gt.26.d0) then  
     !
     !  erfc(26.0)=10^(-296); erfc( 9.0)=10^(-37);
     !
     erfc = 0.d0  
  elseif (ax.gt.4.d0) then  
     x2 = x**2  
     xm2 = (1.d0 / ax) **2  
     erfc = (1.d0 / ax) * exp ( - x2) * (pim1 + xm2 * (p3 (1) &
          + xm2 * (p3 (2) + xm2 * (p3 (3) + xm2 * (p3 (4) + xm2 * p3 (5) &
          ) ) ) ) / (q3 (1) + xm2 * (q3 (2) + xm2 * (q3 (3) + xm2 * &
          (q3 (4) + xm2 * q3 (5) ) ) ) ) )
  elseif (ax.gt.0.47d0) then  
     x2 = x**2  
     erfc = exp ( - x2) * (p2 (1) + ax * (p2 (2) + ax * (p2 (3) &
          + ax * (p2 (4) + ax * (p2 (5) + ax * (p2 (6) + ax * (p2 (7) &
          + ax * p2 (8) ) ) ) ) ) ) ) / (q2 (1) + ax * (q2 (2) + ax * &
          (q2 (3) + ax * (q2 (4) + ax * (q2 (5) + ax * (q2 (6) + ax * &
          (q2 (7) + ax * q2 (8) ) ) ) ) ) ) )
  else  
     erfc = 1.d0 - erf (ax)  
  endif
  !
  ! erf(-x)=-erf(x)  =>  erfc(-x) = 2-erfc(x)
  !
  if (x.lt.0.d0) erfc = 2.d0 - erfc  
  !
  return  
end function erfc
!
!---------------------------------------------------------------------
real(8) function gauss_freq (x)
  !---------------------------------------------------------------------
  !
  !     gauss_freq(x) = (1+erf(x/sqrt(2)))/2 = erfc(-x/sqrt(2))/2
  !             - See comments in erf
  !
  real(8) :: x
  real(8), parameter :: c =  0.707106781186548d0
  !        ( c= sqrt(1/2) )
  real(8), external :: erfc
  !
  gauss_freq = 0.5d0 * erfc ( - x * c)
  !
  return
end function gauss_freq


!
!
!--------------------------------------------------------------------
FUNCTION efermig_monospin (et, nbnd, nks,wks, nelec, Degauss, Ngauss, noncolin)
  !--------------------------------------------------------------------
  !
  !     Finds the Fermi energy - Gaussian Broadening
  !     (see Methfessel and Paxton, PRB 40, 3616 (1989 )
  !
  use w90_constants, only : dp,ryd2ev
  use io_var,only: error,err_str,warning
  implicit none
  !  I/O variables
  integer, intent(in) :: nks, nbnd, Ngauss
!, is, isk(nks)
  real(DP) ::wks(nks)
  real(DP), intent(in) :: et (nbnd, nks), Degauss, nelec
  real(DP) :: efermig_monospin
  !
  real(DP), parameter :: eps= 1.0d-10
  integer, parameter :: maxiter = 300
  ! internal variables
  real(DP) :: Ef, Eup, Elw, sumkup, sumklw, sumkmid
  real(DP), external::  sumkg_monospin
  integer :: i, kpoint
  !
  logical :: noncolin
  !
  !
  !      find bounds for the Fermi energy. Very safe choice!
  !
  Elw = et (1, 1)
  Eup = et (nbnd, 1)
  do kpoint = 2, nks
     Elw = min (Elw, et (1, kpoint) )
     Eup = max (Eup, et (nbnd, kpoint) )
  enddo
  Eup = Eup + 2 * Degauss
  Elw = Elw - 2 * Degauss

  !
  !      Bisection method
  !
  sumkup = sumkg_monospin (et, nbnd, nks,wks,  Degauss, Ngauss, Eup, noncolin)
  sumklw = sumkg_monospin (et, nbnd, nks,wks,  Degauss, Ngauss, Elw, noncolin)

  if ( (sumkup - nelec) < -eps ) then
    write(err_str,*)'Nelec computed for max band energy is not high enough for Nelec_try',sumkup,nelec
    call error('efermig',trim(err_str),1)
  endif
  if (  (sumklw - nelec) > eps ) then
    write(err_str,*)'Nelec computed for min band energy is  higher than Nelec_try',sumklw,nelec
    call warning('efermig',trim(err_str),1)
    efermig_monospin = Elw
    return
  endif
  

  do i = 1, maxiter
     Ef = (Eup + Elw) / 2.d0
     sumkmid = sumkg_monospin (et, nbnd, nks,wks,  Degauss, Ngauss, Ef, noncolin)
     if (abs (sumkmid-nelec) < eps) then
        efermig_monospin = Ef
        return
     elseif ( (sumkmid-nelec) < -eps) then
        Elw = Ef
     else
        Eup = Ef
     endif
  enddo
  
  WRITE( 6, '(5x,"Warning: too many iterations in bisection"/ &
       &      5x,"Ef = ",e10.2," sumk = ",e10.2," electrons")' ) &
       Ef * ryd2ev, sumkmid
  !
  efermig_monospin = Ef
  return
end FUNCTION efermig_monospin

!
!
!-----------------------------------------------------------------------
function sumkg_monospin (et, nbnd, nks,wk_, degauss, ngauss, e, noncolin)
  !-----------------------------------------------------------------------
  !
  !     This function computes the number of states under a given energy e
  !
  !
  USE w90_constants, only : dp
  !USE kq_points,     only : wk_ph,wk,nk_int_ph,nk_int

  implicit none
  ! Output variable
  real(DP) :: sumkg_monospin
  ! Input variables
  integer, intent(in) :: nks, nbnd, ngauss
  ! input: the total number of K points
  ! input: the number of bands
  ! input: the type of smearing
  real(DP), intent(in) :: et (nbnd, nks), degauss, e
  ! input: the energy eigenvalues
  ! input: gaussian broadening
  ! input: the energy to check
  !
  ! local variables
  !
  real(DP), external :: wgauss
  ! function which compute the smearing
  real(DP) ::sum1,wk_(nks)
  integer :: ik, ibnd
  ! counter on k points
  ! counter on the band energy
  !
  real(DP) :: deg
  ! degeneracy, =1 for SOC, =2 otherwise
  logical :: noncolin
  !
  !if (nks.eq.nk_int) wk_(:)=wk(:)
  !if (nks.eq.nk_int_ph) wk_(:)=wk_ph(:)
  sumkg_monospin = 0.d0
  do ik = 1, nks
    sum1 = 0.d0
    ! <MC> this is for two spins, 
    !     if (is /= 0) then
    !        if (isk(ik).ne.is) cycle
    !     end if

    if(noncolin) then
      deg = 1.d0
    else
      deg = 2.d0
    endif

    do ibnd = 1, nbnd
      sum1 = sum1 + wgauss ( (e-et (ibnd, ik) ) / degauss, ngauss)
    enddo
    sumkg_monospin = sumkg_monospin +  deg*wk_(ik)*sum1 !/real(nks)
  enddo

  return
end function sumkg_monospin

!-----------------------------------------------------------------------
FUNCTION dos_ef (ngauss, degauss, ef, et, nks, nbnd, lspin)
  !-----------------------------------------------------------------------
  !
  USE w90_constants, only : DP
  IMPLICIT NONE
  REAL(DP) :: dos_ef,wk
  LOGICAL :: lspin
  INTEGER :: ngauss, nbnd, nks
  REAL(DP) :: et (nbnd, nks),  ef, degauss
  !
  INTEGER :: ik, ibnd
  REAL(DP), EXTERNAL :: w0gauss
  !
  !     Compute DOS at E_F (states per Ry per unit cell)
  !
  if(lspin) then
    wk=1.d0/real(nks)
  else
    wk=2.d0/real(nks)
  endif

  dos_ef = 0.0
  DO ik = 1, nks
     DO ibnd = 1, nbnd
        dos_ef = dos_ef + wk * w0gauss ( (et (ibnd, ik) - ef) &
             / degauss, ngauss) / degauss
     ENDDO
  ENDDO
  !
  RETURN
END FUNCTION dos_ef



subroutine look_for_Fermi_level(nel,nel_r,num_wann,nk_int,wk,bands,efermi,efermi_calc,degauss,ngauss)
  use w90_constants, only :dp
  implicit none
  integer       :: nk_int,num_wann,ngauss
  real(kind=dp) :: nel,nel_r,degauss
  real(kind=dp) :: efermi,efermi_calc
  real(kind=dp) :: bands(num_wann,nk_int)
  real(kind=dp) :: wk(nk_int)
  !internal
  integer       :: i,ifermi
  integer       :: nef, nel_try_int
  real(kind=dp) :: nel_try, efermig_monospin,efscr
  real(kind=dp), allocatable :: ef_tower(:)

  nef=int(nel_r)
  efermi_calc=0.d0
  nel=0.d0

  allocate(ef_tower(1:nef+1))

  ef_tower=0.d0

  do i=1,nef+1
    nel_try_int=nel_r-nef+i-1
    if(nel_try_int.eq.2*num_wann) then
      ef_tower(i)=maxval(bands)
    elseif(nel_try_int.gt.2*num_wann) then
      ef_tower(i)=maxval(bands)+100.d0
    else
         nel_try=nel_r-real(nef)+real(i)-1
      ef_tower(i)=efermig_monospin(bands,num_wann,nk_int,wk,nel_try,degauss,ngauss,.false.)
    endif
  enddo

  efscr=minval(abs(ef_tower(1:)-efermi))

  do i=1,nef+1
    if(abs(abs(ef_tower(i)-efermi)-efscr).lt.1.d-6) then
      nel=nel_r-nef+i-1
      exit
    endif
  enddo
  efermi_calc=ef_tower(i)
  deallocate(ef_tower)

end subroutine look_for_fermi_level


subroutine look_for_Fermi_level_nc(nel,nel_r,num_wann,nk_int,wk,bands,efermi,efermi_calc,degauss,ngauss,noncolin)
  use w90_constants, only :dp

  implicit none
  integer       :: nk_int,num_wann,ngauss
  real(kind=dp) :: nel,nel_r,degauss
  real(kind=dp) :: efermi,efermi_calc
  real(kind=dp) :: bands(num_wann,nk_int)
  real(kind=dp) :: wk(nk_int)
  !internal
  integer       :: i,ifermi
  integer       :: nef, nel_try_int
  real(kind=dp) :: nel_try, efermig_monospin,efscr
  real(kind=dp), allocatable :: ef_tower(:)

  integer       :: deg

  logical :: noncolin

  nef=int(nel_r)
  efermi_calc=0.d0
  nel=0.d0

  allocate(ef_tower(1:nef+1))

  ef_tower=0.d0

  if(noncolin) then
     deg = 1
  else
     deg = 2
  endif

  do i=1,nef+1
     nel_try_int=nel_r-nef+i-1
     if(nel_try_int.eq.deg*num_wann) then
        ef_tower(i)=maxval(bands)
     elseif(nel_try_int.gt.deg*num_wann) then
        ef_tower(i)=maxval(bands)+100.d0
     else
         nel_try=nel_r-real(nef)+real(i)-1
        !nel_try=real(nel_try_int,dp)
        ef_tower(i)=efermig_monospin(bands,num_wann,nk_int,wk,nel_try,degauss,ngauss,noncolin)
     endif
  enddo

  efscr=minval(abs(ef_tower(1:)-efermi))
 
  do i=1,nef+1
     if(abs(abs(ef_tower(i)-efermi)-efscr).lt.1.d-6) then
        nel=nel_r-nef+i-1
        exit
     endif
  enddo
  efermi_calc=ef_tower(i)
 
  deallocate(ef_tower)

end subroutine look_for_fermi_level_nc











FUNCTION dyn_buffer_size(nk,nat,memory)
  USE w90_constants, only : DP
  IMPLICIT NONE
  INTEGER :: dyn_buffer_size
  INTEGER :: nk,nat
  INTEGER, INTENT(IN) :: memory
! internal
  integer :: k_unit
  
  k_unit=ceiling(memory/3.0/nat)
  if(k_unit.gt.nk) then
     dyn_buffer_size=nk
  else
     dyn_buffer_size=k_unit
  endif


  RETURN

END FUNCTION DYN_BUFFER_SIZE



!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!%%% SORT ROUTINE
!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
!     ==================================================================
SUBROUTINE DSORTX(COUNT,INUTILE,N,INDEX)
!     ==--------------------------------------------------------------==
!     == Sorting routine for the reciprocal space vectors (g)         ==
!     == KB07AD HANDLES DOUBLE PRECISION VARIABLES                    ==
!     == STANDARD FORTRAN 66 (A VERIFIED PFORT SUBROUTINE)            ==
!     == THE WORK-SPACE 'MARK' OF LENGTH 50 PERMITS UP TO 2**(50/2)   ==
!     == NUMBERS TO BE SORTED. THIS IS MORE THAN THE IBM VIRTUAL      ==
!     == MEMORY SPACE WILL HOLD .                                     ==
!     ==--------------------------------------------------------------==
      REAL*8 COUNT(N),AV,X
      INTEGER INDEX(N)
      INTEGER INUTILE
      DIMENSION MARK(50)
!     ==--------------------------------------------------------------==
!     ==  SET INDEX ARRAY TO ORIGINAL ORDER .                         ==
!     ==--------------------------------------------------------------==
      DO I=1,N
        INDEX(I)=I
      ENDDO
!     ==--------------------------------------------------------------==
!     == CHECK THAT A TRIVIAL CASE HAS NOT BEEN ENTERED.              ==
!     ==--------------------------------------------------------------==
      IF(N.EQ.1)GOTO 200
      IF(N.GE.1)GOTO 30
      WRITE(6,20)
20    FORMAT(///20X,65H    KB07AD   NO NUMBERS TO BE SORTED ** RETURN TO CALLING PROGRAM )
      GOTO 200
!     ==--------------------------------------------------------------==
!     == 'M' IS THE LENGTH OF SEGMENT WHICH IS SHORT ENOUGH TO ENTER  ==
!     == THE FINAL SORTING ROUTINE. IT MAY BE EASILY CHANGED.         ==
!     ==--------------------------------------------------------------==
   30 M=12
!     ==--------------------------------------------------------------==
!     == SET UP INITIAL VALUES.                                       ==
!     ==--------------------------------------------------------------==
      LA=2
      IS=1
      IF=N
      DO 190 MLOOP=1,N
!     ==--------------------------------------------------------------==
!     ==  IF SEGMENT IS SHORT ENOUGH SORT WITH FINAL SORTING ROUTINE. ==
!     ==--------------------------------------------------------------==
        IFKA=IF-IS
        IF((IFKA+1).GT.M)GOTO 70
!     ==--------------------------------------------------------------==
!     == FINAL SORTING  ( A SIMPLE BUBBLE SORT )                      ==
!     ==--------------------------------------------------------------==
        IS1=IS+1
        DO 60 J=IS1,IF
          I=J
   40     IF(COUNT(I-1).LT.COUNT(I))GOTO 60
          IF(COUNT(I-1).GT.COUNT(I))GOTO 50
          IF(INDEX(I-1).LT.INDEX(I))GOTO 60
   50     AV=COUNT(I-1)
          COUNT(I-1)=COUNT(I)
          COUNT(I)=AV
          INT=INDEX(I-1)
          INDEX(I-1)=INDEX(I)
          INDEX(I)=INT
          I=I-1
          IF(I.GT.IS)GOTO  40
   60   CONTINUE
        LA=LA-2
        GOTO 170
!     ==--------------------------------------------------------------==
!     ==                      *  QUICKSORT        **                  ==
!     == SELECT THE NUMBER IN THE CENTRAL POSITION IN THE SEGMENT AS  ==
!     == THE TEST NUMBER.REPLACE IT WITH THE NUMBER FROM THE SEGMENT'S==
!     == HIGHEST ADDRESS.                                             ==
!     ==--------------------------------------------------------------==
   70   IY=(IS+IF)/2
        X=COUNT(IY)
        INTEST=INDEX(IY)
        COUNT(IY)=COUNT(IF)
        INDEX(IY)=INDEX(IF)
!     ==--------------------------------------------------------------==
!     == THE MARKERS 'I' AND 'IFK' ARE USED FOR THE BEGINNING AND END ==
!     == OF THE SECTION NOT SO FAR TESTED AGAINST THE PRESENT VALUE   ==
!     == OF X .                                                       ==
!     ==--------------------------------------------------------------==
        K=1
        IFK=IF
!     ==--------------------------------------------------------------==
!     == WE ALTERNATE BETWEEN THE OUTER LOOP THAT INCREASES I AND THE ==
!     == INNER LOOP THAT REDUCES IFK, MOVING NUMBERS AND INDICES AS   ==
!     == NECESSARY, UNTIL THEY MEET .                                 ==
!     ==--------------------------------------------------------------==
        DO 110 I=IS,IF
          IF(X.GT.COUNT(I))GOTO 110
          IF(X.LT.COUNT(I))GOTO 80
          IF(INTEST.GT.INDEX(I))GOTO 110
   80     IF(I.GE.IFK)GOTO 120
          COUNT(IFK)=COUNT(I)
          INDEX(IFK)=INDEX(I)
          K1=K
          DO 100 K=K1,IFKA
            IFK=IF-K
            IF(COUNT(IFK).GT.X)GOTO 100
            IF(COUNT(IFK).LT.X)GOTO 90
            IF(INTEST.LE.INDEX(IFK))GOTO 100
   90       IF(I.GE.IFK)GOTO 130
            COUNT(I)=COUNT(IFK)
            INDEX(I)=INDEX(IFK)
            GO TO 110
  100     CONTINUE
          GOTO 120
  110   CONTINUE
!     ==--------------------------------------------------------------==
!     == RETURN THE TEST NUMBER TO THE POSITION MARKED BY THE MARKER  ==
!     == WHICH DID NOT MOVE LAST. IT DIVIDES THE INITIAL SEGMENT INTO ==
!     == 2 PARTS. ANY ELEMENT IN THE FIRST PART IS LESS THAN OR EQUAL ==
!     == TO ANY ELEMENT IN THE SECOND PART, AND THEY MAY NOW BE SORTED==
!     == INDEPENDENTLY .                                              ==
!     ==--------------------------------------------------------------==
  120   COUNT(IFK)=X
        INDEX(IFK)=INTEST
        IP=IFK
        GOTO 140
  130   COUNT(I)=X
        INDEX(I)=INTEST
        IP=I
!     ==--------------------------------------------------------------==
!     ==  STORE THE LONGER SUBDIVISION IN WORKSPACE.                  ==
!     ==--------------------------------------------------------------==
  140   IF((IP-IS).GT.(IF-IP))GOTO 150
        MARK(LA)=IF
        MARK(LA-1)=IP+1
        IF=IP-1
        GOTO 160
  150   MARK(LA)=IP-1
        MARK(LA-1)=IS
        IS=IP+1
!     ==--------------------------------------------------------------==
!     == FIND THE LENGTH OF THE SHORTER SUBDIVISION.                  ==
!     ==--------------------------------------------------------------==
  160   LNGTH=IF-IS
        IF(LNGTH.LE.0)GOTO 180
!     ==--------------------------------------------------------------==
!     == IF IT CONTAINS MORE THAN ONE ELEMENT SUPPLY IT WITH WORKSPACE==
!     ==--------------------------------------------------------------==
        LA=LA+2
        GOTO 190
  170   IF(LA.LE.0)GOTO 200
!     ==--------------------------------------------------------------==
!     == OBTAIN THE ADDRESS OF THE SHORTEST SEGMENT AWAITING QUICKSORT==
!     ==--------------------------------------------------------------==
  180   IF=MARK(LA)
        IS=MARK(LA-1)
  190 CONTINUE
!     ==--------------------------------------------------------------==
  200 RETURN
      END
!     ==================================================================


