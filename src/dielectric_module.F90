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


module dielectric
  implicit none
contains

subroutine read_diel(nat,epsil,zeu,idielunit)
   use w90_constants, only :dp
   implicit none
   integer, intent(IN) :: idielunit,nat
   real(kind=dp) :: epsil(3,3),sum
   real(kind=dp) ::zeu(3,3,nat)
 ! internal
   character(LEN=200) :: kline,kline1
   integer   :: na,i,j
   epsil(:,:)=0.d0
   zeu(:,:,:)=0.d0
   kline=''
   kline1=''
   !write(6,*) 'here'
   do while (kline(6:13).NE.'Dielectr')
!  do
   read(idielunit,'(a)') kline
   !write(6,'(a)') kline
    if(kline(6:13).eq.'Dielectr') then
 !   read(idielunit,*)
    read(idielunit,*) ((epsil(i,j),j=1,3),i=1,3)
    write(6,*) 'epsil=',((epsil(i,j),j=1,3),i=1,3)
  do while (kline1(6:13).NE.'Effectiv')
   read(idielunit,'(a)') kline1
   !write(6,'(a)') kline1(6:13)
   if(kline1(6:13).eq.'Effectiv') then
    read(idielunit,*)
    do na=1,nat
    read(idielunit,'(a)') 
    read(idielunit,*) ((zeu(i,j,na),j=1,3),i=1,3)
    write(6,*) 'zeu=',((zeu(i,j,na),j=1,3),i=1,3)
    enddo
   endif
   enddo
!    write(6,*) 'dielectric tensor not found'
    endif
    enddo
  write(6,*) 'sum rule on effective charges'
!!     do i=1,3
!!        do j=1,3
!!           sum=0.0
!!           do na=1,nat
!!               sum = sum + zeu(i,j,na)
!!            end do
!!            do na=1,nat
!!               zeu(i,j,na) = zeu(i,j,na) - sum/nat
!!            end do
!!         end do
!!    end do
    return
 end subroutine read_diel

subroutine diel_matr (q_cryst,diel_term)
 !-------------------------------------
 ! jelena sjakste, 2012
 ! compute nonlocal contribution to matrix elements in polar materials
 ! in rigid-ion approximation
 ! Vogl, PRB 13 (1976) 694
 !--------------------------------------
  use w90_constants, only :dp
  USE espresso_dynamical_matrix, only : ntyp,ityp,amass,celldm,nat,tau
  USE diel_constants
  USE input_param, only: recip_lattice
  implicit none
  real(kind=dp), parameter :: e2=2.d0, pi=3.14159265358979d0, fpi=4.d0*pi, dpi=2.d0*pi
  real(DP),intent(in) :: &
       q_cryst(3)           ! q-vector
 !!      tau(3,nat),     &! atomic positions needed for phase WARNING : no phase for the moment
 !!      epsil(3,3),     &! dielectric constant tensor
!!       zeu(3,3,nat),   &! effective charges tensor
 !!       recip_lattice(3,3)        ! reciprocal lattice basis vectors
 !!      omega          ! unit cell volume     
!       sign             ! sign=+/-1.0 ==> add/subtract rigid-ion term
  !
  ! local variables
  !
  real(DP) :: q_sym(3,48) ! only for zinc-blende: symmetrized q-vector
  real(DP) :: bg(3,3),q(3)
  real(DP) zag(3),zbg(3),zcg(3),&! eff. charges  times g-vector
       geg              !  <q+G| epsil | q+G>
  integer :: na,nb,nc, i,j, im, m1, m2, m3,k,mu,vu
  integer :: ii,jj,kk,sym,ii_si,jj_si,kk_si
  integer :: nrx1, nrx2, nrx3, nmegax
  integer, parameter :: nrx=32
  real(DP), save :: gmega(3,(2*nrx+1)*(2*nrx+1)*(2*nrx+1))
  real(DP) :: alph, fac,g1,g2,g3, fnat(3), facgd, arg, zeu_b(3,3,nat),zeu_2(3,3*nat)
  real(DP) :: facg, omega
  !!real(DP) :: recip_lattice(3,3)
  real(DP) :: xq_tau
  complex(kind=dp) :: phase_xq
  !complex(kind=dp) :: facg,z_rel(3*nat,3*nat),u_pat(3*nat,3*nat),defpot,mat_sum(3*nat,3*nat)
  real(kind=dp)  :: mat_el(3,nat)
  complex(kind=dp),intent(out)  :: diel_term(3*nat)
  !real(kind=dp) :: amassCell
  !
  !WARNING Check if some dimensions should not be taken into account: not done  
  nrx1=nrx
  nrx2=nrx
  nrx3=nrx
  nmegax=(2*nrx1+1)*(2*nrx2+1)*(2*nrx3+1)
  !
  omega=volume 
  !!recip_lattice(:,:)=recipl(:,:)
  fac = e2*fpi/omega
  !write(6,*) 'celldm=',celldm(1)
  do i=1,3
  do j=1,3
  bg(i,j)=recip_lattice(i,j)*celldm(1)*0.529177d0/dpi
  enddo
  enddo
 
  q(1)=q_cryst(1)*bg(1,1)+q_cryst(2)*bg(2,1)+q_cryst(3)*bg(3,1)
  q(2)=q_cryst(1)*bg(1,2)+q_cryst(2)*bg(2,2)+q_cryst(3)*bg(3,2)
  q(3)=q_cryst(1)*bg(1,3)+q_cryst(2)*bg(2,3)+q_cryst(3)*bg(3,3)

  sym=0
  do i=1,3
  do j=1,3
  do k=1,3
  if ((i.ne.j).AND.(j.ne.k).AND.(i.ne.k)) then
 !  ii_si=1
 ! do ii=1,2
 ! ii_si=ii_si*(-1)
 ! jj_si=1
 ! do jj=1,2
 ! jj_si=jj_si*(-1)
 ! kk_si=1
 ! do kk=1,2
 ! kk_si=kk_si*(-1)
  sym=sym+1
 !  q_sym(i,sym)=ii_si*q(1)
 ! q_sym(j,sym)=jj_si*q(2)
 ! q_sym(k,sym)=kk_si*q(3)
    q_sym(i,sym)=q(1)
  q_sym(j,sym)=q(2)
  q_sym(k,sym)=q(3)

 ! enddo
 ! enddo
 ! enddo
  endif
  enddo
  enddo
  enddo

  !write(6,*) 'q_cryst=',q_cryst 
  !write(6,*) 'q_cart=',q
  !bg(:,:)=0.d0
  !bg(1,1)=1.d0
  !bg(2,2)=1.d0
  !bg(3,3)=1.d0

  !bg(:,:)=bg(:,:)*dpi/celldm(1)/0.529177d0
  !write(6,*) 'bg=',bg(1,1)
   ! DIAGONAL TERM FIRST (ONLY ONCE, INITIALIZE GMEGA)
  !
!  write (*,*) 'remember to fix Gmega'
!  write (*,*) 'remember to check diagonal-term symmetry'
  alph = 5
  im = 0
  diel_term(:)=(0.d0,0.d0)
do sym=1,1  
  !write(6,*) 'q_sym=',q_sym(:,sym)
  mat_el(:,:)=0.d0
   im=0
do m1 = -nrx1,nrx1
     do m2 = -nrx2,nrx2
        do m3 = -nrx3,nrx3
           im = im + 1
           gmega(1,im) = m1*bg(1,1) + m2*bg(2,1) + m3*bg(3,1)
           gmega(2,im) = m1*bg(1,2) + m2*bg(2,2) + m3*bg(3,2)
           gmega(3,im) = m1*bg(1,3) + m2*bg(2,3) + m3*bg(3,3)
        end do
     end do
  end do
 do na = 1,nat
     do im =1,nmegax
        g1 = gmega(1,im)
        g2 = gmega(2,im)
        g3 = gmega(3,im)
        do i=1,3
          zag(i)=g1*zeu(1,i,na)+g2*zeu(2,i,na)+g3*zeu(3,i,na)
        end do
        !
        geg = (g1*(epsil(1,1)*g1+epsil(1,2)*g2+epsil(1,3)*g3)+      &
               g2*(epsil(2,1)*g1+epsil(2,2)*g2+epsil(2,3)*g3)+      &
              g3*(epsil(3,1)*g1+epsil(3,2)*g2+epsil(3,3)*g3))
        !
        if (geg.gt.0.0) then
           do j=1,3
              fnat(j) = 0.0
           end do
!             arg = 2*pi* (g1* tau(1,na)+  &
!                           g2* tau(2,na)+  &
!                           g3* tau(3,na))
           facgd = fac*exp(-geg/alph/4.0)/geg

              do i = 1,3
                 mat_el(i,na) = mat_el(i,na) - facgd * zag(i)
!!!*cos(arg)
              end do
!           
        end if
 end do
  end do
  !!!
  !!!
  !write(6,*) 'nmegax=',nmegax
  !write(6,*) 'from diel, q=',q(1),q(2),q(3)
  
do na = 1,nat

        !
        do im =1,nmegax
           !
           g1 = gmega(1,im) + q(1)
           g2 = gmega(2,im) + q(2)
           g3 = gmega(3,im) + q(3)
          
           geg = (g1*(epsil(1,1)*g1+epsil(1,2)*g2+epsil(1,3)*g3)+   &
                  g2*(epsil(2,1)*g1+epsil(2,2)*g2+epsil(2,3)*g3)+   &
                  g3*(epsil(3,1)*g1+epsil(3,2)*g2+epsil(3,3)*g3))
           !
           if (geg.gt.0.0) then
              !
              do i=1,3
                 zag(i)=g1*zeu(1,i,na)+g2*zeu(2,i,na)+g3*zeu(3,i,na)
             end do
              !
              arg = 2*pi* (g1 * (tau(1,na))+              &
                           g2 * (tau(2,na))+              &
                           g3 * (tau(3,na)))
              !
              facg = fac * exp(-geg/alph/4.0)/geg
!!!*CMPLX(cos(arg),sin(arg))
              
                 do j=1,3
                    mat_el(j,na) = mat_el(j,na) + facg * zag(j)
                 end do

           end if
           !   
        end do

  end do
   !
   do na=1,nat
   xq_tau=(q(1)*tau(1,na)+q(2)*tau(2,na)+q(3)*tau(3,na))*dpi
    phase_xq= CMPLX (cos(xq_tau),sin(xq_tau))
   do i=1,3
     diel_term((na-1)*3+i)=diel_term((na-1)*3+i)+mat_el(i,na)*13.6058d0*celldm(1)/dpi*cmplx(0.d0,1.d0)
!!*phase_xq
!!!  /0.529177d0
  ! write(6,*) 'mat_el==',((na-1)*3+i),i,na, mat_el(i,na)
  ! write(6,*) 'diel_term=',((na-1)*3+i),i,na,diel_term((na-1)*3+i)
   enddo
   enddo
  diel_term(:)=diel_term(:)
   enddo
  return
end subroutine diel_matr

end module dielectric
