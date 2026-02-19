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

subroutine read_sym(nat,nsym,nqs,imq,invs,isq,s,irt,rtau,sxq,at,bg,iu_sym)
  use w90_constants, only :dp
  implicit none
  integer       :: nat,iu_sym
  integer       :: nsym,nqs,imq
  integer       :: invs(48),isq(48),s(3,3,48)
  integer       :: irt(48,nat)
  real(kind=dp) :: rtau(3,48,nat), sxq(3,48),at(3,3),bg(3,3)
!
  integer       :: i,j,k,m

  do j=1,3
     read(iu_sym) (at(i,j),i=1,3)
  enddo
  do j=1,3
     read(iu_sym) (bg(i,j),i=1,3)
  enddo

  read(iu_sym) nsym,nqs,imq
  do i=1,nsym
     read(iu_sym) m,invs(m),isq(m)

     do j=1,3
        do k=1,3
           read(iu_sym) m,m, s(k,j,i)
        enddo
     enddo

     do j=1,nat
        read(iu_sym) m,irt(i,j)
     enddo

     do j=1,3
        do k=1,nat
           read(iu_sym) m,m,rtau(j,i,k)
        enddo
     enddo

     do j=1,3
        read(iu_sym) m,sxq(j,i)
     enddo
  enddo

end subroutine read_sym
