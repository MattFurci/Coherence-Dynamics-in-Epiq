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

program phonon_path
implicit none
character(256)::str1
integer::i,j,k,nat,nq
real::a,b,c,d,q,dq,qpath,sigma
real,allocatable::q1(:),q2(:),q3(:),omega(:)

write(*,*) 'Number of atoms?'
read(*,*) nat
write(*,*) 'Number of q-points?'
read(*,*) nq
write(*,*) 'smearing(Ry)?'
read(*,*) sigma
allocate(q1(nq),q2(nq),q3(nq))
allocate(omega(nat*3))
write(str1,'(F5.4)') sigma
open(unit=9,file='Extr.dyn.freq.sigma0'//trim(str1),status='old')
open(unit=10,file='freq_sigma0'//trim(str1)//'.dat',status='unknown')
do i=1,nq
read(9,*)
read(9,*) q1(i)
read(9,*) q2(i)
read(9,*) q3(i)
read(9,*)
if (i==1) then
qpath=sqrt(q1(i)**2+q2(i)**2+q3(i)**2)
else
dq=sqrt((q1(i)-q1(i-1))**2+(q2(i)-q2(i-1))**2+&
        (q3(i)-q3(i-1))**2)
qpath=qpath+dq
end if
do j =1,nat*3
read(9,*) k,omega(j)
end do
write(10,*) qpath,(omega(k),k=1,3*nat)
end do
end program
