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


program plot_ME
implicit none
      real:: a,xk(3),r1(3),r2(3),r3(3),dist,gap,matsu,rcoff,fermi,d1,d2,d3,du1,du2,du3,du4
      integer::i,j,k,nk1,nk2,nk3,nkfs,na,k1,k2,k3,n,n1,xk1,xk2,xk3
      integer::nkrand,nmatsu,nk,j1,j2,j3,nkfs_eff,nt,num_wann
      logical,allocatable::wtrue(:)
      real,allocatable::xkg(:,:,:,:),weight(:,:,:,:),norm(:,:,:,:),eig(:,:),eig2(:,:,:,:)
      character(10)::prefix
write(*,*) 'prefix?'
read(*,*) prefix
open(10,file=trim(prefix)//'.bxsf',status='old')
open(9,file=trim(prefix)//'_ME.d',status='old')
open(11,file=trim(prefix)//'.frmsf',status='unknown')
read(9,*)
read(9,*)
read(9,*) nkrand
read(9,*)
read(9,*) nmatsu
read(9,*)
k1=0
k2=0
k3=0
!READ EIGENVALUES, GRID DIMENSION AND BANDS FROM FERMISURFACE.X OUTPUT
do i=1,8
read(10,*)
end do
read(10,*) fermi
do i=1,5
read(10,*)
end do
read(10,*) num_wann
read(10,*) nk1,nk2,nk3
read(10,*)
read(10,*) r1(1),r1(2),r1(3)
read(10,*) r2(1),r2(2),r2(3)
read(10,*) r3(1),r3(2),r3(3)
nk1=nk1-1
nk2=nk2-1
nk3=nk3-1
rcoff=10/real(nkrand)
nkfs = (nk1+1)*(nk2+1)*(nk3+1)
nkfs_eff= nk1*nk2*nk3
ALLOCATE (xkg( 3,nk1+1,nk2+1,nk3+1),wtrue(num_wann))
allocate(weight(num_wann,nk1,nk2,nk3),norm(num_wann,nk1,nk2,nk3))
allocate(eig(num_wann,nkfs),eig2(num_wann,nk1+1,nk2+1,nk3+1))
do i=1,num_wann
read(10,*) 
do j=1,nkfs
read(10,*) eig(i,j)
end do
end do
!GENERATE K-POINTS GRID AS FERMISURFACE.x FROM QE PACKAGE
    DO i=1,nk1+1
       DO j=1,nk2+1
          DO k=1,nk3+1
             !  this is nothing but consecutive ordering
             n = (k-1) + (j-1)*(nk3+1) + (i-1)*(nk2+1)*(nk3+1) + 1
             !  xkg are the components of the complete grid in crystal axis
             xkg(1,i,j,k) = dble(i-1)/nk1 + dble(k1)/2/nk1
             xkg(2,i,j,k) = dble(j-1)/nk2 + dble(k2)/2/nk2
             xkg(3,i,j,k) = dble(k-1)/nk3 + dble(k3)/2/nk3
            do n1=1,num_wann
             eig2(n1,i,j,k)=eig(n1,n)
           end do
             ENDDO
       ENDDO
    ENDDO
weight(:,:,:,:)=0.d0
norm(:,:,:,:)=0.d0
do i = 1,nkrand
read(9,*) xk(1),xk(2),xk(3)
read(9,*) (wtrue(nt),nt=1,num_wann)
do j=1,num_wann
read(9,*)
do k=1,nmatsu
 if (k.eq.1) then
  read(9,*)matsu,du1,du2,du3,du4,gap
 else 
  read(9,*)
 end if
end do
 if (wtrue(j).eqv..true.) then
       do xk1=1,nk1
       do xk2=1,nk2
       do xk3=1,nk3
       d1=min(abs(xkg(1,xk1,xk2,xk3)-xk(1)),abs(xkg(1,xk1,xk2,xk3)-xk(1)+1),abs(xkg(1,xk1,xk2,xk3)+xk(1)-1))
       d2=min(abs(xkg(2,xk1,xk2,xk3)-xk(2)),abs(xkg(2,xk1,xk2,xk3)-xk(2)+1),abs(xkg(2,xk1,xk2,xk3)+xk(2)-1))
       d3=min(abs(xkg(3,xk1,xk2,xk3)-xk(3)),abs(xkg(3,xk1,xk2,xk3)-xk(3)+1),abs(xkg(3,xk1,xk2,xk3)+xk(3)-1))
       dist=sqrt(d1**2+d2**2+d3**2)
       !write(*,*) dist
      if (dist.lt.rcoff) then
     weight(j,xk1,xk2,xk3)=weight(j,xk1,xk2,xk3)+gap
 !     write(*,*)   rcoff,gap,j,xk1,xk2,xk3,weight(j,xk1,xk2,xk3)
     norm(j,xk1,xk2,xk3)=norm(j,xk1,xk2,xk3)+1.
     end if     
     end do
     end do
     end do
end if
end do
end do

write(11,*) nk1,nk2,nk3
write(11,*) 1
write(11,*) num_wann
write(11,*) r1(1),r1(2),r1(3)
write(11,*) r2(1),r2(2),r2(3)
write(11,*) r3(1),r3(2),r3(3)
do i=1,num_wann
do j1=1,nk1
do j2=1,nk2
do j3=1,nk3
write(11,*) eig2(i,j1,j2,j3)-fermi
end do
end do
end do
end do

do i=1,num_wann
do xk1=1,nk1
do xk2=1,nk2
do xk3=1,nk3
if (norm(i,xk1,xk2,xk3).gt.0.01) then
write(11,*) weight(i,xk1,xk2,xk3)/norm(i,xk1,xk2,xk3)
!write(*,*) i,xk1,xk2,xk3,weight(i,xk1,xk2,xk3),norm(i,xk1,xk2,xk3)
else 
write(11,*) weight(i,xk1,xk2,xk3)
end if
end do
end do
end do
end do
!READ SC GAP FROM EPIQ OUTPUT, AS WELL AS KPOINT (ONLY IF WAN ON SURFACE)

! DO ON GRID, DO ON KPOINTS, IF KPOINT IS IN GRID RADIUS THEN ADD GAP VALUE TO K POINT

!PLOT IN FERMISURFER FORMAT

end program plot_ME
