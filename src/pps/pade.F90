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


program pade
implicit none
integer, parameter :: dp = selected_real_kind(15, 307)
real(kind=dp):: xk(3),r1(3),r2(3),r3(3),dist,rcoff,fermi,d1,d2,d3,du1,du2,du3,du4
real(kind=dp):: mustar,theta,efermi_calc,gap_threshold_eV,omegamax,maxgap,gap1,gap2,smear
      integer::i,j,k,nk1,nk2,nk3,nkfs,na,k1,k2,k3,n,n1,xk1,xk2,xk3,num_wann
      integer::nmatsu,nk,j1,j2,j3,nkfs_eff,nt,bmin_ff,nkrand,nk_tot_gen,npade
      logical,allocatable::wann_on_Fsurf(:)
      character(256)::prefix,chardummy
!!!!!!!!!!!!!! PADE VARIABLES
      integer::n_reomega,i_reomega,p,nbin,i2
      complex(kind=dp),allocatable::gap_om(:),bigA(:,:),bigB(:,:),gap(:),g(:,:),cmatsu(:),omega(:)
      real(kind=dp)::regap,imgap,matsu,w1,w2,w3
      real(kind=dp),allocatable::wtot(:),wtotg(:),bin(:)
 write(*,*) 'prefix?'
  read(*,*) prefix
 write(*,*) 'How many points to sample real frequency axis?'
 read(*,*) n_reomega
 write(*,*) 'Max omega (eV)?'
 read(*,*) omegamax
 write(*,*) 'Max for gap dos? (eV)'
 read(*,*) maxgap
open(9,file=trim(prefix)//'_ME.d',status='old')
open(11,file=trim(prefix)//'_gap_real.d',status='unknown')
  read(9,'(a)') chardummy
  read(chardummy(35:),*)num_wann
  read(9,*)
  read(9,*) nkrand, nk_tot_gen
  read(9,*)
  read(9,*) nmatsu, theta, mustar, efermi_calc, gap_threshold_eV
  read(9,*)
allocate(bigA(nmatsu+1,n_reomega+1))
allocate(bigB(nmatsu+1,n_reomega+1))
allocate(gap(nmatsu))
allocate(gap_om(n_reomega+1))
allocate(omega(n_reomega+1))
allocate(g(nmatsu,nmatsu))
allocate(wtot(n_reomega+1))
allocate(wtotg(n_reomega+1))
allocate(cmatsu(nmatsu))
nbin=1000
allocate(bin(nbin))
write(11,'("  #   Number of Wannier functions ",1i4)') num_wann
  write(11,'("  #   nk, nktot_gen")')
  write(11,'("  #   ",3i8)') nkrand, nk_tot_gen
  write(11,'("  #   n matsubara,   theta,   mustar,  efermi, gap_threshold(eV)")')
  write(11,'("  #    ",1i8, 4f16.8)') nmatsu, theta, mustar, efermi_calc, &
       gap_threshold_eV
allocate(wann_on_Fsurf(num_wann))
npade=0
do i = 1,nkrand
read(9,*) xk(1),xk(2),xk(3)
read(9,*) (wann_on_Fsurf(j),j=1,num_wann)
do j=1,num_wann
read(9,*)
bigA=cmplx(0.d0,0.d0)
bigB=cmplx(0.d0,0.d0)
omega=cmplx(0.d0,0.d0)
cmatsu=cmplx(0.d0,0.d0)
gap=cmplx(0.d0,0.d0)
gap_om=cmplx(0.d0,0.d0)
g=cmplx(0.d0,0.d0)
do k=1,nmatsu
  read(9,*)matsu,du1,du2,du3,du4,regap,imgap
  gap(k)=cmplx(regap,imgap)
  cmatsu(k)=cmplx(0.d0,matsu)
end do
if (wann_on_Fsurf(j)) then
!CICLI PADE
do k=1,nmatsu
g(1,k)=gap(k)
end do
do p=2,nmatsu ! P INDICA L'ORDINE DEL G, K INDICA LA FREQUENZA DI MATSUBARA
do k=p,nmatsu
g(p,k)=(g(p-1,p-1)-g(p-1,k))/((cmatsu(k)-cmatsu(p-1))*g(p-1,k))
!write(*,*) g(p,k),g(p-1,p-1),g(p-1,k)
end do
end do
do i_reomega=1,n_reomega+1
omega(i_reomega)=cmplx(omegamax*real(i_reomega-1)/(real(n_reomega)),0.d0)
bigA(1,i_reomega)=cmplx(0.d0,0.d0)
bigB(1,i_reomega)=cmplx(1.d0,0.d0)
bigA(2,i_reomega)=g(1,1)
bigB(2,i_reomega)=cmplx(1.d0,0.d0)
do p=3,nmatsu+1
bigA(p,i_reomega)=bigA(p-1,i_reomega)+(omega(i_reomega)-cmatsu(p-2))*(g(p-1,p-1)*bigA(p-2,i_reomega))
bigB(p,i_reomega)=bigB(p-1,i_reomega)+(omega(i_reomega)-cmatsu(p-2))*(g(p-1,p-1)*bigB(p-2,i_reomega))
!write(*,*)bigA(p,i_reomega),bigB(p,i_reomega),g(p-1,p-1),(omega(i_reomega)-cmatsu(p-2))
end do
gap_om(i_reomega)=bigA(nmatsu+1,i_reomega)/bigB(nmatsu+1,i_reomega)
write(11,*) real(omega(i_reomega)), real(gap_om(i_reomega)),real(omega(i_reomega)/sqrt(omega(i_reomega)**2-gap_om(i_reomega)**2)) !,bigA(nmatsu+1,i_reomega),bigB(nmatsu+1,i_reomega)
end do
        npade=npade+1
write(11,*)
end if
!!!!!CICLI SU K+WANNIER
end do
end do
close(11)
close(9)
!QUASIPARTICLE
open(11,file=trim(prefix)//'_gap_real.d',status='old')
open(12,file=trim(prefix)//'_SC_qp.d',status='unknown')
open(13,file=trim(prefix)//'_dos_SC_gap.d',status='unknown')
do i=1,5
read(11,*)
end do
do j=1,n_reomega+1
wtot(j)=0.d0
end do
do i=1,100
bin(i)=0.d0
end do
do i=1,npade
do j = 1,n_reomega+1
read(11,*) w1,w2,w3
if (j.eq.1) then 
       do k=1,nbin
       gap1=maxgap*real(k-1)/real(nbin)
       gap2=maxgap*real(k)/real(nbin)
       if ((w2.gt.gap1).and.(w2.lt.gap2)) then
         bin(k)=bin(k)+1
 end if 
         end do
 end if
wtot(j)=wtot(j)+w3
end do
read(11,*) 
end do
do j=1,n_reomega+1
wtot(j)=wtot(j)/real(npade)
end do
write(12,*) '# frequency(meV), intensity'
do i_reomega=0,n_reomega
i2=n_reomega+1-i_reomega
omega(i2)=-cmplx(omegamax*real(i2-1)/(real(n_reomega)),0.d0)
write(12,*) real(omega(i2)),wtot(i2)
end do
do i_reomega=1,n_reomega+1
omega(i_reomega)=cmplx(omegamax*real(i_reomega-1)/(real(n_reomega)),0.d0)
write(12,*) real(omega(i_reomega)),wtot(i_reomega)
end do
write(13,*) '# frequency(meV), dos(states/meV)'
do k=1,nbin
write(13,*) maxgap*(real(k)-0.5)/real(nbin)*1000,bin(k)/npade/maxgap*real(nbin)/1000.0
end do

end program pade
