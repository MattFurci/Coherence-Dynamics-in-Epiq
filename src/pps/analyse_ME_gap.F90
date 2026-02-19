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


program analyse_ME_gap
  use w90_constants, only : pi,twopi,bohr,dp,ryd2ev
  implicit none
  logical, allocatable :: k_on_Fsurface(:), wann_on_Fsurf(:,:)
  integer :: num_wann, nk_int, nk_tot_gen, nmatsu, idummy
  real(kind=dp) :: theta,mustar,efermi_calc,gap_threashold_ev
  real(kind=dp) :: rdummy(6)
  real(kind=dp), allocatable :: bands(:,:), om_matsu(:)
  real(kind=dp), allocatable :: xk_int(:,:)
  complex(kind=dp),  allocatable :: z(:,:,:), gap(:,:,:),phi(:,:,:)
  character(LEN=256) :: chardummy,prefix
  !  loops

  integer :: i, j, iom, k

  ! theta read is in Kelvin
  write(*,*) 'prefix?'
  read(*,*) prefix
  open(5,file=trim(prefix)//'_ME.d',status='old')
  read(5,'(a)') chardummy 
  read(chardummy(35:),*)num_wann
  read(5,*)
  read(5,*) nk_int, nk_tot_gen
  read(5,*)
  read(5,*) nmatsu, theta, mustar, efermi_calc, gap_threashold_eV
  read(5,*)
 
 open(6,file=trim(prefix)//'_gap.d',status='unknown')
  write(6,'("  #   Number of Wannier functions ",1i4)') num_wann
  write(6,'("  #   nk, nktot_gen")')
  write(6,'("  #   ",3i8)') nk_int, nk_tot_gen
  write(6,'("  #   n matsubara,   theta,   mustar,  efermi, gap_threshold(eV)")')
  write(6,'("  #    ",1i8, 4f16.8)') nmatsu, theta, mustar, efermi_calc, &
       gap_threashold_eV

  
  allocate(xk_int(3,nk_int))
  allocate(k_on_Fsurface(nk_int))
  allocate(wann_on_Fsurf(num_wann, nk_int))
  allocate(bands(num_wann,nk_int))
  allocate(om_matsu(nmatsu))
  allocate(z(num_wann,nmatsu,nk_int))
  allocate(phi(num_wann,nmatsu,nk_int))
  allocate(gap(num_wann,nmatsu,nk_int))
  
  
  do k=1,nk_int
     read(5,*)  (xk_int(j,k), j=1,3), k_on_Fsurface(k)
     if(k_on_Fsurface(k)) then
        read(5,*)  (wann_on_Fsurf(i,k), i=1,num_wann)
        do i=1, num_wann
           read(5,*) idummy , bands(idummy,k)
           do iom=1, nmatsu
              read(5,*)  om_matsu(iom), rdummy(1),rdummy(2),&
                    rdummy(3),rdummy(4),rdummy(5),rdummy(6)
              z(i,iom,k)=cmplx(rdummy(1),rdummy(2))
              phi(i,iom,k)=cmplx(rdummy(3),rdummy(4))
              gap(i,iom,k)=cmplx(rdummy(5),rdummy(6))
           enddo
        enddo
     endif
  enddo

  do k=1,nk_int
     do i=1, num_wann
        if(wann_on_Fsurf(i,k)) then
           do iom=1,nmatsu
              write(6,*) om_matsu(iom),real(gap(i,iom,k),dp),&
		aimag(gap(i,iom,k))
           enddo
           write(6,*)
        endif
     enddo
  enddo
  
  deallocate(xk_int)
  deallocate(k_on_Fsurface)
  deallocate(wann_on_Fsurf)
  deallocate(bands)
  deallocate(om_matsu)
  deallocate(z)
  deallocate(gap)
  deallocate(phi)
end program analyse_ME_gap
