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


program elphmat_b2a
  use w90_constants, only : pi,twopi,bohr,dp,ryd2ev
  implicit none
  character(len=256) :: filelphmat, fileout
  integer :: nbnd_min,nbnd_max,nbnd_r,nmodes, nk_r, nat, ntyp
  integer :: ibrav, btyp, nbnd, num_kpts
  integer :: k,nu,mu,i,j
  integer, allocatable ::  ityp(:)
  real(dp) :: nel_r
  real(dp) :: xq_r(3),celldm(6)
  
  real(dp), allocatable :: amass(:), tau(:,:)
  real(dp), allocatable :: eig(:,:), w2(:), zz(:,:),dyn(:,:),xk_r(:,:)
  real(dp), allocatable :: omega_ph(:)
  complex(dp), allocatable :: g_matrix(:,:,:,:)
  CHARACTER(LEN=3),allocatable      :: atm(:)

  read(5,*) filelphmat

  fileout=trim(adjustl(filelphmat))//'.asc'
  
  open(unit=10,file=trim(adjustl(filelphmat)),status='unknown',form='unformatted') 
  rewind(10)

  READ (10) (xq_r(j),j=1,3)

  READ (10) nel_r
     
  READ (10) nbnd_min,nbnd_max,nbnd_r !nbnd_r = total number of bands in pw 
! write(6,*) nbnd_min,nbnd_max,nbnd_r 
  READ (10) nmodes, nk_r, nat, ntyp
! write(6,*) nmodes, nk_r, nat, ntyp  
  READ (10) ibrav,(celldm(j),j=1,6)
  
  allocate(atm(ntyp),amass(ntyp),ityp(nat),tau(3,nat))
     
  READ (10)  (atm(j),j=1,ntyp),(amass(j),j=1,ntyp), &
       (ityp(j),j=1,nat),((tau(j,i),j=1,3),i=1,nat)


  nbnd=nbnd_max-nbnd_min+1 !nbnd_min,nbnd_max are read from PH
  num_kpts=nk_r

  ALLOCATE(eig(nbnd,num_kpts))
  ALLOCATE(w2(nmodes),omega_ph(nmodes),xk_r(3,num_kpts))
  ALLOCATE(zz(nmodes,nmodes))
  ALLOCATE(dyn(nmodes,nmodes))

  ALLOCATE(g_matrix(nbnd,nbnd,nmodes,num_kpts))

  READ (10) (w2 (nu) , nu = 1, nmodes)
  READ (10) ((zz(i,j),i=1,nmodes),j=1,nmodes)   !eigenvectors in the QE basis
  READ (10) ((dyn(i,j),i=1,nmodes),j=1,nmodes)
  
  do k=1,num_kpts
     READ (10) (xk_r(i,k),i=1,3)
     READ (10) (eig(i,k),i=1,nbnd)
     
     do nu=1,nmodes
        READ (10) &
             ((g_matrix(j, i, nu, k),j=1,nbnd),i=1,nbnd)
        
     enddo
  enddo

  close(10)  


  open(unit=20,file=trim(adjustl(fileout)),status='unknown',form='formatted') 
  rewind(20)

  write(20,*) 'xq=',(xq_r(j),j=1,3)

  do k=1,num_kpts
     write(20,*) (xk_r(i,k),i=1,3)
     do nu=1,nmodes
        do i=1,nbnd
           do j=1,nbnd
              write(20,*) j, i, nu, k, real(g_matrix(j, i, nu, k)*conjg(g_matrix(j, i, nu, k)),dp)
           enddo
        enddo
     enddo
  enddo
  close(20)

end program elphmat_b2a
