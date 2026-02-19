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

subroutine read_ph_dynq0(celldm, real_lattice,  ph_irr_dyn_prefix)
  USE w90_constants, only : dp, twopi, bohr
  use io_var, only : io_file_unit
  use io_var, only :  stdout
  use utility,   only : utility_cart_to_frac
  use espresso_dynamical_matrix, only : xq_irr, nq_irr
  implicit none
  logical :: exst
  integer :: input_p_unit
  integer :: nq1_, nq2_, nq3_
  integer :: i,j
  real(kind=dp)          :: celldm
  real(kind=dp)          :: xq_s(3), real_lattice(3,3)
  CHARACTER(LEN=*), intent(in)             :: ph_irr_dyn_prefix

  input_p_unit=io_file_unit()
! INQUIRE( FILE = TRIM(adjustl((ph_irr_dyn_prefix)))//'0', EXIST = exst )
! if(.not.exst) then
!    write(stdout,*) 'File ',TRIM(adjustl((ph_irr_dyn_prefix)))//'0' ,' is missing !'
!    write(stdout,*) 'I cannot continue'
!    stop
! endif
! 
!    write(stdout,*) 'File ',TRIM(adjustl((ph_irr_dyn_prefix)))//'0' ,' is missing !'
! stop
  open(unit=input_p_unit,file=trim(adjustl(ph_irr_dyn_prefix))//'0',status='unknown',form='formatted')
  
  read(input_p_unit,*) nq1_, nq2_, nq3_
  read(input_p_unit,*) nq_irr

  allocate( xq_irr(3,nq_irr) )
  
  do i=1,nq_irr
     read(input_p_unit,*) (xq_irr(j,i),j=1,3)
  enddo

  close(input_p_unit)

  !
  ! I convert xq_irr to cristalline coordinates
  !

  xq_irr=xq_irr*twopi/celldm/bohr
  do i=1,nq_irr
     call utility_cart_to_frac(xq_irr(:,i),xq_s,real_lattice)
     xq_irr(:,i)=xq_s(:)
  enddo
        

end subroutine read_ph_dynq0
