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

subroutine wannier_report(real_lattice, recip_lattice, num_bands, num_wann, num_kpts, &
     have_disentangled, omega_invariant, wannier_centers, wannier_spreads, stdout)
  use w90_constants, only :dp
  logical, intent(in)             :: have_disentangled
  integer, intent(in)             :: num_bands, num_wann, num_kpts,stdout
  real(kind=dp), intent(in)       :: omega_invariant
  real(kind=dp), intent(in)       :: real_lattice(3,3), recip_lattice(3,3)
  real(kind=dp), intent(in)       :: wannier_centers(3,num_wann), wannier_spreads(num_wann)
  ! internal
  integer :: i
 
  write(stdout,*)
  write(stdout,*) 'From  Wannier Interpolation File '
  write(stdout,*) '---------------------------------'
  write(stdout,*)
  write(stdout,'(2x,a21)') 'Lattice Vectors (Ang)'
  write(stdout,*)
  write(stdout,101) 'a_1',(real_lattice(1,i), i=1,3)
  write(stdout,101) 'a_2',(real_lattice(2,i), i=1,3)
  write(stdout,101) 'a_3',(real_lattice(3,i), i=1,3)
  write(stdout,*)
  write(stdout,'(2x,a33)') 'Reciprocal-Space Vectors (Ang^-1)'
  write(stdout,*)
  write(stdout,101) 'b_1',(recip_lattice(1,i), i=1,3)
  write(stdout,101) 'b_2',(recip_lattice(2,i), i=1,3)
  write(stdout,101) 'b_3',(recip_lattice(3,i), i=1,3)
  write(stdout,*)
  write(stdout,'("  Number of bands in QE calculation=",1I4)') num_bands 
  write(stdout,'("  Number of wannier functions=",1I4)') num_wann 
  write(stdout,'("  Number of k-points for wannierization=",1I4)') num_kpts
  if(have_disentangled) then
     write(stdout,*) ' Disentanglement performed'
  else
     write(stdout,*) ' No Disentanglement'
  endif
   write(stdout,'("  Omega_I=",1F12.8)') omega_invariant
   write(stdout,*)
   write(stdout,*) ' Coordinate of Wannier centres and spreads '
   do i=1,num_wann
      write(stdout,'("  wfc #", 1I4, "   [ ",3F12.8," ]  sprd=",1F12.8)') i, wannier_centers(1,i), &
           wannier_centers(2,i), wannier_centers(3,i), wannier_spreads(i)
   enddo
    write(stdout,*)
    write(stdout,*)

101 format(2x,a3,2x,3F11.6)

 end subroutine wannier_report

subroutine elphmat_q_report(xq, nel_r, nat, ntyp, ityp, celldm, atm, amass, tau, stdout)
  use w90_constants, only :dp, amconv, bohr
  implicit none
  integer, intent(in) :: nat, ntyp, stdout
  integer, intent(in) :: ityp(ntyp)
  real(kind=dp), intent(in) :: nel_r
  real(kind=dp), intent(in) :: celldm(6), xq(3), amass(ntyp),tau(3,nat)
  CHARACTER(LEN=3), intent(in) :: atm(ntyp)
! internal
  integer :: i,j

  write(stdout,*)
  write(stdout,*) 'From EP matrix element :'
  write(stdout,*) '---------------------------------'
  write(stdout,*)
  write(stdout,*) 'cell dimension parameters from QE '
  write(stdout,*)
  write(stdout,'(6f12.6)') (celldm(i),i=1,6) 
  write(stdout,*)
  write(stdout,*) 'Wannier interpolation at phonon momentum (reduced units):'
  write(stdout,*)
  write(stdout,'("   q=(",3F16.8," )")') xq(1), xq(2),xq(3)
  write(stdout,*)
  write(stdout,'(" Number of electrons in QE is=",1f12.6)') nel_r
  write(stdout,*)
  write(stdout,*) 'Atom,    Mass,       Position (Angstrom)'
  write(stdout,*)
  do i=1,nat
     write(stdout,102) atm(ityp(i)), amass(ityp(i))/amconv, &
          (tau(j,i)*celldm(1)*bohr,j=1,3)
!     write(stdout,*) atm(ityp(i)), amass(ityp(i))/amconv, &
!          (tau(j,i)*celldm(1)*bohr,j=1,3)
  enddo
  write(stdout,*)
  write(stdout,*)

102 format(1x,A3,1f12.4, 3f16.8)

end subroutine elphmat_q_report
