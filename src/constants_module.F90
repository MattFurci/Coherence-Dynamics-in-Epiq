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


!-*- mode: F90; mode: font-lock; column-number-mode: true -*-!

!module adapted from wannier90

module w90_constants

  implicit none

  private

  integer, parameter, public          :: dp = selected_real_kind(15,300)
  real(kind=dp), parameter, public    :: pi = 3.141592653589793238462643383279_dp
  real(kind=dp), parameter, public    :: twopi = 2*pi
  complex(kind=dp), parameter, public :: cmplx_i = (0.0_dp,1.0_dp)
  complex(kind=dp), parameter, public :: cmplx_0 = (0.0_dp,0.0_dp)
  complex(kind=dp), parameter, public :: cmplx_1 = (1.0_dp,0.0_dp)

  real(kind=dp), parameter, public :: bohr = 0.5291772108_dp

  real(kind=dp), parameter, public :: e0_SI = 8.8541878128e-12_dp

  real(kind=dp), parameter, public :: elem_charge_SI = 1.602176565e-19
  real(kind=dp), parameter, public :: elec_mass_SI = 9.10938291e-31
  real(kind=dp), parameter, public :: h_SI = twopi * 1.054571726e-34
  real(kind=dp), parameter, public :: hartree_SI = 4.3597447222071e-18
  real(kind=dp), parameter, public :: hbar_SI = 1.054571726e-34
  real(kind=dp), parameter, public :: hbar_evfs = hbar_SI / elem_charge_SI * 1.0e15
  real(kind=dp), parameter, public :: boltz_SI = 1.38064852e-23
  real(kind=dp), parameter, public :: c_SI = 2.99792458E+8_DP    ! m sec^-1
  real(kind=dp), parameter, public :: Ryd2eV = elec_mass_SI*elem_charge_SI**3 /(e0_SI**2 * 8 * h_SI**2)
  real(kind=dp), parameter, public :: au_sec = h_SI / twopi / HARTREE_SI
  real(kind=dp), parameter, public :: au_ps = au_sec * 1.0E+12_DP
  real(kind=dp), parameter, public :: au_terahertz = au_ps
  real(kind=dp), parameter, public :: Ry2THz = 1.0_DP / au_terahertz / (2.0_dp * twopi)
  real(kind=dp), parameter, public :: Ryd2cm_1 = 1.E+10_DP * Ry2THz / C_SI
  real(kind=dp), parameter, public :: ev2cm_1 = Ryd2cm_1 / Ryd2eV
  real(kind=dp), parameter, public :: ev2kelvin = elem_charge_SI/boltz_SI

  real(kind=dp), parameter, public    :: eps2  = 1.0e-2_dp
  real(kind=dp), parameter, public    :: eps5  = 1.0e-5_dp
  real(kind=dp), parameter, public    :: eps6  = 1.0e-6_dp
  real(kind=dp), parameter, public    :: eps7  = 1.0e-7_dp
  real(kind=dp), parameter, public    :: eps8  = 1.0e-8_dp
  real(kind=dp), parameter, public    :: eps10 = 1.0e-10_dp
  real(kind=dp), parameter, public    :: amconv = 911.4442421_dp  !this is amu_ry in QE

end module w90_constants
