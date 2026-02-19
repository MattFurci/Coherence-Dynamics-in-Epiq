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


module migdal
  use w90_constants, only : dp
  logical :: use_matsubara_sym
  logical :: read_saved_g2
  integer :: nmatsu, nitermax, niter_dump_me_self
  real(kind=dp) :: Gap_init, gap_threshold, sigma_me
  real(kind=dp) :: mustar, alpha_mix_me
  real(kind=dp) :: ME_Fermi_thickness
  real(kind=dp), allocatable :: om_matsu(:)
  complex(kind=dp), allocatable :: z_new(:,:,:), z_old(:,:,:)
  complex(kind=dp), allocatable :: gap_new(:,:,:), gap_old(:,:,:)
  character(LEN=20) :: initialize
  character(LEN=256) :: selfE_start_file

  namelist / input_migdal / Gap_init, gap_threshold, sigma_me, nmatsu, initialize, &
        alpha_mix_me, nitermax, mustar, use_matsubara_sym, selfE_start_file ,&
        niter_dump_me_self, ME_Fermi_thickness, read_saved_g2
end module migdal
