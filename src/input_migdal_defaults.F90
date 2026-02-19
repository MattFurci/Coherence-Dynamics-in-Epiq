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

subroutine input_migdal_defaults()
  use w90_constants, only : dp
  use migdal
  use input_param, only : prefix
  implicit none
  
  !
  ! defaults
  !

  use_matsubara_sym=.true.  
  alpha_mix_me=0.5
  Gap_init=5.0
  gap_threshold=0.5
  sigma_me=0.01
  mustar=-1.d0
  nitermax=100
  nmatsu=-64
  initialize='step'
  selfE_start_file=trim(adjustl(prefix))//'_ME_start.d'
  niter_dump_me_self=10
  ME_Fermi_thickness=10.0 * sigma_me
  read_saved_g2=.false.  


  
end subroutine input_migdal_defaults
