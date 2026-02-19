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

Module kq_points
  use w90_constants, only :dp
  logical                       :: lnkfs
  INTEGER                       :: nk_int, nq_int, nq, nk_int_ph, nk1ef, nk2ef, nk3ef, kdim1, kdim2, kdim3
  integer                       :: nk_tot_gen
  integer                       :: nq_rest
  integer, ALLOCATABLE          :: imap_par_q(:)
  REAL(kind=dp), ALLOCATABLE    :: xk_int(:,:),xk_int_ph(:,:)
  REAL(kind=dp), ALLOCATABLE    :: wk(:), wk_ph(:)
  REAL(kind=dp), ALLOCATABLE    :: xq_int(:,:),wq_int(:)
end Module kq_points

Module kq_points_photo
  use w90_constants, only :dp
  logical                       :: lnkfs_photo
  INTEGER                       :: nk_int_photo, nq_int_photo, nq_photo, nk_int_ph_photo, nk1ef_photo, nk2ef_photo, nk3ef_photo
  integer                       :: kdim1_photo, kdim2_photo, kdim3_photo
  integer                       :: nk_tot_gen_photo
  integer                       :: nq_rest_photo
  integer, ALLOCATABLE          :: imap_par_q_photo(:)
  REAL(kind=dp), ALLOCATABLE    :: xk_int_photo(:,:),xk_int_ph_photo(:,:)
  REAL(kind=dp), ALLOCATABLE    :: wk_photo(:), wk_ph_photo(:)
  REAL(kind=dp), ALLOCATABLE    :: xq_int_photo(:,:),wq_int_photo(:)
end Module kq_points_photo
