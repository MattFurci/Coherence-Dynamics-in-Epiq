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

module wannier_window
  use w90_constants, only :dp
  logical                       :: have_disentangled
  logical, allocatable          :: lwindow(:,:)
  integer                       :: num_wann,num_kpts,num_bands,num_exclude_bands 
  integer                       :: mp_grid(3)
  integer, allocatable          :: ndimwin(:)
  integer, allocatable          :: exclude_bands(:)  
  real(kind=dp)                 :: omega_invariant
  real(kind=dp), allocatable    :: eigval(:,:),kpt_all(:,:)
  real(kind=dp), allocatable    :: wannier_centres(:,:), wannier_spreads(:)
  COMPLEX(kind=dp), ALLOCATABLE :: u_matrix(:,:,:),u_matrix_q(:,:,:,:) !read from Wannier
  COMPLEX(kind=dp), ALLOCATABLE :: u_matrix_opt(:,:,:),u_matrix_q_opt(:,:,:,:) !read from Wannier
  COMPLEX(kind=dp), ALLOCATABLE :: u_opt(:,:,:),u_mat(:,:,:) !read from Wannier
  COMPLEX(kind=dp), ALLOCATABLE :: u_matrix_k_opt(:,:,:),u_matrix_k(:,:,:) !used in interpolate_opk
  REAL(kind=dp), ALLOCATABLE    :: eig_ham_wann(:,:)
  COMPLEX(kind=dp), ALLOCATABLE :: gw_R(:,:,:,:,:)     !fourier transform of gop 
  complex(kind=dp), ALLOCATABLE :: ham_r(:,:,:)      ! Hamiltonia in R space
  COMPLEX(kind=dp), ALLOCATABLE :: gop(:,:,:,:,:)      !g_matrix with only relevant bands

  real(kind=dp), public, save :: ws_distance_tol = 1.e-5_dp
  !! absolute tolerance for the distance to equivalent positions
  integer, public, save :: ws_search_size(3) = 2

end module wannier_window

