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

Module espresso_dynamical_matrix
  use w90_constants, only :dp
  logical                           :: noncolin, lborn
  integer                           :: nat,ntyp,ibrav,nqs, nmodes, nspin
  integer                           :: nq_irr, nR
  INTEGER, allocatable              :: ityp(:)
  INTEGER                           :: nbnd_min,nbnd_max !minimal and maximal band in PH
  real(kind=dp)                     :: at(3,3), bg(3,3), celldm(6) ,xq_s(3), xq_r(3)
  REAL(kind=dp), allocatable        :: tau(:,:),amass(:),xq(:,:),xq_irr(:,:), force_c(:,:,:),gridR(:,:)
  REAL(kind=dp), allocatable        :: xq_tpiba_pw(:,:)
  REAL(kind=dp), allocatable        :: w2(:,:),omega_ph(:,:), xk_r(:,:)   !tirare fuori
  COMPLEX(kind=dp), allocatable     :: phi(:,:,:,:)
  COMPLEX(kind=dp), allocatable     :: nonanal_dyn_s(:,:,:),nonanal_dyn_ph(:,:),nonanal_dyn_NA(:,:,:,:)
  COMPLEX(kind=dp), allocatable     :: nonanal_dyn(:,:),dyn_extr(:,:)
  COMPLEX(kind=dp), allocatable     :: phi_q(:,:,:,:,:),phi_nonanal(:,:,:,:,:)
  COMPLEX(kind=dp), ALLOCATABLE     :: g_matrix(:,:,:,:,:) !read from PH
  CHARACTER(LEN=3),allocatable      :: atm(:)
  CHARACTER(LEN=9)                  :: symm_type
end Module espresso_dynamical_matrix

Module photo_dynamical_matrix
  use w90_constants, only :dp
  logical                           :: noncolin_photo, lborn_photo
  integer                           :: nat_photo,ntyp_photo,ibrav_photo,nqs_photo, nmodes_photo, nspin_photo
  integer                           :: nq_irr_photo, nR_photo
  INTEGER, allocatable              :: ityp_photo(:)
  INTEGER                           :: nbnd_min_photo,nbnd_max_photo !minimal and maximal band in PH
  real(kind=dp)                     :: at_photo(3,3), bg_photo(3,3), celldm_photo(6) ,xq_s_photo(3), xq_r_photo(3)
  REAL(kind=dp), allocatable        :: tau_photo(:,:),amass_photo(:),xq_photo(:,:),xq_irr_photo(:,:), force_c_photo(:,:,:),gridR_photo(:,:)
  REAL(kind=dp), allocatable        :: xq_tpiba_pw_photo(:,:)
  REAL(kind=dp), allocatable        :: w2_photo(:,:),omega_ph_photo(:,:), xk_r_photo(:,:)   !tirare fuori
  COMPLEX(kind=dp), allocatable     :: phi_photo(:,:,:,:)
  COMPLEX(kind=dp), allocatable     :: nonanal_dyn_s_photo(:,:,:),nonanal_dyn_ph_photo(:,:),nonanal_dyn_NA_photo(:,:,:,:)
  COMPLEX(kind=dp), allocatable     :: nonanal_dyn_photo(:,:),dyn_extr_photo(:,:)
  COMPLEX(kind=dp), allocatable     :: phi_q_photo(:,:,:,:,:),phi_nonanal_photo(:,:,:,:,:)
  COMPLEX(kind=dp), ALLOCATABLE     :: g_matrix_photo(:,:,:,:,:) !read from PH
  CHARACTER(LEN=3),allocatable      :: atm_photo(:)
  CHARACTER(LEN=9)                  :: symm_type_photo
end Module photo_dynamical_matrix

Module symmetry
  use w90_constants, only :dp
  integer       :: nsym,imq
  integer       :: invs(48),isq(48),s(3,3,48)
  real(kind=dp), allocatable ::  rtau(:,:,:)
  real(kind=dp) :: sxq(3,48)
  REAL (DP) :: sr (3,3,48)               ! symmetry matrices, in cartesian axis
  CHARACTER(len=45) ::  sname(48)        ! name of the symmetries
  INTEGER :: ftau(3,48)                  ! fractional translations, in FFT coordinates
  REAL (DP) :: ft (3,48)                 ! fractional translations, in crystal axis
  INTEGER, ALLOCATABLE :: irt(:,:)       ! symmetric atom for each atom and sym.op.
  INTEGER :: t_rev(48) = 0               ! time reversal flag, for noncolinear magnetism
  LOGICAL :: time_reversal=.true.        ! if .TRUE. the system has time reversal symmetry
  REAL (DP) :: accep = 1.0d-5            ! initial value of the acceptance threshold (eqvect)
end Module symmetry

Module symmetry_q
  use w90_constants, only :dp
  integer, allocatable       ::  nqs_q(:)
  integer,allocatable        ::  nsym_q(:),imq_q(:)
  integer, allocatable       ::  invs_q(:,:),isq_q(:,:),s_q(:,:,:,:)
  integer, allocatable       ::  irt_q(:,:,:)
  real(kind=dp), allocatable ::  rtau_q(:,:,:,:)
  real(kind=dp), allocatable ::  sxq_q(:,:,:)
  INTEGER                    ::  nsymq
  LOGICAL                    ::  minusq,     &! if .TRUE. there is the symmetry sending q<->-q
                                 invsymq      ! if .TRUE. the small group of q has inversion
  INTEGER                    ::  nqq,        &! degeneracy of the star of q
                                 isq (48),   &! index of q in the star for a given sym
                                 imq          ! index of -q in the star (0 if not present)
  REAL(DP)                   ::  sxq (3, 48)  ! list of vectors in the star of q
  real(kind=dp), allocatable ::  rtau(:,:,:)
end Module symmetry_q
