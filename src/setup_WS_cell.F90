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

subroutine setup_WS_cell()
  USE io_var, only : stdout
  use wannier_window, only : num_kpts, num_wann, mp_grid, kpt_all
  use computing_var, only: irvec,ndegen,irvec_q,ndegen_q,&
    nrpts,nrpts_q,kpt_latt
  use control_flags, only: have_gamma,count_pts,count_pts_q
  use input_param, only:real_lattice, recip_lattice,&
    real_metric,recip_metric, mp_grid_q
  use kq_points, only : nq
  use utility, only : utility_metric
  implicit none

  integer :: k


  have_gamma=.false.
  do k=1,num_kpts
    if (all(kpt_latt(:,k)<0.000001)) have_gamma=.true.       
  end do
  if(.not. have_gamma) then
    write(stdout,'(1x,a)') '!!!! Kpoint grid does not include Gamma. '
    write(stdout,'(1x,a)') 'Interpolation may be incorrect. !!!!'
  endif


  allocate(irvec(3,3*num_kpts),irvec_q(3,3*nq))  
  allocate(ndegen(3*num_kpts),ndegen_q(3*nq))   

  !
  ! Find the number of points in the Wigner-Seitz cell (k_mesh)
  !

  call utility_metric(real_lattice,recip_lattice,real_metric,recip_metric)

  count_pts=.true.

  call wigner_seitz_copy(nrpts,num_kpts,ndegen,irvec,mp_grid,real_metric,count_pts)

  ! Set up the wigner_seitz vectors and transform Hamiltonian to WF basis

  count_pts=.false.
  call wigner_seitz_copy(nrpts,num_kpts,ndegen,irvec,mp_grid,real_metric,count_pts)

  !
  ! Find the number of points in the Wigner-Seitz cell (q mesh)
  !

  count_pts_q=.true.

  call wigner_seitz_copy(nrpts_q,nq,ndegen_q,irvec_q,mp_grid_q,real_metric,count_pts_q)


  ! Set up the wigner_seitz vectors and transform Hamiltonian to WF basis

  count_pts_q=.false.
  call wigner_seitz_copy(nrpts_q,nq,ndegen_q,irvec_q,mp_grid_q,real_metric,count_pts_q)

end subroutine setup_WS_cell 
