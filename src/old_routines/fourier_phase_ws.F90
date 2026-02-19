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

subroutine fourier_phase_ws(k_int, irvec, ndegen,nrpts,Fphase)
  use w90_constants, only : dp,twopi
  use w90_ws_distance, only: irdist_ws, wdist_ndeg, ws_translate_dist
  use wannier_window, only:  num_wann, num_kpts
  use input_param, only: use_ws_distance



  implicit none
  integer :: nrpts,ir
  integer           :: i,j, kind,n,nmod
  integer :: irvec(3,3*num_kpts),ndegen(3*num_kpts)

  integer          :: ideg
  real(kind=dp)    :: rdotk
  real(kind=dp) :: k_int(3)

  complex(kind=dp) :: Fphase(nrpts)

  !kind.eq.1 == r--->k
  if (use_ws_distance)  then! [lp] Shift the WF to have the minimum distance IJ, see also ws_distance.F90
    !CALL ws_translate_dist(nrpts, irvec,.true.)
    CALL ws_translate_dist(nrpts, irvec)
    do ir = 1, nrpts
      do i = 1, num_wann
        do j = 1, num_wann
          do ideg = 1, wdist_ndeg(i, j, ir)
            rdotk = twopi*dot_product(k_int(:), real(irdist_ws(:, ideg, i, j, ir), dp))
            Fphase(ir) = cmplx(cos(rdotk), sin(rdotk), dp)/real(ndegen(ir)*wdist_ndeg(i, j, ir), dp)
            !do n = 1, nmod
              !Ok(i, j, n) = Ok(i, j, n) + Fphase*Or(i, j,n, ir)
            !enddo
          enddo
        enddo
      enddo
    enddo
  else  ! [lp] Original code, without IJ-dependent shift:
    do ir = 1, nrpts
      rdotk = twopi*dot_product(k_int(:), irvec(:, ir))
      Fphase(ir) = cmplx(cos(rdotk), sin(rdotk), dp)/real(ndegen(ir), dp)
      !do n = 1, nmod
        !Ok(:, :, n) = Ok(:, :, n) + Fphase*Or(:, :,n, ir)
      !enddo
    enddo
  endif

end subroutine fourier_phase_ws
