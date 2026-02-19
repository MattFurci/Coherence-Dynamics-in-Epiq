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


subroutine check_on_input_migdal(stdout)
  use w90_constants, only : dp
  use migdal
  use input_param, only : Fourier_interp_dyn
  
  implicit none
  integer :: stdout
  

  if(nmatsu.lt.1) then 
     write(stdout,*) 'nmatsu must be specified !'
     stop
  endif

  if(mustar.lt.0.d0) then 
     write(stdout,*) 'mustar must be specified !'
     stop
  endif

  initialize=trim(adjustl(initialize))

  if(initialize.ne.'step'.and.initialize.ne.'random'.and.initialize.ne.'from_file') then
     write(stdout,*) 'Choose proper initialization of the gap function'
     write(stdout,*) 'either random, step or from_file'
  endif

  if(Gap_init.lt.0.d0) then 
     write(stdout,*) 'Starting gap must be positive'
     stop
  endif


  if(alpha_mix_me.lt.1.d-6.or.alpha_mix_me.gt.1.d0) then
     write(stdout,*) ' 0 < alpha_mix_me < 1 otherwise nonsense'
     stop
  endif

  if(.not.Fourier_interp_dyn) then
     write(stdout,*) 'Migdal Eliashberg calculation requires Fourier_interp_dyn'
     stop
  endif


  if(niter_dump_me_self.lt.0) niter_dump_me_self=1

end subroutine check_on_input_migdal

