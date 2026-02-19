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

Module cpu_timing
  use w90_constants, only :dp
  REAL(KIND=DP)                 :: time_dis_gop(2), &!time_disentanglement gop
       time_dis_H(2), &!time_disentanglement H
       time_k2r_g(2), &!time fft k-> r for g
       time_k2r_H(2), &!time fft k-> r for H
       time_efermi(2), &!time for calculating e_fermi on nk_int
       time_read_dynmat(2), &!time in reading dynamical matrices,
       time_interpolate(2), &!time in interpolation
       time_transf_g(2),    &!time in g-basis transformation
       time_lwcalc(2),    &!time in linewidth calculation
       time_nonanaldyn(2), &!time in nonanal dyn calculation
       time_fft_r2k_int(2),   &!time in going from R to k_int 
       time_get_Uint(2),     &! time in get_uint
       time_UgU(2),          & !time in the product U*g*U
       time_all(2),           &   !total time for interpolation
       time_res_kernel(2),    &  !time in calculation of the resonant kernel
       time_exponentials(2),  &    !time spent in calculating exponentials
       time_matrix_vector(2), &     !time spent in zgemv
       time_identify_kpq(2),  &  ! time spent in calculating map k+q ->k in Migdal-Eliashberg
       time_me_loop(2),       &   ! Time spent in migdal-eliashberg operations
       time_rates(2)        ! Time spent in calculating rates

contains



subroutine time_report_kq(calculation,stdout)
  use w90_constants, only :dp
  use parallel_var, only : nproc, find_max_over_proc
  IMPLICIT NONE
  !include 'mpif.h'
  integer :: stdout
  character(len=30)             :: calculation
  real(kind=dp) :: time_max

 
  call find_max_over_proc(time_max,time_read_dynmat(2)) 


  write(stdout,*) 
  write(stdout,*) '-------------------------------------'
  write(stdout,*) '               TIMING                '
  write(stdout,*) '-------------------------------------'
  write(stdout,*) 
  write(stdout,'(3x,a,f13.7,a)') 'Elapsed time in reading / interpolating dyn_mat is ', &
       time_max,' secs.'
     
  write(stdout,*)

  call find_max_over_proc(time_max,time_interpolate(2)) 

  write(stdout,'(3x,a,f13.7,a)') 'Elapsed time in interpolating matrix elements is ', &
       time_max,' secs.'
#ifdef TIMING  
  write(stdout,*) '  of which: '

  call find_max_over_proc(time_max,time_fft_r2k_int(2)) 

  write(stdout,'(6x,a,f13.7,a)') 'Elapsed time in fft_r2k is', time_max&
       ,' secs.'

  call find_max_over_proc(time_max,time_get_Uint(2)) 

  write(stdout,'(6x,a,f13.7,a)') 'Elapsed time in get_Uint is', time_max&
       ,' secs'

  call find_max_over_proc(time_max,time_UgU(2)) 

  write(stdout,'(6x,a,f13.7,a)') 'Elapsed time in UgU is',time_max &
       ,' secs'

  if(calculation.eq.'resonant_raman') then
     call find_max_over_proc(time_max,time_exponentials(2)) 
     write(stdout,'(6x,a,f13.7)') 'Elapsed time in calculating exp is ',time_max
     call find_max_over_proc(time_max,time_matrix_vector(2)) 
     write(stdout,'(6x,a,f13.7)') 'Elapsed time in matrix vectors before get_Uint',time_max
  endif
#endif

  call find_max_over_proc(time_max,time_transf_g(2)) 
  write(stdout,*) 
  write(stdout,'(3x,a,f13.7,a)') 'Elapsed time in g basis transformation ',&
       time_max,' secs'

  if(calculation.eq.'ph_linewidth') then
    call find_max_over_proc(time_max,time_lwcalc(2)) 
     write(stdout,'(3x,a,f13.7,a)') 'Elapsed time in linewidth calculation ',&
          time_max,' secs.'
   elseif(calculation.eq.'el_relaxation') then
    write(stdout,'(3x,a,f13.7,a)') 'Elapsed time in electron relaxation calculation ',&
         time_max,' secs.'
  elseif(calculation.eq.'phonon_frequency') then
     call find_max_over_proc(time_max,time_nonanaldyn(2)) 
     write(stdout,'(3x,a,f13.7,a)') 'Elapsed time in calculation on non-analytical dynmat ',&
          time_max, ' secs'
  elseif(calculation.eq.'resonant_raman') then
     call find_max_over_proc(time_max,time_res_kernel(2)) 
     write(stdout,'(3x,a,f13.7,a)') 'Elapsed time in calculation of the resonant Kernel', &
          time_max,  'secs'
     elseif(calculation.eq.'migdal_eliashberg') then
     call find_max_over_proc(time_max,time_me_loop(2)) 
     write(stdout,'(3x,a,f13.7,a)') 'Elapsed time in migdal-eliashberg loop (no g calc.)', &
          time_max, 'secs'
  endif

  call find_max_over_proc(time_max,time_all(2)) 
  write(stdout,*) 
  write(stdout,'(3x,a,f13.7,a)') '===> TOTAL ELAPSED TIME (without init.)=',time_max,' secs.'
  write(stdout,*) 

end subroutine time_report_kq



end Module cpu_timing
