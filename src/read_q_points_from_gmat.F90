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

subroutine read_q_points_from_gmat(nq,xq,celldm,prefix,stdout)
  use w90_constants, only : dp
  use io_var, only : io_file_unit,ios,error
  use utility, only : define_band_string
  use input_param, only : elphmat_dir,fet
  integer, INTENT(IN) :: nq, stdout
  real(kind=dp), INTENT(OUT) :: xq(3,nq), celldm(6)
  CHARACTER(len=20), INTENT(in)             :: prefix
  ! internal
  logical :: ldummy
  integer                 :: iqph, lstr_j, iounit, idummy
  real(kind=dp)           :: xq_r(3),rdummy
  CHARACTER(len=3)        :: band_i
  CHARACTER(len=256)        :: fname


  iqph=1
  
  call define_band_string(iqph,band_i,lstr_j)

  iounit=io_file_unit()

  fname = trim(adjustl(elphmat_dir))//trim(adjustl(prefix))//'_elph.mat.q_'//band_i(1:lstr_j)
  open(unit=iounit,file=trim(adjustl(fname)),status='unknown',form='unformatted',IOSTAT=ios) 

  if(ios.ne.0) call error('io_matelem','error opening '//fname,1)

  REWIND (iounit)

  READ (iounit) (xq(j,iqph),j=1,3)

  if (.not.fet) READ(iounit) ldummy, idummy, ldummy
  READ (iounit) rdummy

  READ (iounit) idummy, idummy, idummy !nbnd_r = total number of bands in pw
  READ (iounit) idummy, idummy, idummy, idummy

  READ (iounit) idummy,(celldm(j),j=1,6)

  close(iounit)

  do iqph=2,nq
     call define_band_string(iqph,band_i,lstr_j)
     !     write(stdout,*) '++++++++++++++++++++'
     !     write(stdout,*) 'Reading file ... ',trim(adjustl(prefix))//'_elph.mat.q'//band_i(1:lstr_j)
     iounit=io_file_unit()
     fname = trim(adjustl(elphmat_dir))//trim(adjustl(prefix))//'_elph.mat.q_'//band_i(1:lstr_j)
     open(unit=iounit,file=trim(adjustl(fname)),status='unknown',form='unformatted',IOSTAT=ios) 
     if(ios.ne.0) call error('io_matelem','error opening '//fname,1)
     REWIND (iounit)
     READ (iounit) (xq(j,iqph),j=1,3)
     
     close(iounit)
  enddo

  !
  ! I should probably add here a check to see if the momenta are
  !    not equivalent
  !
  return
end subroutine read_q_points_from_gmat







