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


Program header_MPI_epsilon
  use parallel_var
  use io_var, only: stdout,file_in
  use w90_comms, only: comms_bcast

  implicit none
  include 'mpif.h'
  integer :: status ( MPI_STATUS_SIZE )
  integer :: info
  integer :: ndig,int_tmp

! ------------ Starting up all the tasks ---------------------------
       
  call mpi_init(info)
  if(info.ne.0)stop
  call mpi_comm_size(MPI_COMM_WORLD,nproc,info)
  if(info.ne.0)stop
  call mpi_comm_rank(MPI_COMM_WORLD,pe_id,info)
  if(info.ne.0)stop
  call mpi_barrier(MPI_COMM_WORLD,info)

  pe_id=pe_id+1
  
  !-----------------------------------------	
  ! parallel defaults
  !-----------------------------------------	

     ionode=.false.
  if(pe_id.eq.1) then
     ionode=.true.
     stdout=6
  else
     ionode=.false.
     stdout=117
     OPEN( UNIT = stdout, FILE = '/dev/null', STATUS = 'UNKNOWN', form='formatted' )
  endif

  !find number of digits                                           
  ndig = 1                                                         
  int_tmp = 1                                                      
  do while (nproc > int_tmp)                                       
    int_tmp = int_tmp * 10                                         
    ndig = ndig + 1                                                
  end do                                                           
                                                                   
  allocate(character(ndig)::nd_nmbr)                               
  allocate(character(ndig)::nd_str)                                
                                                                   
  WRITE( nd_fmt, '(A,I1,A,I1,A)' )'(I',ndig,".",ndig,")"           
  WRITE( nd_nmbr, nd_fmt ) pe_id                                   
  !                                                                
                                                                   
  
!  file_in='input_pe.'//trim(adjustl(nd_nmbr))
  !file_in='input_pe.d'
  if(ionode)then
    call input_from_file(file_in)
    stdout = 6
    !print*,file_in
  end if
  call comms_bcast(file_in,len(file_in))
  !write(6,*)pe_id,file_in
  call mpi_barrier(MPI_COMM_WORLD,info)


  call epsilon()

  call mpi_barrier(MPI_COMM_WORLD,info)
  call mpi_finalize(info)
 
end Program header_MPI_epsilon


