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

module parallel_var
  use w90_constants, only :dp
  implicit none
  integer :: nproc,pe_id,last_index(3)=-1
  integer, allocatable :: irecvbuf(:), idispls(:)
  character (len=:), allocatable :: nd_nmbr 
  character (len=:), allocatable :: nd_str 
  character (len=(6)):: nd_fmt

  INTEGER, ALLOCATABLE :: idx_k_pp(:),idx_k2_pp(:), idx_q_pp(:)

  LOGICAL ::       ionode  
  real(dp) :: loop_time(3,2)=0.0

  public :: find_max_over_proc, parallelize_index_array


  contains



  subroutine find_max_over_proc(maxvalue, value)
  use w90_constants, only : dp
  implicit none
  include 'mpif.h'
  integer       :: ios
  real(kind=dp) :: maxvalue, value
  real(kind=dp), allocatable :: array(:)

  allocate(array(nproc))

  ios=0
  call MPI_ALLGATHER(value,1,MPI_DOUBLE_PRECISION,array,1,MPI_DOUBLE_PRECISION,MPI_COMM_WORLD,ios)
  if(ios.ne.0) then
      write(6,*) 'Problem in mpi_allgather of find_max_over_proc'
  endif
 
  maxvalue=maxval(array)

  deallocate(array) 
  return
  end subroutine find_max_over_proc
  

  subroutine parallelize_index_array(npts,k_index)

    IMPLICIT none

    INTEGER                 :: npts
    INTEGER                 ::  i,j
    INTEGER, ALLOCATABLE    :: k_index(:)

    integer :: ratio, remainder

    ratio = npts/nproc
    remainder = MOD(npts, nproc)

    if(allocated(k_index))deallocate(k_index)
    do j = 0, nproc - 1
      if(j.eq.(pe_id-1)) then
        if (j < remainder) then
          allocate(k_index(ratio + 1))
          do i=1,ratio + 1
            k_index(i)=j*(ratio+1) + i 
          enddo
        else
          allocate(k_index(ratio))
          do i=1,ratio 
            k_index(i)=remainder*(ratio + 1) + (j - remainder)*ratio + i 
          enddo
        end if
      end if
    end do


  end subroutine parallelize_index_array


  subroutine serialize_index_array(npts,k_index)
    IMPLICIT none
    INTEGER                 :: npts,iq
    INTEGER, ALLOCATABLE    :: k_index(:)

    if(allocated(k_index))deallocate(k_index)
    allocate(k_index(npts))
    do iq=1,npts
      k_index(iq)=iq
    end do
  end subroutine serialize_index_array

     
  subroutine  best_parall_k_VS_q(parallel_on_k,nq_int,q_index,nk_int,k_index,&
      nk_int2,k_index2,force_q)
     ! choosing the best parallelization
     use io_var,only:stdout
    IMPLICIT none
    LOGICAL                 :: parallel_on_k,force_q_def
    INTEGER                 :: nq_int,nk_int
    INTEGER, ALLOCATABLE    ::  q_index(:),k_index(:)
    INTEGER             ,optional    :: nk_int2
    INTEGER, ALLOCATABLE,optional    :: k_index2(:)
    LOGICAL             ,optional    :: force_q

    force_q_def=.false.
    if(present(force_q))force_q_def=force_q

    if((nq_int>=nk_int).or.force_q_def)then
      call parallelize_index_array(nq_int,q_index)
      parallel_on_k=.false.
      if(present(nk_int2))&
        call serialize_index_array(nk_int2,k_index2)
      call serialize_index_array(nk_int,k_index)
      write(stdout,'(5x,a)') 'Parallelized over q'
    else
      call serialize_index_array(nq_int,q_index)
      parallel_on_k=.true.
      if(present(nk_int2))&
        call parallelize_index_array(nk_int2,k_index2)
      call parallelize_index_array(nk_int,k_index)
      write(stdout,'(5x,a)') 'Parallelized over k'
    end if

  end subroutine best_parall_k_VS_q

  subroutine loop_percentage(loopname,index,npts,iloop_in)

    use io_var, only : io_time,stdout
    !use input_param,only:verbosity
    IMPLICIT none
    INTEGER                 :: npts,index, iloop,l,sec,mins,eta_s,eta_m,sec_tot,mins_tot
    INTEGER ,optional     ::iloop_in
    real                 :: real_tmp
    CHARACTER(len=*)             :: loopname

    iloop=1
    if (present(iloop_in)) iloop=iloop_in

    if(index.eq.1)then
      !if(verbosity.eq.'high')&
        !WRITE(stdout,'(9x,a," inizialized on ", i2 )') trim(loopname),iloop
      loop_time(iloop,1)=io_time()
      last_index(iloop) = -1
    end if 

    loop_time(iloop,2)=io_time()

    l=int(index*100./npts)
    real_tmp = (loop_time(iloop,2)-loop_time(iloop,1))
    !print*,real_tmp,l,last_index(iloop),index
    if((l.gt.0).and.(last_index(iloop).lt.0) )then
      ! if((l.lt.100).and.(l.gt.0).and.(last_index(iloop).lt.0) )then
      real_tmp = (loop_time(iloop,2)-loop_time(iloop,1))

      mins = int(real_tmp/60)
      sec = MODULO( int(real_tmp),60)

      mins_tot = int(real_tmp*100/60/l)
      sec_tot = MODULO( int(real_tmp*100/l),60)
      eta_m = int(real_tmp*99/60/l)
      eta_s = MODULO( int(real_tmp*99/l),60)
      if(real_tmp*npts/index.gt.1)then
          ! if( mins.gt.0)then
        WRITE(stdout,'(9x,a,1x,I3,3(a,I5,a,I2,a) )') trim(loopname),&
          l*1,'% - Elapsed: ',mins,'m', sec,'s',&
          ' - ETA: ', eta_m,'m',eta_s,'s',&
          ' - Tot: ', mins_tot,'m',sec_tot,'s'
      endif
      last_index(iloop) = last_index(iloop) + 1
    end if



    l=int(index*10./npts)
    !if( (l.gt.last_index(iloop)) .and. (l.gt.0)  )then
    if( (l.lt.10).and.(l.gt.last_index(iloop)) .and. (l.gt.0)  )then
      real_tmp = (loop_time(iloop,2)-loop_time(iloop,1))
      mins = int(real_tmp/60)
      sec = MODULO( int(real_tmp),60)

      mins_tot = int(real_tmp*10/60/l)
      sec_tot = MODULO( int(real_tmp*10/l),60)
      eta_m = int(real_tmp*(10-l)/60/l)
      eta_s = MODULO( int(real_tmp*(10-l)/l),60)
      !if(mins .gt.1)then
      if(real_tmp*npts/index.gt.1)then
        WRITE(stdout,'(9x,a,1x,I3,3(a,I5,a,I2,a) )') trim(loopname),&
          l*10,'% - Elapsed: ',mins,'m', sec,'s',&
          ' - ETA: ', eta_m,'m',eta_s,'s',&
          ' - Tot: ', mins_tot,'m',sec_tot,'s'
      endif
      !endif
      last_index(iloop) = last_index(iloop) + 1
    end if

    l=int(index*100./npts)
    if( (l.eq.100) )then
      real_tmp = (loop_time(iloop,2)-loop_time(iloop,1))
      mins = int(real_tmp/60)
      sec = MODULO( int(real_tmp),60)
      eta_m = 0
      eta_s = 0
      WRITE(stdout,'(9x,a,1x,I3,a,I5,a,I2,a)') trim(loopname),&
        100,'% - Total time: ',mins,'m',  sec,'s'
    end if

    flush(stdout)


  end subroutine loop_percentage





end module
