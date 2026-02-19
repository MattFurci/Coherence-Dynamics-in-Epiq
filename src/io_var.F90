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


Module io_var
  use w90_constants, only :dp
  implicit none
  CHARACTER(len=256)             :: tmp_dir
  CHARACTER(len=999)             :: err_str
  character (len=30) :: file_in 
  logical ::exst
  integer :: stdout,io_level=1
  integer ::info,ios
  integer :: input_p_unit

  character(len=50), public, save :: seedname
  integer, parameter, public :: maxlen = 120  ! Max column width of input file
  logical, public, save           :: post_proc_flag  ! Set post_processing from cmd line

  type timing_data
     integer :: ncalls           
     real(kind=DP) :: ctime      
     real(kind=DP) :: ptime     
     character(len=60) :: label      
  end type timing_data

  integer, parameter :: nmax = 100
  type(timing_data) :: clocks(nmax)
  integer, save     :: nnames=0


  public :: io_stopwatch
  public :: io_print_timings
  public :: io_get_seedname
  public :: io_time
  public :: io_date
  public :: io_error
  public :: io_file_unit
  public :: error
  contains

  !==================================================================!
  subroutine io_stopwatch(tag,mode)
  !==================================================================!
  ! Stopwatch to time parts of the code                              !
  !==================================================================!

    implicit none

    character(len=*), intent(in) :: tag
    integer, intent(in)          :: mode

    integer :: i
    real(kind=dp) :: t
    
    call cpu_time(t)

    select case (mode)

       case (1)

          do i=1,nnames
             if (clocks(i)%label .eq. tag) then
                clocks(i)%ptime  = t
                clocks(i)%ncalls = clocks(i)%ncalls + 1
                return
             endif
          enddo

          nnames = nnames + 1
          if (nnames.gt.nmax) call io_error('Maximum number of calls to io_stopwatch exceeded')

          clocks(nnames)%label = tag
          clocks(nnames)%ctime = 0.0_dp
          clocks(nnames)%ptime = t
          clocks(nnames)%ncalls = 1

       case (2)

          do i=1,nnames
             if (clocks(i)%label .eq. tag) then
                clocks(i)%ctime = clocks(i)%ctime + t - clocks(i)%ptime
                return
             endif
          end do

          write(stdout,'(1x,3a)') 'WARNING: name = ',trim(tag),' not found in io_stopwatch' 

       case default

          write(stdout,*) ' Name = ',trim(tag),' mode = ',mode
          call io_error('Value of mode not recognised in io_stopwatch')

    end select

    return

  end subroutine io_stopwatch


  !==================================================================!
  subroutine io_print_timings()
  !==================================================================!
  ! Output timing information to stdout
  !==================================================================!

    implicit none

    integer :: i

    write(stdout,'(/1x,a)') '*===========================================================================*'
    write(stdout,'(1x,a)')  '|                             TIMING INFORMATION                            |'
    write(stdout,'(1x,a)')  '*===========================================================================*'
    write(stdout,'(1x,a)')  '|    Tag                                                Ncalls      Time (s)|'    
    write(stdout,'(1x,a)')  '|---------------------------------------------------------------------------|'    
    do i=1,nnames
       write(stdout,'(1x,"|",a50,":",i10,4x,f10.3,"|")') &
            clocks(i)%label,clocks(i)%ncalls,clocks(i)%ctime 
    enddo
    write(stdout,'(1x,a)')  '*---------------------------------------------------------------------------*'
    
    return

  end subroutine io_print_timings


    !==================================================================!
       subroutine io_get_seedname (  )
    !==================================================================!
    !                                                                  !
    ! Get the seedname from the commandline                            !
    ! Note iargc and getarg are not standard                           !
    ! Some platforms require them to be external or provide            !
    ! equivalent routines. Not a problem in f2003!                     !
    !===================================================================  


#ifdef NAG
    USE F90_UNIX_ENV, ONLY : IARGC,GETARG
#endif

         implicit none

         integer :: num_arg
#ifndef NAG
    integer :: iargc
#endif
         character(len=50) :: ctemp 

         post_proc_flag=.false.

         num_arg=iargc()
         if (num_arg==0) then
            seedname='wannier'
         elseif (num_arg==1) then
            call getarg(1,seedname)
            if( index(seedname,'-pp')>0 ) then
               post_proc_flag=.true.
               seedname='wannier'
            end if
         else
            call getarg(1,seedname)
            if( index(seedname,'-pp')>0 ) then
               post_proc_flag=.true.
               call getarg(2,seedname)
            else
               call getarg(2,ctemp)
               if( index(ctemp,'-pp')>0 ) post_proc_flag=.true.
            end if

         end if

       end subroutine io_get_seedname



    !==================================================================!
       subroutine io_error ( error_msg )
    !==================================================================!
    !                                                                  !
    ! Aborts giving error message                                      !
    !                                                                  !
    !===================================================================  

         implicit none
         character(len=*), intent(in) :: error_msg

         write(stdout,*)  'Exiting.......' 
         write(stdout, '(1x,a)') trim(error_msg)
         
         close(stdout)
         
         stop "wannier90 error: examine the output/error file for details" 
         
       end subroutine io_error


    !==================================================================!
      subroutine io_date(cdate, ctime)
    !==================================================================!
    !                                                                  !
    !     Returns two strings containing the date and the time         !
    !     in human-readable format. Uses a standard f90 call.          !
    !                                                                  !
    !===================================================================  
    implicit none
    character (len=9) :: cdate, ctime

    character(len=3), dimension(12) :: months
    data months /'Jan','Feb','Mar','Apr','May','Jun',   &
         'Jul','Aug','Sep','Oct','Nov','Dec'/
    integer date_time(8)
    !
    call date_and_time(values=date_time)
    !
    write (cdate,'(i2,a3,i4)') date_time(3), months(date_time(2)), date_time(1)
    write (ctime,'(i2.2,":",i2.2,":",i2.2)') date_time(5), date_time(6), date_time(7)

  end subroutine io_date


    !==================================================================!
      function io_time()
    !==================================================================!
    !                                                                  !
    ! Returns elapsed CPU time in seconds since its first call         !
    ! uses standard f90 call                                           !
    !                                                                  !
    !===================================================================  
    use w90_constants, only : dp
    implicit none

    real(kind=dp) :: io_time

    ! t0 contains the time of the first call
    ! t1 contains the present time
    real(kind=dp) :: t0, t1
    logical :: first=.true.
    save first, t0
    !
    call cpu_time(t1)
    !
    if (first) then
       t0 = t1
       io_time = 0.0_dp
       first = .false.
    else
       io_time = t1 - t0
    endif
    return
  end function io_time

  !==================================================================!
  function io_file_unit()
  !==================================================================!
  !                                                                  !
  ! Returns an unused unit number                                    !
  ! (so we can open a file on that unit                              !
  !                                                                  !
  !=================================================================== 
  implicit none

  integer :: io_file_unit,unit
  logical :: file_open

  unit = 9
  file_open = .true.
  do while ( file_open )
     unit = unit + 1
     inquire( unit, OPENED = file_open )
  end do

  io_file_unit = unit


  return
end function io_file_unit


SUBROUTINE error( calling_routine, message, ierr )
  !----------------------------------------------------------------------------
  !
  ! ... This is a simple routine which writes an error message to output: 
  ! ... if ierr <= 0 it does nothing,
  ! ... if ierr  > 0 it stops.
  !
  ! ...          **** Important note for parallel execution ***
  !
  ! ... in parallel execution unit 6 is written only by the first node;
  ! ... all other nodes have unit 6 redirected to nothing (/dev/null).
  ! ... As a consequence an error not occurring on the first node
  ! ... will be invisible. For T3E and ORIGIN machines, this problem
  ! ... is solved by writing an error message to unit * instead of 6.
  ! ... Whenever possible (IBM SP machines), we write to the standard
  ! ... error, unit 0 (the message will appear in the error files
  ! ... produced by loadleveler).
  !
  IMPLICIT NONE
  !
  CHARACTER(LEN=*), INTENT(IN) :: calling_routine, message
    ! the name of the calling calling_routine
    ! the output message
  INTEGER,          INTENT(IN) :: ierr
    ! the error flag
  INTEGER :: crashunit, mpime
  INTEGER, EXTERNAL :: find_free_unit
  CHARACTER(LEN=6) :: cerr
  !
  IF( ierr <= 0 ) RETURN
  !
  ! ... the error message is written un the "*" unit
  !
  WRITE( cerr, FMT = '(I6)' ) ierr
  WRITE( UNIT = stdout, FMT = '(/,1X,78("%"))' )
  WRITE( UNIT = stdout, FMT = '(5X,"Error in routine ",A," (",A,"):")' ) &
        TRIM(calling_routine), TRIM(ADJUSTL(cerr))
  WRITE( UNIT = stdout, FMT = '(5X,A)' ) TRIM(message)
  WRITE( UNIT = stdout, FMT = '(1X,78("%"),/)' )
  !
  !
  WRITE( stdout, '("     stopping ...")' )
  !
  FLUSH( stdout )
  !
  ! ... try to exit in a smooth way
  !
  !CALL mp_abort(1,MPI_COMM_WORLD)
  !call mpi_finalize(info)
  !
  !
  STOP !TRIM(message)
  !
  RETURN
  !
END SUBROUTINE error


SUBROUTINE warning( calling_routine, message, ierr )
  !----------------------------------------------------------------------------
  !
  IMPLICIT NONE
  !
  CHARACTER(LEN=*), INTENT(IN) :: calling_routine, message
    ! the name of the calling calling_routine
    ! the output message
  INTEGER,optional  ,       INTENT(IN) :: ierr
    ! the error flag
  INTEGER, EXTERNAL :: find_free_unit
  CHARACTER(LEN=6) :: cerr
  !
  !
  ! ... the error message is written un the "*" unit
  !
  if(present(ierr))then
    WRITE( cerr, FMT = '(I6)' ) ierr
    WRITE( UNIT = stdout, FMT = '(/,1X,8("="))' )
    WRITE( UNIT = stdout, FMT = '(5X,"Warning from routine ",A," (",A,"):")' ) &
      TRIM(calling_routine), TRIM(ADJUSTL(cerr))
    WRITE( UNIT = stdout, FMT = '(5X,A)' ) TRIM(message)
    WRITE( UNIT = stdout, FMT = '(1X,8("="),/)' )
  else
    WRITE( UNIT = stdout, FMT = '(/,1X,8("="))' )
    WRITE( UNIT = stdout, FMT = '(5X,"Warning from routine ",A," :")' ) &
      TRIM(calling_routine)
    WRITE( UNIT = stdout, FMT = '(5X,A)' ) TRIM(message)
    WRITE( UNIT = stdout, FMT = '(1X,8("="),/)' )

  end if
  !
  FLUSH( stdout )
  !
  !
  RETURN
  !
END SUBROUTINE warning
!----------------------------------------------------------------------------
  SUBROUTINE collect_file(FNAME_in,FNAME_out,head,tail)
    !use w90_io, only : io_file_unit

    implicit none
    CHARACTER*(*) FNAME_in,FNAME_out	!Name for the file.
    INTEGER head		!Number of initial rows to be skipped
    INTEGER,optional:: tail		!Number of final rows to be skipped
    INTEGER ENUFF,L		!Some lengths.
    PARAMETER (ENUFF = 66666)!Surely?
    CHARACTER*(ENUFF) ALINE	!But not in general...
    INTEGER NREC,tail_def		!A counter.
    INTEGER uin,uout		!Mnemonics for file unit numbers.
    LOGICAL EXIST
    IF (FNAME_in.EQ."") CALL error("collect_file","Blank file name!",1)
    IF (head.LT.0)    CALL error("collect_file","First record must be positive!",1)
    INQUIRE(FILE = FNAME_in, EXIST = EXIST)	!This mishap is frequent, so attend to it.
    IF (.NOT.EXIST) CALL error("collect_file","Can't find a file called "//FNAME_in,1)	!Tough love.
    uin=io_file_unit()
    OPEN (uin,FILE=FNAME_in,STATUS="OLD",ACTION="READ",FORM="FORMATTED")	!Grab the source file.
    REWIND (uin)
    tail_def	 = 10000000	
    if (present(tail))then
      IF (tail.LT.0)      CALL error("collect_file","Remove count must be positive!",1)
      NREC = 0		!Number of records read so far.
      do 
        READ (uin,*,END = 10) 
        NREC = NREC + 1		!If we're here. we've read a record.
      end do
      10 tail_def = NREC - tail
      REWIND (uin)
    end if

    uout=io_file_unit()
    OPEN (uout,FILE=FNAME_out,FORM="FORMATTED",STATUS="UNKNOWN", position="APPEND")	!Request a temporary file.
    NREC = 0		!Number of records read so far.
    do
      READ (uin,'(A)',END = 20) ALINE(1:ENUFF)	!Minimal protection.
      NREC = NREC + 1		!If we're here. we've read a record.
      IF (NREC.GT.head .and.NREC.lt.tail_def) WRITE (uout,*) trim(ALINE(1:ENUFF))	!A desired record?
    end do
    20   continue
    !IF (NREC.LT.1) CALL warning("collect_file","Insufficient records in "//trim(FNAME_in))	!Finished ignoring records?
    CLOSE(uout)		
    CLOSE(uin)		!Finished with the source file.
  END	subroutine collect_file	!Done.

  SUBROUTINE delete_file(FNAME)
    !use w90_io, only : io_file_unit
    CHARACTER*(*) FNAME
    integer :: coll_unit

    INQUIRE( FILE=TRIM(FNAME), EXIST=exst )
    IF( exst ) THEN
      coll_unit=io_file_unit()
      OPEN( UNIT=coll_unit, FILE=TRIM(FNAME), STATUS='OLD',IOSTAT=ios )
      IF (ios==0) THEN
        CLOSE( UNIT=coll_unit, STATUS='DELETE', IOSTAT=ios )
      ELSE
        WRITE(stdout,'(5x,"Remark: ",a," file could not be deleted")')FNAME
      END IF
      close(coll_unit)
    END IF

  END	subroutine delete_file	



  subroutine print_diff_start_param(fname,nkstot_,occupations_,&
      ngauss_,degauss_,homo_,lumo_,xk_,wk_,nelec_,ef_,lsda_)
  use w90_constants, only :dp
    implicit none
    LOGICAL :: lsda_
    INTEGER               :: io_un, ik,ngauss_ 
    INTEGER               :: nkstot_
    REAL(dp)             :: nelec_, ef_, ef_up_, ef_dw_
    REAL(dp)              :: degauss_,homo_,lumo_
    REAL(dp)                :: xk_(3,nkstot_), wk_(nkstot_)
    CHARACTER(LEN=*) :: occupations_,  fname
    !CHARACTER(LEN=*) :: occupations_, smearing_, fname

    io_un = io_file_unit()
    open(unit=io_un,file=fname,status='unknown')
    write(io_un,'(A)') "! parameter of the SCF DFPT calculation useful for EPIq"
    write(io_un,'(A)') "&Diff_Start_Param"

    write(io_un,'(3x,A,f12.6,A)') "efermi=", ef_,","
    write(io_un,'(3x,A,f12.6,A)') "nel_r=", nelec_,","
    if(trim(occupations_).eq.'fixed')then
      write(io_un,'(3x,A,f12.6,A,A)') "homo=", homo_,","
      write(io_un,'(3x,A,f12.6,A,A)') "lumo=", lumo_,","
    else
      write(io_un,'(3x,A,f12.6,A)') "sigma_ph=", degauss_,","
      write(io_un,'(3x,A,i4,A)') "ngauss_ph=", ngauss_,","
      !write(io_un,'(3x,A,A,A)') "ngauss_ph=", trim(smearing_),","
    end if
    write(io_un,'(A)') "/"
    write(io_un,'(/,A)') "KPOINTS"
    write(io_un,'(/,A)') "crystal"
    write(io_un,'(6x,i9)') nkstot_
    DO ik =1,nkstot_
      IF ( lsda_) THEN
        write(io_un,'(3x,4(f12.7,2x))') xk_(:,ik),wk_(ik)
        !xk_(:,ik) 
        !xk_(:,ik + output_obj%band_structure%ndim_ks_energies) = xk_(:,ik)
        !wk_(ik) = output_obj%band_structure%ks_energies(ik)%k_point%weight
        !wk_(ik + output_obj%band_structure%ndim_ks_energies ) = wk_(ik) 
      ELSE 
        write(io_un,'(3x,4(f12.7,2x))') xk_(:,ik),wk_(ik)
      END IF
      !
    END DO

    close(io_un)



  end subroutine

  function str_to_upper(strIn) result(strOut)
    implicit none
    character(len=*), intent(in) :: strIn
    character(len=len(strIn)) :: strOut
    integer :: i,j

    do i = 1, len(strIn)
      j = iachar(strIn(i:i))
      if (j>= iachar("a") .and. j<=iachar("z") ) then
        strOut(i:i) = achar(iachar(strIn(i:i))-32)
      else
        strOut(i:i) = strIn(i:i)
      end if
    end do
  end function str_to_upper

  function str_to_lower(strIn) result(strOut)
    implicit none
    character(len=*), intent(in) :: strIn
    character(len=len(strIn)) :: strOut
    integer :: i,j

    do i = 1, len(strIn)
      j = iachar(strIn(i:i))
      if (j>= iachar("A") .and. j<=iachar("Z") ) then
        strOut(i:i) = achar(iachar(strIn(i:i))+32)
      else
        strOut(i:i) = strIn(i:i)
      end if
    end do
  end function str_to_lower

  subroutine open_file(iunit,fname)
    implicit none
    integer :: iunit
    character(LEN=*) :: fname

    iunit=io_file_unit()
    open(iunit,file=trim(adjustl(fname)),form='formatted', IOSTAT = ios)
    if(ios.ne.0) then
      call error('open_file', 'Invalid filename: '//trim(fname),ios)
    endif
  end subroutine open_file


END MODULE io_var
