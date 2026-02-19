module version
  implicit none
  ! Parameters
  character(len=*), parameter :: GIT_DESCRIBE       = 'EPIq-1.2-31-gf1eda1c-dirty'
  character(len=*), parameter :: GIT_HASH           = 'f1eda1cc20bb77d594365933f3f1c432176e7bad'
  character(len=*), parameter :: GIT_BRANCH         = 'bugfix/ISSUE-001-allocation_errors-and-fixing_pipeline'
  character(len=*), parameter :: GIT_DATE           = '2025-11-28 16:04:29 +0100'
  character(len=*), parameter :: GIT_COMMIT_SUBJECT = 'Added code version, git info, and build date in stdout'
  character(len=*), parameter :: BUILD_TIME         = 'mar 2 dic 2025, 10:13:56, CET'
  character(len=*), parameter :: COMPILER_F90       = 'GNU Fortran (Ubuntu 11.4.0-1ubuntu1~22.04.2) 11.4.0'
  character(len=*), parameter :: COMPILER_MPI       = 'GNU Fortran (Ubuntu 11.4.0-1ubuntu1~22.04.2) 11.4.0'

contains

  subroutine print_version_info(iunit)
    use io_var, only : stdout
    integer, intent(in), optional :: iunit
    integer :: u
    if (present(iunit)) then
      u = iunit
    else
      u = stdout ! Standard Output
    endif
    write(u, '(A)')         '-------------------------------------------------------'
    write(u, '(A,T25,A)')   ' Code Version     :', GIT_DESCRIBE
    write(u, '(A,T25,A)')   ' Git Branch       :', GIT_BRANCH
    write(u, '(A,T25,A)')   ' Git Hash         :', GIT_HASH
    write(u, '(A,T25,A)')   ' Git Date         :', GIT_DATE
    write(u, '(A,T25,A)')   ' Last Commit      :', GIT_COMMIT_SUBJECT
    write(u, '(A,T25,A)')   ' Build Time       :', BUILD_TIME
    write(u, '(A,T25,A)')   ' Serial Compiler  :', COMPILER_F90
    write(u, '(A,T25,A)')   ' MPI Wrapper      :', COMPILER_MPI
    write(u, '(A)')         '-------------------------------------------------------'
  end subroutine print_version_info
end module version
