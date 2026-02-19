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


! This file contains code adapted from Quantum ESPRESSO

!----------------------------------------------------------------------------
SUBROUTINE input_from_file(input_file)
  !
  !! This subroutine checks command-line arguments for -i[nput] "file name"
  !! if "file name" is present, attach input unit 5 to the specified file
  !
  use io_var, only: stdout
  IMPLICIT NONE
  !
  INTEGER             :: stdin = 5, stderr = 6, ierr = 0
  INTEGER             :: qestdin = 99
  CHARACTER (LEN=30) :: input_file
  !
  CHARACTER(LEN=512) :: dummy
  INTEGER :: iiarg, nargs
  !
  nargs = command_argument_count()
  input_file = ' '
  !
  IF ( nargs == 0 ) THEN
     !
     input_file="input_tmp.in"
     OPEN(UNIT = qestdin, FILE=input_file, FORM='formatted', &
          STATUS='unknown', IOSTAT = ierr )
     IF ( ierr > 0 ) GO TO 20
     !
     dummy=' '
     WRITE(stdout, '(5x,a)') "Waiting for input..."
     DO
        READ (stdin,fmt='(A512)',END=30, ERR=20) dummy
        WRITE (qestdin,'(A)') trim(dummy)
     END DO
     !
30   CLOSE ( UNIT=qestdin, STATUS='keep' )
     !

  ELSE
    DO iiarg = 1, ( nargs - 1 )
      !
      CALL get_command_argument( iiarg, input_file )
      !
      IF ( TRIM( input_file ) == '-i'     .OR. &
        TRIM( input_file ) == '-in'    .OR. &
        TRIM( input_file ) == '-inp'   .OR. &
        TRIM( input_file ) == '-input' ) THEN
        !
        CALL get_command_argument( ( iiarg + 1 ) , input_file )
        EXIT
        !
      END IF
      !
    END DO
  ENDIF
  RETURN 
  !
20 WRITE(stdout,'(": no file name ")') 
  RETURN 
  !
END SUBROUTINE input_from_file

