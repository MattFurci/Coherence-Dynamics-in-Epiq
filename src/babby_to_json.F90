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

module to_json

  USE w90_constants,      ONLY : DP

  implicit none

  !private


  public

  interface array_to_json
    module procedure array_R_1d_to_json
    module procedure array_C_1d_to_json
    module procedure array_R_2d_to_json
  end interface array_to_json

  contains

    subroutine array_R_1d_to_json(array,uunit,spaces_,last)
    !! Gather real data to root node
    implicit none

    real(kind=dp), intent(in)           :: array(:)
    logical, intent(in)           :: last
    integer, intent(in) :: uunit,spaces_
    integer  :: i,spaces

    character(len=40) :: frmt

    spaces = spaces_ 
    write(frmt,'(A,i2,A)') "(",spaces,"x,'[')"
    write(uunit,frmt) 


    spaces = spaces + 2
    write(frmt,'(A,i2,A)')  "(", spaces,"x,es13.6,',')"
    do i=1,size(array)-1
      write(uunit,frmt, advance='no') REAL(array(i))
    end do
    write(frmt,'("(",i2,"x, es13.6)" )')spaces
    write(uunit,frmt, advance='no') REAL(array(size(array)))
    write(uunit,*) 

    spaces = spaces - 2
    if (last) then
      write(frmt,'(A,i2,A)') "(",spaces,"x,']')"
    else 
      write(frmt,'(A,i2,A)') "(",spaces,"x,'],')"
    end if
    write(uunit,frmt) 



    end subroutine array_R_1d_to_json

    subroutine array_C_1d_to_json(array,uunit,spaces_,last)
    !! Gather real data to root node
    implicit none

    complex(kind=dp), intent(in)           :: array(:)
    integer, intent(in) :: uunit,spaces_
    logical, intent(in)           :: last
    integer  :: i,spaces

    character(len=40) :: frmt

    spaces = spaces_
    write(frmt,'(A,i2,A)') "(",spaces,"x,'[')"
    write(uunit,frmt) 

    spaces = spaces + 2
    call array_to_json( REAL(array(:)),uunit,spaces,.false.)
    call array_to_json( AIMAG(array(:)),uunit,spaces,.true.)

    spaces = spaces - 2
    if (last) then
      write(frmt,'(A,i2,A)') "(",spaces,"x,']')"
    else 
      write(frmt,'(A,i2,A)') "(",spaces,"x,'],')"
    end if
    write(uunit,frmt) 

    end subroutine array_C_1d_to_json


    subroutine array_R_2d_to_json(array,uunit,spaces_,last)
    !! Gather real data to root node
    implicit none

    real(kind=dp), intent(in)           :: array(:,:)
    logical, intent(in)           :: last
    integer, intent(in) :: uunit,spaces_
    integer  :: i,spaces

    character(len=40) :: frmt

    spaces = spaces_ 
    write(frmt,'(A,i2,A)') "(",spaces,"x,'[')"
    write(uunit,frmt) 


    do i=1,size(array(:,1))
      call array_R_1d_to_json(array(i,:),uunit,spaces+2,i.eq.size(array(:,1)) )
    end do

    if (last) then
      write(frmt,'(A,i2,A)') "(",spaces,"x,']')"
    else 
      write(frmt,'(A,i2,A)') "(",spaces,"x,'],')"
    end if
    write(uunit,frmt) 



    end subroutine array_R_2d_to_json



end module to_json
