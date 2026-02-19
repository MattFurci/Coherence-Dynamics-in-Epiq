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

Module header
  use io_var, only: stdout
  use version, only : print_version_info
  implicit none 

contains
  subroutine header_k()
    use io_var, only : io_date
    implicit none 
    character (len=9) :: cdate, ctime

    call io_date(cdate, ctime)

    ! figlet -f lean "EPI k"
    write(stdout,*)
    write(stdout,*) '    _/_/_/_/  _/_/_/    _/_/_/      _/          '
    write(stdout,*) '   _/        _/    _/    _/        _/  _/       '
    write(stdout,*) '  _/_/_/    _/_/_/      _/        _/_/          '
    write(stdout,*) ' _/        _/          _/        _/  _/         '
    write(stdout,*) '_/_/_/_/  _/        _/_/_/      _/    _/     1.2'
    write(stdout,*)
    write(stdout,*) 'Electron-Phonon wannier Interpolation over k-points '
    write(stdout,*) 
    write(stdout,*)
    write(stdout,*) 'ideated by Matteo Calandra, Gianni Profeta and Francesco Mauri'
    write(stdout,*) 'maintained by Guglielmo Marchese, Giovanni Marini'
    write(stdout,*) 'developers: M. Calandra, F. Macheda, G. Marchese, G. Marini,'
    write(stdout,*) '            F. Mauri, G. Volpato, G. Profeta, J. Sjakste, N. Vast'
    write(stdout,*)
    write(stdout,*) ' Please cite: '
    write(stdout,*)
    write(stdout,*) '[1] "Adiabatic and nonadiabatic phonon dispersion'
    write(stdout,*) '           in a Wannier function approach"       '
    write(stdout,*) '     M. Calandra, G. Profeta and F. Mauri        '
    write(stdout,*) '     Phys. Rev. B 82, 165111 (2010)               '
    write(stdout,*)
    write(stdout,*)
    write(stdout,*) '[2] P. Giannozzi et al., '
    write(stdout,*) '    J. Phys.:Condens. Matter 21 395502 (2009)'
    write(stdout,*) '    http://www.quantum-espresso.org' 
    write(stdout,*)
    write(stdout,*)
    write(stdout,*)  '[3] A. A. Mostofi, J. R. Yates,                '
    write(stdout,*)  '    N. Marzari, I. Souza and D. Vanderbilt,    '
    write(stdout,*)  '    http://www.wannier.org/                    '
    write(stdout,*)
    call print_version_info()
    !  write(stdout,*)  ' This program is free software; you can            '
    !  write(stdout,*)  ' redistribute it and/or modify it under the terms  '
    !  write(stdout,*)  ' of the GNU General Public License as published by '
    !  write(stdout,*)  ' the Free Software Foundation; either version 2 of  '
    !  write(stdout,*)  ' the License, or (at your option) any later version '
    !  write(stdout,*)  '                                                    '
    !  write(stdout,*)  ' This program is distributed in the hope that it    '
    !  write(stdout,*)  ' will be useful, but WITHOUT ANY WARRANTY; without  '
    !  write(stdout,*)  ' even the implied warranty of MERCHANTABILITY or    '
    !  write(stdout,*)  ' FITNESS FOR A PARTICULAR PURPOSE. See the GNU      '
    !  write(stdout,*)  ' General Public License for more details.           '
    !  write(stdout,*)  
    !  write(stdout,*)  ' You should have received a copy of the GNU General '
    !  write(stdout,*)  ' Public License along with this program; if not,    '
    !  write(stdout,*)  ' write to the Free Software Foundation, Inc.,       '
    !  write(stdout,*)  ' 675 Mass Ave, Cambridge, MA 02139, USA.            '
    !  write(stdout,*)
    !  write(stdout,*)
    !  write(stdout,*)  ' Execution started on ',cdate,' at ',ctime,'     '
    !  write(stdout,*)  



    !figlet -f lean "EPI q"
    !                                              
    !    _/_/_/_/  _/_/_/    _/_/_/                
    !   _/        _/    _/    _/          _/_/_/   
    !  _/_/_/    _/_/_/      _/        _/    _/    
    ! _/        _/          _/        _/    _/     
    !_/_/_/_/  _/        _/_/_/        _/_/_/      
    !                                     _/       
    !                                    _/        


  end subroutine header_k

  subroutine header_q()
    use io_var, only : io_date
    implicit none 
    character (len=9) :: cdate, ctime

    call io_date(cdate, ctime)

    ! figlet -f lean "EPI k"

    write(stdout,*) '    _/_/_/_/  _/_/_/    _/_/_/                     '
    write(stdout,*) '   _/        _/    _/    _/          _/_/_/        '
    write(stdout,*) '  _/_/_/    _/_/_/      _/        _/    _/         '
    write(stdout,*) ' _/        _/          _/        _/    _/          '
    write(stdout,*) '_/_/_/_/  _/        _/_/_/        _/_/_/           '
    write(stdout,*) '                                     _/            '
    write(stdout,*) '                                    _/        1.2  '
    write(stdout,*)
    write(stdout,*) 'Electron-Phonon wannier Interpolation over k and q-points '
    write(stdout,*) '                                             ^^^ '
    write(stdout,*)
    write(stdout,*) 'ideated by Matteo Calandra, Gianni Profeta and Francesco Mauri'
    write(stdout,*) 'maintained by Guglielmo Marchese, Giovanni Marini'
    write(stdout,*) 'developers: M. Calandra, F. Macheda, G. Marchese, G. Marini,'
    write(stdout,*) '            F. Mauri, G. Volpato, G. Profeta, J. Sjakste, N. Vast'
    write(stdout,*)
    write(stdout,*) ' Please cite: '
    write(stdout,*)
    write(stdout,*) '[1] G. Marini, G. Marchese et al.'
    write(stdout,*) '     "EPIq: An open-source software for the calculation'
    write(stdout,*) '     of electron-phonon interaction related properties"'
    write(stdout,*) '     Computer Physics Communications'
    write(stdout,*) '     Volume 295, February 2024, 108950'
    write(stdout,*)
    write(stdout,*) '[2] "Adiabatic and nonadiabatic phonon dispersion'
    write(stdout,*) '     in a Wannier function approach"       '
    write(stdout,*) '     M. Calandra, G. Profeta and F. Mauri         '
    write(stdout,*) '     Phys. Rev. B 82, 165111 (2010)               '
    write(stdout,*)
    write(stdout,*) '[3] P. Giannozzi et al., '
    write(stdout,*) '    J. Phys.:Condens. Matter 21 395502 (2009)'
    write(stdout,*) '    http://www.quantum-espresso.org' 
    write(stdout,*)
    write(stdout,*) '[4] A. A. Mostofi, J. R. Yates,                '
    write(stdout,*) '    N. Marzari, I. Souza and D. Vanderbilt,    '
    write(stdout,*) '    http://www.wannier.org/                    '
    write(stdout,*)
    call print_version_info()
    !  write(stdout,*)  ' This program is free software; you can            '
    !  write(stdout,*)  ' redistribute it and/or modify it under the terms  '
    !  write(stdout,*)  ' of the GNU General Public License as published by '
    !  write(stdout,*)  ' the Free Software Foundation; either version 2 of  '
    !  write(stdout,*)  ' the License, or (at your option) any later version '
    !  write(stdout,*)  '                                                    '
    !  write(stdout,*)  ' This program is distributed in the hope that it    '
    !  write(stdout,*)  ' will be useful, but WITHOUT ANY WARRANTY; without  '
    !  write(stdout,*)  ' even the implied warranty of MERCHANTABILITY or    '
    !  write(stdout,*)  ' FITNESS FOR A PARTICULAR PURPOSE. See the GNU      '
    !  write(stdout,*)  ' General Public License for more details.           '
    !  write(stdout,*)  
    !  write(stdout,*)  ' You should have received a copy of the GNU General '
    !  write(stdout,*)  ' Public License along with this program; if not,    '
    !  write(stdout,*)  ' write to the Free Software Foundation, Inc.,       '
    !  write(stdout,*)  ' 675 Mass Ave, Cambridge, MA 02139, USA.            '
    !  write(stdout,*)
    !  write(stdout,*)
    !  write(stdout,*)  ' Execution started on ',cdate,' at ',ctime,'     '
    !  write(stdout,*)  



    !figlet -f lean "EPI q"
    !                                              
    !    _/_/_/_/  _/_/_/    _/_/_/                
    !   _/        _/    _/    _/          _/_/_/   
    !  _/_/_/    _/_/_/      _/        _/    _/    
    ! _/        _/          _/        _/    _/     
    !_/_/_/_/  _/        _/_/_/        _/_/_/      
    !                                     _/       
    !                                    _/        


  end subroutine header_q


  subroutine header_chi()
    use io_var, only : io_date
    implicit none
    character (len=9) :: cdate, ctime

    call io_date(cdate, ctime)

    ! figlet -f lean "EPI k"
    write(stdout,*)
    write(stdout,*) '    _/_/_/_/  _/    _/  _/_/_/        '
    write(stdout,*) '   _/        _/    _/    _/           '
    write(stdout,*) '  _/        _/_/_/_/    _/            '
    write(stdout,*) ' _/        _/    _/    _/             '
    write(stdout,*) '_/_/_/_/  _/    _/  _/_/_/         1.2'
    write(stdout,*)
    write(stdout,*) 'Epsilon wannier Interpolation over k-points '
    write(stdout,*)
    write(stdout,*)
    write(stdout,*) 'by Matteo Calandra'
    write(stdout,*)
    write(stdout,*) ' Please cite: '
    write(stdout,*)
    write(stdout,*) '[1] "xxx'
    write(stdout,*) '            '
    write(stdout,*) '     M. Calandra         '
    write(stdout,*) '                    '
    write(stdout,*)
    write(stdout,*)
    write(stdout,*) '[2] P. Giannozzi et al., '
    write(stdout,*) '    J. Phys.:Condens. Matter 21 395502 (2009)'
    write(stdout,*) '    http://www.quantum-espresso.org'
    write(stdout,*)
    write(stdout,*)
    write(stdout,*)  '[3] A. A. Mostofi, J. R. Yates,                '
    write(stdout,*)  '    N. Marzari, I. Souza and D. Vanderbilt,    '
    write(stdout,*)  '    http://www.wannier.org/                    '
    write(stdout,*)
    call print_version_info()
    !  write(stdout,*)  ' This program is free software; you can            '

  end subroutine header_chi




  subroutine epiq_header(str)
  use io_var, only:  info,error
    implicit none 

    character(len=*)                 :: str
    character(len=3)                 :: spaces

     write(spaces,"(i2,'x')") int( (37 - len(trim(adjustl(str))) )/2  )

     write(stdout,'(/,1x,37("="))')
     write(stdout,"("//trim(adjustl(spaces))//",'"//trim(adjustl(str))//"',"//trim(adjustl(spaces))//")") 
     write(stdout,'(1x,37("="),/)')
  end subroutine epiq_header
  

  subroutine epiq_section(str)
  use io_var, only:  info,error
    implicit none 

    character(len=*)                 :: str
    character(len=3)                 :: spaces

     write(spaces,"(i2,'x')") int( (37 - len(trim(adjustl(str))) )/2  )

     write(stdout,'(/,1x,37("-"))')
     write(stdout,"("//trim(adjustl(spaces))//",'"//trim(adjustl(str))//"',"//trim(adjustl(spaces))//")") 
     write(stdout,'(1x,37("-"),/)')
  end subroutine epiq_section

  subroutine epiq_subsection(str)
  use io_var, only:  info,error
    implicit none 

    character(len=*)                 :: str
    character(len=3)                 :: spaces

     write(spaces,"(i2)")  len(trim(adjustl(str))) 

     write(stdout,"(/,2x,'-> ','"//trim(adjustl(str))//"')") 
     write(stdout,'(5x,'//trim(adjustl(spaces))//'("-"),/)')
  end subroutine epiq_subsection

  subroutine epiq_paragraph(str)
    use io_var, only:  info,error
      implicit none 
  
      character(len=*)                 :: str
      character(len=3)                 :: spaces
  
       write(spaces,"(i2)")  len(trim(adjustl(str))) 
  
       write(stdout,"(/,2x,'-  ','"//trim(adjustl(str))//"',/)") 
      !  write(stdout,'(5x,'//trim(adjustl(spaces))//'("-"),/)')
    end subroutine epiq_paragraph

  subroutine epiq_time(time)
    use w90_constants, only : dp
    implicit none 
    real(kind=dp) :: time

    write(stdout,'(6x,a,f13.7,a,/)') '... done in ',time, ' seconds'

  end subroutine epiq_time


end Module header
