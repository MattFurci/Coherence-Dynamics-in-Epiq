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

  subroutine read_aux_files()
    !
    use kq_points, only : nq
    use kq_points_photo, only : nq_photo
    use io_var, only : stdout,io_file_unit
    use computing_var, only : imap_irr,idielunit,nel_aux,at_local
    use espresso_dynamical_matrix, only : nat,nmodes,nq_irr,xq_irr,xq,&
    bg,g_matrix,w2,omega_ph
    use photo_dynamical_matrix, only : w2_photo, omega_ph_photo
    use diel_constants, only : zeu,epsil,volume
    use w90_constants, only : ryd2ev,bohr
    use wannier_window, only : num_bands
    use phonon_freq_grid, only :allocate_phonon_freq_grid
    use dielectric, only :read_diel
    use input_param, only : calculation,old_wannier_format,&
    read_dumped_gR, diel, diel_file,real_lattice,nel_r,recip_lattice
    use header, only : epiq_section,epiq_subsection
    implicit none
    ! Internal
    integer :: mu,iqph
    !-----------------------------------------	
    !          ...and g_mn  (from files of   |
    !    the type prefix//elph.mat.qX        !
    !-----------------------------------------
    call allocate_phonon_freq_grid() !needed for intel compilers for some reason
    if(calculation.eq.'phonon_frequency_grid') then
      call find_irrq_in_open_qgrid(nq_irr, xq_irr, nq, xq, imap_irr)
    endif
    !
    ! Here dumped_gR is read if requested
    !
    call epiq_section('Read matrix elements')
    !
    if(old_wannier_format) then
      call read_g_matelem_old(nq, nel_aux, num_bands, stdout) 
    else
        ! COHERENCE STUFF
        if(calculation.eq.'coherences') then
            call read_g_matelem_ground(nq,  nel_aux, num_bands, imap_irr, at_local, bg , recip_lattice, stdout)
            call read_g_matelem_photo(nq_photo,  nel_aux, num_bands, imap_irr, at_local, bg , recip_lattice, stdout)
        else
            call read_g_matelem(nq,  nel_aux, num_bands, imap_irr, at_local, bg , recip_lattice, stdout)
        endif 
    endif
    !

    if (nel_r.eq.0) nel_r = nel_aux        
    !
    !  Some conversions
    !
    if(.not.read_dumped_gR) then
        g_matrix=g_matrix*Ryd2eV
        write(stdout,*) '  Converted e-ph matrix elements to eV/Angstrom'
    endif
    !
    do iqph=1,nq
      do mu=1,nmodes
        if(w2(mu,iqph).gt.0.d0) then
          omega_ph(mu,iqph)=sqrt(w2(mu,iqph))*ryd2ev  
        else
          omega_ph(mu,iqph)=-sqrt(dabs(w2(mu,iqph)))*ryd2ev  
        endif
        ! COHERENCE STUFF : here we are assuming that photo and ground have the same 
        ! q-point grid and same number of modes and the same wannier parameters
        if(calculation=='coherences') then
            if(w2_photo(mu,iqph).gt.0.d0) then
              omega_ph_photo(mu,iqph)=sqrt(w2_photo(mu,iqph))*ryd2ev   
            else
              omega_ph_photo(mu,iqph)=-sqrt(dabs(w2_photo(mu,iqph)))*ryd2ev  
            endif
        endif
      enddo
    enddo
    !
    if (diel) then
      call epiq_subsection('Reading dielectric tensor')
      idielunit=io_file_unit()
      open(unit=idielunit,file=trim(adjustl(diel_file)),&
      status='unknown',form='formatted')
      rewind(idielunit)
      !
      allocate (zeu(3,3,nat))
      allocate (epsil(3,3))
      call read_diel(nat,epsil,zeu,idielunit)
      volume=real_lattice(1,1)*(real_lattice(2,2)*real_lattice(3,3)-real_lattice(3,2)*real_lattice(2,3)) +&
      real_lattice(1,2)*(real_lattice(2,3)*real_lattice(3,1)-real_lattice(3,3)*real_lattice(2,1)) +&
      real_lattice(1,3)*(real_lattice(2,1)*real_lattice(3,2)-real_lattice(3,1)*real_lattice(2,2))
      volume=volume/bohr**3 
      !
      write(stdout,*) '  Cell volume=',volume
    endif
    !
  end subroutine read_aux_files

