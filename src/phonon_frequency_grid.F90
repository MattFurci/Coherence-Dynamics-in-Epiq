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


Module phonon_freq_grid
  implicit none 
contains






  subroutine compute_phonon_freq_grid()

    use w90_constants, only : dp, ryd2ev
    use wannier_window, only : num_kpts, num_wann,  ham_r
    use cpu_timing
    use input_param
    use espresso_dynamical_matrix
    use symmetry
    use symmetry_q
    use kq_points
    use io_var, only : io_time, io_file_unit
    use input_param, only : homo,lumo
    use computing_var
    use io_var, only:  info,error, stdout,print_diff_start_param
    !use noncollin_module, only: noncolin

    implicit none

    !
    !   Convert everything into rydberg:
    !

    sigma_ph=sigma_ph/ryd2ev
    efermi_ph=efermi_ph/ryd2ev
    g_op_r=g_op_r/ryd2ev
    efermi_calc=efermi_calc/ryd2ev

    ALLOCATE (PPP(3,3,nat,nat))

    do iqph=1, nq_irr


      !
      ! read_ph_dynmat
      !

      write(postfix,'(1I4)') iqph

      iounit=io_file_unit()
      OPEN (unit = iounit, file = trim(adjustl(ph_irr_dyn_prefix))//trim(adjustl(postfix)),&
        status = 'unknown', form='formatted')
      rewind(iounit)

      !
      ! first I read the header of the dynamical matrix
      !  in order to allocate the following arrays
      !


      call read_header_dyn_matrix(ntyp_local,nat_local,ibrav_local,&
        celldm_local,at_local,symm_type_local,iounit) !Warning this overwrite ntyp ans so on

      if(3*nat.ne.nmodes) then
        write(stdout,*) 'Inconsistency between nmodes in dyn_matrix and input file'
        write(stdout,*) 'nmodes(dyn_mat)=',3*nat,'  nmodes(input)=',nmodes
        stop
      endif

      ALLOCATE ( phi_q(3,3,nat,nat,48))
      ALLOCATE (nonanal_dyn(nmodes,nmodes))
      allocate (dynstore(nmodes,nmodes))
      allocate (dyn_extr(nmodes,nmodes))


      rewind(iounit)

      !
      !       I read all analytical the matrix in the star of q
      !       and store them in phiq
      !

      call read_dyn_star(iounit, nqs, xqstar, ityp, &
        ntyp_local, nat_local, ibrav_local, symm_type_local, &
        celldm_local, at_local, atm, &
        amass, tau, phi_q )       
      if (imq_q(iqph)==0) then
        if(nqs_q(iqph).ne.nqs/2) then
          write(stdout,*) 'nqs in symmetry file is ',nqs_q(iqph)
          write(stdout,*) 'nqs in dynmat file is ',nqs !nqs_q(iqph)
          write(stdout,*) 'file mismatch - CANNOT CONTINUE'
          write(stdout,*) 'PROGRAM IS STOPPED'
          stop
        end if
      else
        if(nqs_q(iqph).ne.nqs) then
          write(stdout,*) 'nqs in symmetry file is ',nqs_q(iqph)
          write(stdout,*) 'nqs in dynmat file is ',nqs !nqs_q(iqph)
          write(stdout,*) 'file mismatch - CANNOT CONTINUE'
          write(stdout,*) 'PROGRAM IS STOPPED'
          stop
        endif
      end if

      do i = 1, 3 * nat
        na = (i - 1) / 3 + 1
        icar = i - 3 * (na - 1)
        do j = 1, 3 * nat
          nb = (j - 1) / 3 + 1
          jcar = j - 3 * (nb - 1)
          dynstore(i,j)=phi_q(icar,jcar,na,nb,1)
        enddo
      enddo

      close(iounit)

      !       write(stdout,*) 'dyn read from file'
      !       call write_dyn_on_file(xq_irr(1,iqph),phi_q(1,1,1,1,1),nat,stdout) 
      !       write(stdout,*) amass
      !       call dyndia (xq_irr(1,iqph), nmodes, nat_local, ntyp_local, ityp, amass, stdout, &
      !               dynstore, w2)

      !
      !       Then I calculate the nonanalytical contribution on 
      !       the ph mesh
      !

      nonanal_dyn=CMPLX(0.d0,0.d0)



      DO k=1,nk_int_ph
        k_int=xk_int_ph(:,k)
        time_interpolate(1)=io_time()

        call interp_on_k(k, k_int, irvec, ndegen, num_wann,nmodes, &
          xq_irr(1,iqph),ham_r ,nrpts,g_int,g_op_r(1,1,1,1,imap_irr(iqph)),num_kpts, &
          eig_int,eig_int_q) 


        time_interpolate(2)=time_interpolate(2)+io_time()-time_interpolate(1)

        eig_int=eig_int/ryd2eV
        eig_int_q=eig_int_q/ryd2eV


        call calculate_nonanal_dyn_1_smearing(sigma_ph,ngauss_ph,num_wann,nmodes,nk_int_ph, &
          eig_int,eig_int_q,efermi_ph,g_int,nonanal_dyn,wk_ph(k))


      enddo



      dynstore=dynstore-nonanal_dyn


      do isigma=1,nsigma

        degauss=sigma_min+(isigma-1)*dsigma
        degauss=degauss/ryd2eV
        nonanal_dyn=CMPLX(0.0,0.0)

        DO k=1,nk_int_ph   
          k_int=xk_int_ph(:,k)

          time_interpolate(1)=io_time()
          call interp_on_k(k, k_int, irvec, ndegen, num_wann,nmodes, &
            xq_irr(1,iqph),ham_r ,nrpts,g_int,g_op_r(1,1,1,1,imap_irr(iqph)),num_kpts, &
            eig_int,eig_int_q) 
          time_interpolate(2)=time_interpolate(2)+io_time()-time_interpolate(1)


          eig_int=eig_int/ryd2eV
          eig_int_q=eig_int_q/ryd2eV


          call calculate_nonanal_dyn_1_smearing(degauss,ngauss,num_wann,nmodes,nk_int_ph, &
            eig_int,eig_int_q,efermi_calc(isigma),g_int,nonanal_dyn,wk_ph(k))

        enddo


        dyn_extr=dynstore+nonanal_dyn


        !
        ! I symmetrize nonanal_dyn
        !

        phi_q=CMPLX(0.0,0.0)



        call q2qstar_ph_nowrite (dyn_extr, at_local, bg_local, nat_local, nsym_q(iqph), &
          s_q(1,1,1,iqph), invs_q(1,iqph), irt_q(1,1,iqph), rtau_q(1,1,1,iqph), &
          nqs_q(iqph), sxq_q(1,1,iqph), isq_q(1,iqph), imq_q(iqph), phi_q)


        !
        !  Write dynmat file
        !

        !write(postfix2(1:12),'(1f12.6)') degauss
        write(postfix2,'(1f12.6)') degauss
        write(stdout,*) 'writing file',&
          trim(adjustl(fil_dyn_ext))//'sm'//trim(adjustl(postfix2))//'q'//trim(adjustl(postfix)) 
        iounit=io_file_unit()
        OPEN (unit = iounit, file = &
          trim(adjustl(fil_dyn_ext))//'sm'//trim(adjustl(postfix2))//'q'//trim(adjustl(postfix))&
          , status = 'unknown', form='formatted')
        rewind(iounit)

        call write_longheader_dyn_matrix(iounit,ntyp_local,nat_local,ibrav_local, &
          symm_type_local,celldm_local,at_local,ityp,atm,amass,tau)

        do iqs=1,nqs_q(iqph)
          if (imq_q(iqph) == 0) then
            call write_dyn_on_file (sxq_q (1, iqs, iqph), phi_q(:,:,:,:,iqs), nat, iounit)
            sxq_q (:, iqs, iqph) = - sxq_q (:, iqs, iqph)
            call write_dyn_on_file (sxq_q (1, iqs, iqph), conjg(phi_q(:,:,:,:,iqs)), nat, iounit)
            sxq_q (:, iqs, iqph) = - sxq_q (:, iqs, iqph)
          else
            call write_dyn_on_file (sxq_q (1, iqs, iqph), phi_q(:,:,:,:,iqs), nat, iounit)
          endif
        enddo
        !
        ! The we diagonalize the dynamical matrix to obtain the phonon frequencies
        !

        do i = 1, 3 * nat
          na = (i - 1) / 3 + 1
          icar = i - 3 * (na - 1)
          do j = 1, 3 * nat
            nb = (j - 1) / 3 + 1
            jcar = j - 3 * (nb - 1)
            dyn_extr(i,j)=phi_q(icar,jcar,na,nb,1)
          enddo
        enddo


        call dyndia (xqstar(:,1), nmodes, nat_local, ntyp_local, ityp, amass, iounit, &
          dyn_extr, w2)

        close(iounit)   

        !generate diff_start_param file

        write(postfix2,'(1f12.6)') degauss
        call print_diff_start_param(trim(adjustl(postfix2))//'2epiq.in',nk_int_ph,'metal',&
          ngauss,degauss,homo,lumo,xk_int_ph,wk_ph,nel,efermi_calc(isigma)*ryd2eV,noncolin)


      enddo

      deallocate(phi_q,dyn_extr, dynstore)
      deallocate(nonanal_dyn)

    enddo

    deallocate(irt_q)
    deallocate(rtau_q)

  end subroutine compute_phonon_freq_grid







  subroutine allocate_phonon_freq_grid()

    use input_param, only : nsigma,read_modes,Fourier_interp_dyn
    use computing_var
    use espresso_dynamical_matrix
    use wannier_window, only :  num_wann
    use kq_points
    use symmetry
    use symmetry_q
    use io_var, only: stdout
    implicit none 

    allocate(imap_irr(nq_irr))
    allocate(nqs_q(nq_irr))
    allocate(nsym_q(nq_irr))
    allocate(imq_q(nq_irr))
    allocate(invs_q(48,nq_irr))
    allocate(isq_q(48,nq_irr))
    allocate(s_q(3,3,48,nq_irr))
    allocate(sxq_q(3,48,nq_irr))

  end  subroutine allocate_phonon_freq_grid

  subroutine deallocate_phonon_freq_grid()
    use espresso_dynamical_matrix
    use computing_var
    use control_flags, only :  adiabatic,non_adiabatic
    use input_param, only : read_modes,Fourier_interp_dyn
    use io_var, only: stdout
    use symmetry
    use symmetry_q
    implicit none 

    deallocate(imap_irr)
    deallocate(nqs_q)
    deallocate(nsym_q)
    deallocate(imq_q)
    deallocate(invs_q)
    deallocate(isq_q)
    deallocate(s_q)
    deallocate(sxq_q)

  end  subroutine deallocate_phonon_freq_grid





End Module phonon_freq_grid
