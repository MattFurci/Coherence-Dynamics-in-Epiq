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

subroutine migdal_eliashberg_main()
  use w90_constants, only : pi,twopi,bohr,dp,ryd2ev  ! some constants
  use utility                                        ! some useful functions
  use diel_constants                                 ! for the polar case
  use parallel_var                                   ! for parallel execution
  use io_var, only : stdout, io_time                 ! for output and timing
  use linewidth                                      ! linewidth module
  use espresso_dynamical_matrix                      ! dynamical matrices variables
  use relaxation                                     ! el. relaxation time module
  use double_resonant_raman                          ! double resonant Raman module
  use wannier_window                                 ! Wannier related variables
  use kq_points                                      ! k and q point variables
  use cpu_timing                                     ! execution timing
  use input_param                                    ! input processing
  use symmetry_q                                     ! small group of q symmetry module
  use control_flags                                  ! some control parameters for the calculation 
  use migdal                                         ! some variables for M.E. calculation
  use header                                         ! header of EPIq
  use dump_matrix                                    ! dump matrix for step 1
  use phonon_freq_grid                               ! first step of frequency interpolation
  use phonon_freq                                    ! second step of frequency interpolation
  use computing_var                                  ! some extra variables
  IMPLICIT NONE

  !external functions for smearing
  REAL(kind=dp)                 :: w0gauss,wgauss,dos_ef  
  INTEGER                       :: dyn_buffer_size


    if(noncolin) then
      write(stdout,*) 'not yet implemented for non collinear case'
      stop
    endif
    !
    !  For ME calculation xq_int is actually k+q 
    !

    allocate(efermi_calc(1))

    if(lnkfs) then
      !
      ! We choose random points on FS
      !
      allocate(bands(num_wann, nk_int))
      !we produce a Fermi surface to plot the gap.
      call  FS_compute(nk1ef, nk2ef, nk3ef, nk_int, xk_int, nrpts, &
        ndegen, irvec, nel, nel_r, bands, sigma_me, ME_Fermi_thickness,&
        efermi_calc, stdout)
      call  generate_k_points_random_on_FS(nk1ef, nk2ef, nk3ef, nk_int, xk_int, nrpts, &
        ndegen, irvec, nel, nel_r, bands, sigma_me, ME_Fermi_thickness,&
        efermi_calc, stdout)
      else

      nk_tot_gen=nk_int
      allocate(bands_guess(num_wann, nk_tot_gen))
      allocate(xk_guess(3,nk_tot_gen))

      xk_guess=xk_int

      if(ef_from_input) then
        efermi_calc=efermi
        write(stdout,*) '   The Fermi level (eV) is set from input to ',efermi_calc
      else
        do k=1,nk_tot_gen
          call interpolate_bands(nrpts,ndegen,num_wann,xk_guess(1,k),irvec,&
            bands_guess(1,k),ham_r)
        enddo
        call look_for_Fermi_level_nc(nel,nel_r,num_wann,nk_tot_gen,wk,bands_guess,&
          efermi,efermi_calc(1),&
          sigma_me,0,noncolin)     
      endif

      deallocate(xk_int)

      nk_int=0

      do k=1,nk_tot_gen
        wannierloop : do i=1,num_wann
          if (dabs(bands_guess(i,k)-efermi_calc(1)).lt.ME_Fermi_thickness) then
            nk_int=nk_int+1
            exit wannierloop
          endif
        enddo wannierloop
      enddo


      allocate(xk_int(3,nk_int))
      allocate(bands(num_wann, nk_int))

      ikcnt=0
      do k=1,nk_tot_gen
        do i=1, num_wann
          if(dabs(bands_guess(i,k)-efermi_calc(1)).lt.ME_Fermi_thickness) then
            ikcnt=ikcnt+1
            xk_int(1:3,ikcnt)=xk_guess(1:3,k)
            bands(1:num_wann,ikcnt)=bands_guess(1:num_wann,k)
            exit
          endif
        enddo
      enddo

      deallocate(xk_guess)
      deallocate(bands_guess)

      ! here nk_int is the number of k on the FS 
    endif

    nq_int=nk_int/nproc

    allocate(xq_int(3,nq_int))
    allocate(imap_par_q(nq_int))

    do j=1,nproc
      if(j.eq.pe_id) then
        do iqph=1,nq_int
          xq_int(1:3,iqph)=xk_int(1:3,(j-1)*nq_int+iqph)
          imap_par_q(iqph)=(j-1)*nq_int+iqph
        enddo
      endif
    enddo


    if(use_matsubara_sym) then
      call migdal_eliashberg_symmetric(nrpts, nrpts_q, irvec, irvec_q, ndegen, ndegen_q, &
        g_int, real_lattice, recip_lattice, nel, nel_r,bands,efermi_calc, stdout)
    else
      return
    endif

    call time_report_kq(calculation,stdout)

    deallocate(efermi_calc)
    deallocate(bands)
    deallocate(xq_int)
    deallocate(imap_par_q)
    return

    !$$$$$$$$$$$$$$$$$$$$$$$
    end subroutine
