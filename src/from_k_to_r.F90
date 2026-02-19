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

subroutine from_k_to_r(nrpts, nrpts_q, irvec, irvec_q, ndegen, kpt_latt, stdout)

  use w90_constants, only : dp
  use wannier_window, only : num_kpts, num_wann, kpt_all, u_mat, eig_ham_wann, gw_R, &
    u_matrix, u_matrix_q, gop, ham_r
  use cpu_timing, only : time_k2r_g, time_k2r_H
  use input_param, only: read_dumped_gR, calculation, dump_gR, gR_filename, ascii_G_and_H,diel
  use espresso_dynamical_matrix, only : xk_r, nmodes, xq,nat
  use kq_points, only : nq
  use io_var, only : io_time, io_file_unit
  use parallel_var, only:  idx_k_pp, idx_q_pp, pe_id, ionode,nproc
  use w90_comms, only: comms_gatherv,comms_array_split,comms_barrier
  use computing_var, only:  g_op_k_local,g_op_r,g_op_r_local,diel_term,&
                            gw_R_comm, gop_comm
  use io_var, only:  info,error
  use header, only: epiq_subsection, epiq_time
  use control_flags, only :do_commutator


  implicit none
  include 'mpif.h'

  integer :: nrpts, nrpts_q, stdout
  integer :: irvec(3,3*num_kpts), ndegen(3*num_kpts)
  integer :: irvec_q(3,3*nq)
  real(kind=dp) :: kpt_latt(3, num_kpts)
  ! internal
  integer :: iqph, iounit, iq

  integer, dimension(nproc) :: counts,displs
  !--------------------------------------------------
  !        Transform e_k in and H_R
  !
  !--------------------------------------------------


  allocate(ham_r(num_wann,num_wann,nrpts))


  if(.not.read_dumped_gR) then
    call epiq_subsection('Fourier transform of H')

    call plot_get_Hamil(num_kpts,num_wann,nrpts,irvec,ndegen, &
      eig_ham_wann,kpt_all,u_mat,ham_r)

    time_k2r_H(2)=io_time()
    call epiq_time(time_k2r_H(2)-time_k2r_H(1))
  endif

  !--------------------------------------------------
  !        Transform g_op in gw_R
  !         only on the electron R coordinate,
  !        needed for smooth phonon
  !  Warning, the last dimension of gw_R is
  !  different in this case (nq) and not nrpts_q
  !--------------------------------------------------

  call comms_array_split(nq, counts, displs)

  if(calculation.eq.'phonon_frequency_grid') then
    allocate(g_op_r_local(num_wann,num_wann,nmodes,nrpts,size(idx_q_pp) ))
    if(ionode)then
      allocate (g_op_r(num_wann,num_wann,nmodes,nrpts,nq), stat=info)
      if (info /= 0) call error('from_k_to_r','Error in allocating gop in dis_main',info)
      g_op_r=(0.d0,0.d0)
    else
      allocate (g_op_r(0,0,0,0,0), stat=info)
      if (info /= 0) call error('from_k_to_r','Error in allocating gop in dis_main for non-ionode',info)
    endif
  else
    allocate(g_op_r_local(num_wann,num_wann,nmodes,nrpts,nrpts_q ))
    allocate (g_op_r(num_wann,num_wann,nmodes,nrpts,nrpts_q), stat=info)
    if (info /= 0) call error('from_k_to_r','Error in allocating gop in dis_main',info)
    g_op_r=(0.d0,0.d0)
  end if






  if(calculation.eq.'phonon_frequency_grid') then

    time_k2r_g(1)=io_time()


    call epiq_subsection('Fourier transform transform of g (electron coordinate only)')
    do iq=1,size(idx_q_pp)
      iqph = idx_q_pp(iq)
      !print*,pe_id,g_op_k_local(1,1,1,1,iq)
      call plot_get_Or_pro(nrpts,num_kpts,num_wann,xk_r,u_matrix_q(1,1,1,iqph),u_matrix &
        ,irvec,nmodes,g_op_k_local(1,1,1,1,iq),g_op_r_local(1,1,1,1,iq))

    enddo
    time_k2r_g(2)=io_time()
    write(stdout,*) '... done in ',time_k2r_g(2)-time_k2r_g(1), ' seconds'

    !print*,'local',pe_id,g_op_r_local(1,1,1,1,1)

    !---------------------------------------------------------------
    !        Dump/Read matrix elements in real space               |
    !---------------------------------------------------------------
    call comms_gatherv(g_op_r_local, num_wann*num_wann*nmodes*nrpts*counts(pe_id), &
      g_op_r, num_wann*num_wann*nmodes*nrpts*counts, num_wann*num_wann*nmodes*nrpts*displs)

    !if(ionode)then
    !print*,'global',g_op_r(1,1,1,1,1)
    !print*,'global',g_op_r(1,1,1,1,2)
    !endif


    !if(ionode)then
    !if(dump_gR) then
    !iounit=io_file_unit()
    !if(.not.ascii_G_and_H) then
    !call dump_g_and_H(num_wann,nmodes,nrpts,nq,g_op_r,ham_r,iounit,gR_filename)
    !else
    !call dump_g_and_H_ascii(num_wann,nmodes,nrpts,nq,g_op_r,ham_r,iounit,gR_filename)
    !endif
    !close(iounit)
    !endif
    !endif




  else !calculation.ne.'phonon_frequency_grid'
    !allocate(gw_R(num_wann,num_wann,nmodes,nrpts,nrpts_q))


    !--------------------------------------------------
    !        Transform g_op  in gw_R_el,R_ph
    ! and for the Resonant Raman case
    ! I also transform the dipole
    !--------------------------------------------------
    if (diel) then
      allocate (diel_term(3*nat))
    endif

    if(.not.read_dumped_gR) then
      time_k2r_g(1)=io_time()
      call epiq_subsection('Fourier transform transform of g')
      !write(stdout,*)
      !write(stdout,*) ' number of points in R_el wigner seitz cell = ', nrpts
      !write(stdout,*) ' number of points in R_ph wigner seitz cell = ', nrpts_q
      !write(stdout,*)

      !print*,'local k',pe_id,g_op_k_local(1,1,1,1,1),g_op_k_local(1,1,1,1,2)



      call plot_get_O_r_R_pro(nrpts,nrpts_q,num_kpts,nq,num_wann,xk_r,xq,u_matrix,&
        u_matrix_q,irvec,irvec_q,nmodes,g_op_k_local,g_op_r_local)


      !deallocate(g_op_k_local)

      !collect results from different processors
      call mpi_barrier(MPI_COMM_WORLD,info)
      if (info /= 0) call error('from_k_to_r','Error in mpi_barrier ',info)
      !call MPI_reduce( g_op_r_local, g_op_r,  num_wann*num_wann*nmodes*nrpts*nrpts_q, &
      !MPI_DOUBLE_COMPLEX, MPI_SUM, 0, MPI_COMM_WORLD, info)   ! Babby


      !print*,'local ',pe_id,g_op_r_local(1,1,1,1,1)


      call MPI_allreduce( g_op_r_local, g_op_r,  num_wann*num_wann*nmodes*nrpts*nrpts_q, &
        MPI_DOUBLE_COMPLEX, MPI_SUM,  MPI_COMM_WORLD, info)   ! Babby
      if (info /= 0) call error('from_k_to_r','Error in mpi_allreduce ',info)


      !print*,'global ',pe_id,g_op_r(1,1,1,1,1)


      time_k2r_g(2)=io_time()
      call epiq_time(time_k2r_g(2)-time_k2r_g(1))
      time_k2r_H(1)=io_time()



      !---------------------------------------------------------------
      !        Transform g_op in gw_R_comm  (dipole matrix element)  |
      !---------------------------------------------------------------


      if(do_commutator) then

        allocate(gw_R_comm(num_wann,num_wann,3,nrpts))

        time_k2r_g(1)=io_time()
        call epiq_subsection('Fourier transform transform of commutator')

        call plot_get_Or(nrpts,num_kpts,num_wann,kpt_latt,u_matrix, &
          u_matrix,irvec,3,gop_comm,gw_R_comm)


        time_k2r_g(2)=io_time()
        call epiq_time(time_k2r_g(2)-time_k2r_g(1))

        deallocate(gop_comm)

      endif



      if(ionode)then
        if(dump_gR) then
          iounit=io_file_unit()
          write(stdout,"(6x,'Dumping file ',a)") gR_filename

          if(.not.ascii_G_and_H) then
            call dump_g_and_H(num_wann,nmodes,nrpts,nrpts_q,g_op_r,ham_r,iounit,gR_filename)
          else
            call dump_g_and_H_ascii(num_wann,nmodes,nrpts,nrpts_q,g_op_r,ham_r,iounit,gR_filename)
          endif
          close(iounit)
        endif
      endif
      !write(stdout,"(6x,'End of Fourier transforms k->r',/)")

    elseif(read_dumped_gR) then
      write(stdout,"(6x,'Reading dumped G and H',/)")
      iounit=io_file_unit()
      if(do_commutator) &
        allocate(gw_R_comm(num_wann,num_wann,3,nrpts))

      if(.not.ascii_G_and_H) then
        call read_g_and_H_from_file(num_wann,nmodes,nrpts,nrpts_q,g_op_r,ham_r,iounit,gR_filename)
      else
        call read_g_and_H_ascii_from_file(num_wann,nmodes,nrpts,nrpts_q,g_op_r,ham_r,iounit,gR_filename)
      endif
      close(iounit)
    endif

  endif




end subroutine from_k_to_r
