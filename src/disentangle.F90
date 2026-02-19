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


!  $$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$
!  $
!  $       DISENTANGLEMENT
!  $
!  $$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$

!  Warning, commutator is also read from here but it should not.
! This reading has to be removed.

subroutine disentangle_g_H_comm(nq, indexk, indexkpq, eig_ham_wann)
  use w90_constants, ONLY :dp,bohr
  use input_param, ONLY : read_dumped_gR, calculation,commutator_file,&
    real_lattice,recip_lattice,old_wannier_format
  use wannier_window, ONLY : num_wann, have_disentangled, lwindow, num_bands, ndimwin, &
    & eigval, num_kpts, u_matrix_q_opt, u_matrix_opt, u_opt
  use cpu_timing, ONLY : time_dis_gop, time_dis_H
  use espresso_dynamical_matrix, ONLY : nmodes, g_matrix, celldm
  use io_var, only : io_file_unit, io_time
  use parallel_var, only:  idx_k_pp, idx_q_pp,pe_id,ionode, nproc,&
    loop_percentage
  use io_var, only:  info,error,stdout
  use w90_comms, only: comms_gatherv,comms_array_split
  use computing_var, only:  g_op_k,g_op_k_local, gop_comm
  use header
  use utility, only: utility_cart_to_frac,utility_frac_to_cart
  use control_flags, only :do_commutator

  implicit none
  INTEGER :: nq
  INTEGER :: indexk(num_kpts), indexkpq(num_kpts,nq)


  REAL(kind=dp)     :: eig_ham_wann(num_wann,num_kpts)
  !COMPLEX(kind=dp), allocatable :: gop(num_wann,num_wann,nmodes,num_kpts,nq)
  COMPLEX(kind=dp), allocatable :: gop(:,:,:,:,:)
  !COMPLEX(kind=dp) :: gop_comm(num_wann,num_wann,3,num_kpts)

  ! internal
  INTEGER :: iqph, i, j, k, ik, iq, n, m, counter, counteri, counterj
  INTEGER :: ipol, jpol, jbnd, ibnd
  INTEGER :: iounit
  REAL(kind=dp), allocatable :: eig(:,:)
  COMPLEX(kind=dp), ALLOCATABLE :: g_scra(:,:,:,:)      ! scratch g-matrix
  COMPLEX(kind=dp), ALLOCATABLE :: comm(:,:,:,:)
  ! commutator read from file

  COMPLEX(kind=dp), allocatable:: gop_local(:,:,:,:,:)
  integer, dimension(nproc) :: counts,displs

  COMPLEX(kind=dp), allocatable:: g(:,:,:,:,:)
  COMPLEX(kind=dp), allocatable:: g_local(:,:,:,:)
  if(.not.read_dumped_gR) then

    !------------------------------------------------------------
    !       Now we disentangle the gop matrix from the g_matrix |
    !-----------------------------------------------------------


    call epiq_section('Disentanglement')

    time_dis_gop(1)=io_time()

    call epiq_subsection('Disentangling gop')

    call comms_array_split(nq, counts, displs)


    !if (ionode) then

    !write(stdout,*) 'Disentangling gop ...',num_wann,num_wann,nmodes,num_kpts,nq
    !allocate (gop(num_wann,num_wann,nmodes,num_kpts,nq), stat=info)
    !if (info /= 0) call error('disentangle','Error in allocating gop in dis_main',info)
    !gop=(0.d0,0.d0)
    !endif

    allocate(g_op_k_local(num_wann,num_wann,nmodes,num_kpts,size(idx_q_pp)), stat=info)
    if (info /= 0) call error('disentangle','Error in allocating gop_local in dis_main',info)
    g_op_k_local=(0.d0,0.d0)


    if(have_disentangled) then
      allocate(g_scra(num_bands,num_bands,nmodes,num_kpts))
      !do iqph=1,nq
      do iq=1,size(idx_q_pp)
        if(ionode)&
          call loop_percentage("Disentangling q:",iq,size(idx_q_pp))
        iqph = idx_q_pp(iq)

        g_scra=CMPLX(0.0,0.0)

        do k=1,num_kpts
          !do ik=1,size(idx_k_pp)
          !k = idx_k_pp(ik)
          counterj=0
          do j=1,num_bands
            if(lwindow(j,k)) then
              counterj=counterj+1
              counteri=0
              do i=1,num_bands
                if(lwindow(i,indexkpq(k,iqph))) then
                  counteri=counteri+1
                  g_scra(counteri,counterj,:,k)=g_matrix(i,j,:,k,iq)
                endif
              enddo
            endif
          enddo
        enddo

        !g_matrix(:,:,:,:,iqph)=g_scra(:,:,:,:)

        do k=1,num_kpts
          do i=1,num_wann
            do j=1,num_wann
              do m=1,ndimwin(indexkpq(k,iqph))
                do n=1,ndimwin(k)
                  g_op_k_local(i,j,:,k,iq)=g_op_k_local(i,j,:,k,iq)+ &
                    !gop(i,j,:,k,iqph)=gop(i,j,:,k,iqph)+ &
                  !conjg(u_matrix_q_opt(m,i,k,iqph))*g_matrix(m,n,:,k,iqph)*u_matrix_opt(n,j,k)
                  conjg(u_matrix_q_opt(m,i,k,iqph))*g_scra(m,n,:,k)*u_matrix_opt(n,j,k)
                enddo
              enddo
            enddo
          enddo
        enddo
      enddo
      deallocate(g_scra)
    else
      do iq=1,size(idx_q_pp)
        iqph = idx_q_pp(iq)
        g_op_k_local(:,:,:,:,iq)=g_matrix(:,:,:,:,iq)
      end do
    endif





    !collect results from different processors

    !print*
    !print*,pe_id,g_op_local(1,1,1,1,1)
    !print*

    !call comms_gatherv(g_op_local, num_wann*num_wann*nmodes*num_kpts*counts(pe_id), &
    !g_op, num_wann*num_wann*nmodes*num_kpts*counts, num_wann*num_wann*nmodes*num_kpts*displs)

    time_dis_gop(2)=io_time()
    call epiq_time(time_dis_gop(2)-time_dis_gop(1))


    !print*,g_op(1,1,1,1,1)
    !print*,g_op(1,1,1,1,2)




    if(do_commutator) then
      !if(.false.) then

      allocate(comm(num_bands,num_bands,num_kpts,3))
      comm = 0
      call epiq_subsection('Reading commutator')

      call read_operator(commutator_file,3,.not.old_wannier_format,comm)
      ! call read_operator(commutator_file,3,.false.,comm)

      call epiq_subsection('Disentangling commutator')

      allocate(g_scra(num_bands,num_bands,num_kpts,3))

      g_scra=CMPLX(0.d0,0.d0)


      if(have_disentangled) then

        do k=1,num_kpts
          counterj=0
          do j=1,num_bands
            if(lwindow(j,k)) then
              counterj=counterj+1
              counteri=0
              do i=1,num_bands
                if(lwindow(i,k)) then
                  counteri=counteri+1
                  g_scra(counteri,counterj,k,:)=comm(i,j,k,:)
                endif
              enddo
            endif
          enddo
        enddo



        ! comm = CMPLX(0.0,0.0)
        ! do ipol=1,3
        !    do k=1,num_kpts
        !       do m=1,ndimwin(k)
        !          do n=1,ndimwin(k)
        !             comm(n,m,k,ipol)=g_scra(n,m,k,ipol)
        !          enddo
        !       enddo
        !    enddo
        ! enddo





        gop_comm=CMPLX(0.d0,0.d0)
        do k=1,num_kpts
          do ipol=1,3
            do i=1,num_wann
              do j=1,num_wann
                do m=1,ndimwin(k)
                  do n=1,ndimwin(k)
                    gop_comm(i,j,ipol,k)=gop_comm(i,j,ipol,k)+ &
                      conjg(u_matrix_opt(m,i,k))*g_scra(m,n,k,ipol)*u_matrix_opt(n,j,k)
                  enddo
                enddo
              enddo
            enddo
          enddo
        enddo
      else
        do ipol=1,3
          do k=1,num_kpts
            do i=1,num_wann
              do j=1,num_wann
                gop_comm(i,j,ipol,k)=comm(i,j,k,ipol)
              enddo
            enddo
          enddo
        enddo
      endif

      ! call write_operator('comm.dat',num_kpts,num_bands,3,comm,1)
      deallocate(comm)

      ! call write_operator('g_scra.dat',num_kpts,num_bands,3,g_scra,1)
      deallocate(g_scra)

      ! call write_operator('gop_comm.dat',num_kpts,num_wann,3,gop_comm,2)

    endif !!! do commutator

    !--------------------------------------------------
    !        Disentangle    the Hamiltonian           |
    !-------------------------------------------------

    time_dis_H(1)=io_time()
    call epiq_subsection('Disentangling Hamiltonian')

    allocate(eig(num_bands,num_kpts))

    if(have_disentangled) then

      ! slim down eigval to contain states within the outer window

      do k=1,num_kpts
        counter=0
        do j=1,num_bands
          if(lwindow(j,k)) then
            counter=counter+1
            eig(counter,k)=eigval(j,k)
          end if
        end do
      end do

      ! rotate eigval into the optimal subspace
      ! in general eigval would be a matrix at each kpoints
      ! but we choose u_matrix_opt such that the Hamiltonian is
      ! diagonal at each kpoint.

      eig_ham_wann=0.d0
      do k=1,num_kpts
        do i=1,num_wann
          do m=1,ndimwin(indexk(k))
            eig_ham_wann(i,k)=eig_ham_wann(i,k)+eig(m,k)*&
              conjg(u_opt(m,i,k))*u_opt(m,i,k)
          enddo
        enddo
      enddo
      !           eig_ham_wann=eig_ham_wann*ryd2eV
    else
      eig_ham_wann(1:num_wann,:)=eigval(1:num_wann,:)
    endif


    time_dis_H(2)=io_time()
    call epiq_time(time_dis_H(2)-time_dis_H(1))



  endif

  !%% end of disentanglement sub
end subroutine disentangle_g_H_comm


