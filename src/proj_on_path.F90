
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

!
! This module has all the varaibles needed to calculate
!   the operator along the kpath
!
Module proj_on_path
   use w90_constants, only :dp
   implicit none
   integer :: elph_proj_unit,comm_proj_unit
   complex(dp), allocatable :: elph_on_path(:,:,:,:), elph_on_path_local(:,:,:,:)
   complex(dp), allocatable :: comm_on_path(:,:,:,:), comm_on_path_local(:,:,:,:)

   complex(kind=dp), ALLOCATABLE :: g_int_minus(:,:,:),g_mu_minus(:,:,:),zz_interp_minus(:,:,:), &
      dyn_interp_minus(:,:,:)
   REAL(kind=dp), ALLOCATABLE    ::  xq_int_minus(:,:),w_interp_minus(:,:)

contains


   subroutine openfile_proj_on_path()
      use io_var, only :  stdout,io_file_unit
      use input_param, only : read_modes,Fourier_interp_dyn, &
         interp_dyn_file, prefix, interp_mode_file,out2json
      use espresso_dynamical_matrix, only :  noncolin
      use computing_var, only:idynunit,jsonunit
      use parallel_var, only:nd_nmbr, ionode
      implicit none

      if(noncolin) then
         write(stdout,'( "   non collinear calculation ")')
      endif


      if(Fourier_interp_dyn) then
         write(stdout,*) '  Fourier interpolating dynamical matrices'
      elseif(.not.Fourier_interp_dyn.and.read_modes) then
         write(stdout,*) '  reading phonon modes from file' &
            ,trim(adjustl(interp_mode_file))
      elseif(.not.Fourier_interp_dyn.and..not.read_modes) then
         write(stdout,*) '  reading dynamical matrices from file',&
            trim(adjustl(interp_dyn_file))
      endif





      if(.not.Fourier_interp_dyn) then
         !
         ! open file with interpolated phonon eigenmodes (reading)
         !
         if(read_modes) then
            call openfile_interp_modes(idynunit,interp_mode_file)
            !idynunit=io_file_unit()
            !open(unit=idynunit,file=trim(adjustl(interp_mode_file)),&
            !status='unknown',form='formatted')
            !rewind(idynunit)
         else
            idynunit=io_file_unit()
            open(unit=idynunit,file=trim(adjustl(interp_dyn_file)),&
               status='unknown',form='formatted')
            rewind(idynunit)
         endif
      endif

      !
      ! eig_int and eig_int_q are in eV
      ! g_int is in eV/bohr
      !

      !
      ! open file with results (writing)
      !

      if (ionode)then
         elph_proj_unit=io_file_unit()
         open(unit=elph_proj_unit,file= &
         ! trim(adjustl(prefix))//'_elph-proj.pe_'//trim(adjustl(nd_nmbr))//'.d',status='unknown',form='formatted')
            trim(adjustl(prefix))//'_elph-proj.d',status='unknown',form='formatted')
      end if

      if (ionode)then
         comm_proj_unit=io_file_unit()
         open(unit=comm_proj_unit,file= &
            trim(adjustl(prefix))//'_comm-proj.d',status='unknown',form='formatted')
      end if

      !if(out2json) then
      !jsonunit=io_file_unit()
      !open(unit=jsonunit,file= &
      !trim(adjustl(prefix))//'_lambda.pe_'//trim(adjustl(nd_nmbr))//'.json',&
      !status='unknown',form='formatted')
      !rewind(jsonunit)
      !endif

      !endif
   end subroutine openfile_proj_on_path

   subroutine closefile_proj_on_path()
      use computing_var, only:idynunit!,jsonunit

      close(idynunit)
      !close(jsonunit)
      close(elph_proj_unit)
      close(comm_proj_unit)

   end subroutine closefile_proj_on_path


   subroutine allocate_proj_on_path()

      use input_param, only : nsigma,read_modes,Fourier_interp_dyn,bandres_lw
      use computing_var
      use espresso_dynamical_matrix
      use wannier_window, only :  num_wann
      use kq_points
      use io_var, only: stdout
      implicit none

      !external functions
      INTEGER                       :: dyn_buffer_size

      !
      ! I determine the buffer size for reading the dynamical matrices.
      !

      nq_buffer=dyn_buffer_size(nq_int,nmodes,memory_dyn)
      write(stdout,*) '  Buffer size for dynamical matrix is nq_buffer=',nq_buffer

      if(.not.read_modes.or.Fourier_interp_dyn)  allocate(dyn_interp(nmodes,nmodes,nq_buffer))

      allocate(w_interp(nmodes,nq_buffer))
      allocate(zz_interp(nmodes,nmodes,nq_buffer))

      allocate(g_int_minus(num_wann,num_wann,nmodes))
      allocate(g_mu_minus(num_wann,num_wann,nmodes))
      allocate(eig_int_minusq(num_wann))
      allocate(chi_int(num_wann,num_wann,3))
      allocate(chi_int_q(num_wann,num_wann,3))
      allocate(chi_int_minusq(num_wann,num_wann,3))
      allocate(xq_int_minus(3,nq_int))

   end  subroutine allocate_proj_on_path

   subroutine deallocate_proj_on_path()
      use espresso_dynamical_matrix
      use computing_var
      use input_param, only : read_modes,Fourier_interp_dyn,bandres_lw
      use parallel_var, only :  ionode
      implicit none

      deallocate(efermi_calc)

      IF(ionode)then
         deallocate(elph_on_path)
         deallocate(comm_on_path)
      ENDIF

      deallocate(w_interp)
      deallocate(zz_interp)

      deallocate(chi_int,chi_int_minusq,chi_int_q)
      deallocate(g_int_minus,g_mu_minus)

      deallocate(eig_int_minusq)
      !deallocate(w_interp_minus)
      !deallocate(zz_interp_minus)

      if(.not.read_modes.or.Fourier_interp_dyn) deallocate(dyn_interp)

   end  subroutine deallocate_proj_on_path


   subroutine project_on_path()
      use input_param, only : dsigma,degauss, ngauss,sigma_min,thr_compute_k, &
         nsigma, efermi,ef_from_input, real_lattice,recip_lattice, &
         diel,wan_start,wan_end,commutator_file,out2json,verbosity,prefix
      use control_flags, only :  compute_k, do_commutator
      use computing_var
      use parallel_var, only :  idx_q_pp,pe_id,nd_nmbr,&
         best_parall_k_VS_q,idx_k_pp,ionode,&
         loop_percentage,serialize_index_array,nproc,parallelize_index_array
      use cpu_timing
      use kq_points
      use dielectric
      use io_var, only : io_time,warning,stdout,error,open_file
      use w90_constants, only : pi,twopi,ryd2ev, bohr,dp,cmplx_0
      use espresso_dynamical_matrix
      use wannier_window
      use utility, only : utility_frac_to_cart, transf_gcart_normal_modes_basis
      use w90_comms, only : comms_gatherv,comms_array_split,comms_barrier
      use header, only : epiq_subsection

      implicit none
      !logical ::parallel_on_k
      integer :: ik,file_unit
      integer :: nstart,idx,i_el,i_deg
      integer,allocatable :: n_deg(:),deg_idx(:)
      real(kind=dp) :: real_tmp, xk_int_crys(3,nk_int), thrs_deg = 2.d-2
      complex(kind=dp) :: tmp_real
      complex(kind=dp) :: g_int_q(num_wann,num_wann,nmodes,nrpts)
      complex(kind=dp)              :: g_int_mq(num_wann,num_wann,nmodes,nrpts)
      integer, dimension(nproc) :: counts,displs


      REAL(KIND=DP), allocatable   :: bands_local(:,:)

      if (wan_end.eq.0) wan_end = num_wann
      !call best_parall_k_VS_q(parallel_on_k,nq_int,idx_q_pp,nk_int,idx_k_pp,&
      !nk_int_ph,idx_k2_pp,force_q=.false.)

      !if(.not.parallel_on_k)then
      !call comms_array_split(nq_int, counts, displs)
      !nq_buffer=min(nq_buffer,counts(pe_id))
      !endif
      call comms_array_split(nk_int, counts, displs)
      call parallelize_index_array(nk_int,idx_k_pp)
      call serialize_index_array(nq_int,idx_q_pp)

      allocate(elph_on_path_local(num_wann,num_wann,nmodes,size(idx_k_pp)))
      allocate(comm_on_path_local(num_wann,num_wann,3,size(idx_k_pp)))

      allocate(bands_local(num_wann,size(idx_k_pp)))

      if(ionode)then
         allocate(elph_on_path(num_wann,num_wann,nmodes,nk_int))
         allocate(comm_on_path(num_wann,num_wann,3,nk_int))
         if(allocated(bands)) deallocate(bands)
         allocate(bands(num_wann,nk_int))
      endif

      if(do_commutator) then
         call epiq_subsection('Projection of elph coupling and velocity')
      else
         call epiq_subsection('Projection of elph coupling')
      endif

      time_interpolate(2)=io_time()
      time_transf_g(2)=io_time()
#ifdef TIMING
      time_fft_r2k_int(2)=io_time()
      time_get_Uint(2)=io_time()
      time_UgU(2)=io_time()
#endif

      ! if(verbosity.eq.'high')then
      !    if(ionode)then
      !       write(stdout,*) 'Writing k mesh file ', 'kmesh2.dat'
      !       open (777, FILE='kmesh2.dat', form='formatted',   IOSTAT=ios)
      !       if(ios.ne.0)  write(stdout,*) 'problem opening file ', 'kmesh.dat'
      !       do k=1,nk_int
      !          write(777,*) (xk_int(i,k),i=1,3),wk(k)
      !       enddo
      !       close(777)
      !    end if
      ! end if


      do ik=1,nk_int
         call utility_frac_to_cart(xk_int(:,ik),xq_s(:),recip_lattice*celldm(1)*bohr/twopi)
         xk_int_crys(:,ik)=xq_s(:)
      enddo


      do iq=1,size(idx_q_pp)
         if(ionode)&
            call loop_percentage("Project: q loop: ",iq,size(idx_q_pp))
         iqph=idx_q_pp(iq)

         ! call write_operator('g_op_k_local.dat',nk_int,num_wann,nmodes,g_op_k_local(:,:,:,:,iq),2)

         call get_dyn_mat_int(iq,iqph,iqph_start_buf,nq_buffer,w_interp,zz_interp)
         !zz_interp_minus = conjg(zz_interp)
         !w_interp_minus = w_interp

         time_interpolate(1)=io_time()
         if(do_commutator) then
            call interp_g_and_chi_on_q(xq_int(1,iqph), irvec_q,ndegen_q, &
               num_wann,nmodes, nrpts, nrpts_q , g_int_q, g_int_mq, g_op_r,&
               num_kpts, nq, eig_int_q)
         else
            call interp_on_q(xq_int(1,iqph),irvec_q,ndegen_q, &
               num_wann,nmodes, nrpts,nrpts_q, g_int_q,g_op_r,nq, &
               eig_int_q)
         endif
         time_interpolate(2)=time_interpolate(2)+io_time()-time_interpolate(1)



         DO ik=1,size(idx_k_pp)
            k = idx_k_pp(ik)
            if(ionode)&
               call loop_percentage("Project: k loop: ",ik,size(idx_k_pp))

            k_int=xk_int(:,k)
            time_interpolate(1)=io_time()
            if(do_commutator) then
               call interp_g_and_chi_on_k_after_q(k_int, irvec, xq_int(1,iqph), irvec_q, ndegen, ndegen_q, &
                  num_wann,nmodes, ham_r ,nrpts, nrpts_q , g_int, g_int_minus, g_int_q, g_int_mq, chi_int, chi_int_q, chi_int_minusq,&
                  gw_R_comm, num_kpts, nq, eig_int,eig_int_q, eig_int_minusq)

               ! call interp_g_and_chi_on_k_and_q(k_int, irvec, xq_int(1,iqph), irvec_q, ndegen, ndegen_q, &
               !    num_wann,nmodes, ham_r ,nrpts, nrpts_q , g_int, g_int_minus, g_op_r, chi_int, chi_int_q, chi_int_minusq,&
               !    gw_R_comm, num_kpts, nq, eig_int,eig_int_q, eig_int_minusq)


            else
               call interp_on_k_after_q(k_int, irvec, xq_int(1,iqph),irvec_q,ndegen,ndegen_q, &
                  num_wann,nmodes, ham_r ,nrpts,nrpts_q, g_int,g_int_q,g_op_r,num_kpts, nq, &
                  eig_int,eig_int_q)
            endif
            bands_local(:,ik) = eig_int(:)

            time_interpolate(2)=time_interpolate(2)+io_time()-time_interpolate(1)
            time_transf_g(1)=io_time()
            call transf_gcart_normal_modes_basis(num_wann,nmodes,zz_interp(:,:,iq-iqph_start_buf),g_int,g_mu)
            time_transf_g(2)=time_transf_g(2)+io_time()-time_transf_g(1)

            ! DEBGUG
            ! do nu=1,nmodes
            !    do m=1,num_wann
            !       do l=1,num_wann
            !          elph_on_path_local(l,m,nu,ik) = abs( g_mu(l,m,nu) ) ! cos'e' g_int_q?
            !          ! write(stdout,'(4(i6,2x),4(es14.7,2x) )') k,nu,l,m,eig_int(l),w_interp(nu,iq),elph_on_path_local(l,m,nu,ik)
            !       enddo
            !    enddo
            ! enddo
            ! DEBGUG

            ! symmetrizing w.r.t. the bra
            call find_array_degeneracy(eig_int,deg_idx,n_deg,thrs_deg)
            do nu=1,nmodes
               do l=1,num_wann
                  nstart = 1
                  do i_deg=1,size(n_deg)
                     tmp_real = cmplx_0
                     do i_el = nstart,nstart+n_deg(i_deg)-1
                        idx = deg_idx(i_el)
                        ! tmp_real =   tmp_real + g_mu(idx,l,nu) 
                        ! tmp_real =   tmp_real + g_mu(idx,l,nu) * g_mu(idx,l,nu) !/n_deg(i_deg)
                        tmp_real =   tmp_real + g_mu(idx,l,nu)*conjg(g_mu(idx,l,nu)) !/n_deg(i_deg)
                     end do

                     do i_el = nstart,nstart+n_deg(i_deg)-1
                        idx = deg_idx(i_el)
                        ! elph_on_path_local(idx,l,nu,ik) =  abs( tmp_real /n_deg(i_deg) )
                        ! elph_on_path_local(idx,l,nu,ik) =  sqrt( tmp_real  )/n_deg(i_deg)
                        elph_on_path_local(idx,l,nu,ik) =  sqrt( tmp_real /n_deg(i_deg) )
                     end do

                     nstart = nstart + n_deg(i_deg)
                  end do
               end do
            end do


            ! symmetrizing w.r.t. the ket (different from bra at q!=0)
            call find_array_degeneracy(eig_int,deg_idx,n_deg,thrs_deg)
            do nu=1,nmodes
               do l=1,num_wann
                  nstart = 1
                  do i_deg=1,size(n_deg)
                     tmp_real = cmplx_0
                     do i_el = nstart,nstart+n_deg(i_deg)-1
                        idx = deg_idx(i_el)
                        ! tmp_real =   tmp_real + elph_on_path_local(l,idx,nu,ik) 
                        ! tmp_real =   tmp_real + elph_on_path_local(l,idx,nu,ik) * elph_on_path_local(l,idx,nu,ik) !/n_deg(i_deg)
                        tmp_real =   tmp_real + elph_on_path_local(l,idx,nu,ik)*conjg(elph_on_path_local(l,idx,nu,ik)) !/n_deg(i_deg)
                     end do

                     do i_el = nstart,nstart+n_deg(i_deg)-1
                        idx = deg_idx(i_el)
                        ! elph_on_path_local(l,idx,nu,ik) =  abs( tmp_real /n_deg(i_deg) )
                        elph_on_path_local(l,idx,nu,ik) =  sqrt( tmp_real /n_deg(i_deg))
                     end do

                     nstart = nstart + n_deg(i_deg)
                  end do
               end do
            end do


            ! symmetrizing w.r.t. the phonon frequency
            call find_array_degeneracy(w_interp(:,iq-iqph_start_buf),deg_idx,n_deg,thrs_deg)
            do l=1,num_wann
               do m=1,num_wann
                  nstart = 1
                  do i_deg=1,size(n_deg)
                     tmp_real = cmplx_0
                     do i_el = nstart,nstart+n_deg(i_deg)-1
                        idx = deg_idx(i_el)
                        ! tmp_real =   tmp_real + elph_on_path_local(l,m,idx,ik)
                        ! tmp_real =   tmp_real + elph_on_path_local(l,m,idx,ik) * elph_on_path_local(l,m,idx,ik) !/n_deg(i_deg)
                        tmp_real =   tmp_real + elph_on_path_local(l,m,idx,ik)*conjg(elph_on_path_local(l,m,idx,ik)) !/n_deg(i_deg)
                        ! if(n_deg(i_deg).gt.1)&
                           ! write(stdout,*)i_deg,i_el,idx,w_interp(idx,iq-iqph_start_buf),sqrt(tmp_real), sqrt(elph_on_path_local(l,m,idx,ik)*conjg(elph_on_path_local(l,m,idx,ik)))
                     end do

                     do i_el = nstart,nstart+n_deg(i_deg)-1
                        idx = deg_idx(i_el)
                        ! elph_on_path_local(l,m,idx,ik) =  abs( tmp_real / n_deg(i_deg) )
                        elph_on_path_local(l,m,idx,ik) =  sqrt( tmp_real / n_deg(i_deg) )
                        ! write(stdout,*)i_deg,i_el,idx,w_interp(idx,iq-iqph_start_buf),elph_on_path_local(l,m,idx,ik)
                     end do
                     ! write(stdout,*)

                     nstart = nstart + n_deg(i_deg)
                  end do
               end do
            end do






            if(do_commutator) then
               ! do nu=1,3
               !    do l=1,num_wann
               !       comm_on_path_local(ik,l,nu) = gop_comm(l,l,nu,k) ! chi_int(l,l,nu)
               !    end do
               ! end do
               ! chi_int(:,:,:)=gop_comm(:,:,:,k)

               ! symmetrizing w.r.t. the bra
               call find_array_degeneracy(eig_int,deg_idx,n_deg,thrs_deg)
               do nu=1,3
                  do l=1,num_wann
                     nstart = 1
                     do i_deg=1,size(n_deg)
                        tmp_real = cmplx_0
                        do i_el = nstart,nstart+n_deg(i_deg)-1
                           idx = deg_idx(i_el)

                           tmp_real =   tmp_real + chi_int(idx,l,nu)*conjg(chi_int(idx,l,nu)) !/n_deg(i_deg)
                           ! tmp_real =   tmp_real + real( chi_int(idx,l,nu) *conjg(chi_int(idx,l,nu)  ) )
                           ! if(n_deg(i_deg).gt.1)&
                           ! print*,i_deg,i_el,idx,eig_int(idx),tmp_real,chi_int(idx,l,nu)
                        end do

                        do i_el = nstart,nstart+n_deg(i_deg)-1
                           idx = deg_idx(i_el)

                           comm_on_path_local(idx,l,nu,ik) =  sqrt( tmp_real /n_deg(i_deg) )
                           ! comm_on_path_local(idx,l,nu,ik) =  tmp_real /n_deg(i_deg)! sqrt( tmp_real )/n_deg(i_deg)

                           ! write(stdout,'(4(i6,2x),3(es14.7,2x) )') k,nu,idx,l,eig_int(l),comm_on_path_local(idx,l,nu,ik)

                        end do

                        nstart = nstart + n_deg(i_deg)
                     end do
                  end do
               end do

               ! ! symmetrizing w.r.t. the ket (different from bra at q!=0)
               call find_array_degeneracy(eig_int,deg_idx,n_deg,thrs_deg)
               do nu=1,3
                  do l=1,num_wann
                     nstart = 1
                     do i_deg=1,size(n_deg)
                        tmp_real = cmplx_0
                        do i_el = nstart,nstart+n_deg(i_deg)-1
                           idx = deg_idx(i_el)

                           tmp_real =   tmp_real + comm_on_path_local(l,idx,nu,ik) *conjg(comm_on_path_local(l,idx,nu,ik))
                        end do

                        do i_el = nstart,nstart+n_deg(i_deg)-1
                           idx = deg_idx(i_el)
                           comm_on_path_local(l,idx,nu,ik) =  sqrt( tmp_real /n_deg(i_deg) )
                           ! comm_on_path_local(l,idx,nu,ik) =  tmp_real /n_deg(i_deg)! sqrt( tmp_real )/n_deg(i_deg)
                           ! write(stdout,'(4(i6,2x),3(es14.7,2x) )') k,nu,idx,l,eig_int(l),comm_on_path_local(idx,l,nu,ik)
                        end do

                        nstart = nstart + n_deg(i_deg)
                     end do
                  end do
               end do


            endif ! do commutator proj


         enddo !loop on k points


         call comms_gatherv(bands_local, num_wann*counts(pe_id), bands, num_wann*counts, num_wann*displs)

         deallocate(bands_local)

         call comms_gatherv(elph_on_path_local, nmodes*num_wann*num_wann*counts(pe_id), elph_on_path,&
            nmodes*num_wann*num_wann*counts, nmodes*num_wann*num_wann*displs)

         deallocate(elph_on_path_local)

         if(do_commutator) then
            call comms_gatherv(comm_on_path_local, 3*num_wann*num_wann*counts(pe_id), comm_on_path,&
               3*num_wann*num_wann*counts, 3*num_wann*num_wann*displs)
         endif ! do commutator proj

         deallocate(comm_on_path_local)

         !
         ! Write out the results
         !
         if(ionode)then

            ! DEBGUG
            ! DO ik=1,nk_int
            !    do mu=1,nmodes
            !       do m=1,num_wann
            !          do l=1,num_wann
            !             write(elph_proj_unit,'(4(i6,2x),4(es14.7,2x) )') ik,mu,l,m,bands(l,ik),w_interp(mu,iq-iqph_start_buf),elph_on_path(l,m,mu,ik)
            !          end do
            !       end do
            !    enddo
            ! enddo !loop on k points
            ! DEBGUG


            do mu=1,nmodes
               do l=1, num_wann
                  real_tmp = 0
                  ik =1
                  write(elph_proj_unit,'( 4(E16.8,1x),3(I3,1x),3(E16.8,1x) )')  real_tmp,bands(l,ik),abs( elph_on_path(l,l,mu,ik) ),w_interp(mu,iq-iqph_start_buf),l, mu, ik, xk_int_crys(:,ik)
                  !write(file_unit,'( 2(I3,1x),5(E16.8,1x) )')  l, ik, xk_int(:,ik),real_tmp,bands(l,ik)
                  do ik=2,nk_int
                     real_tmp = real_tmp +  norm2(xk_int_crys(:,ik)-xk_int_crys(:,ik-1))

                     write(elph_proj_unit,'( 4(E16.8,1x),3(I3,1x),3(E16.8,1x) )')  real_tmp,bands(l,ik),abs( elph_on_path(l,l,mu,ik) ),w_interp(mu,iq-iqph_start_buf),l, mu, ik, xk_int_crys(:,ik)
                     !write(file_unit,'( 2(I3,1x),5(E16.8,1x) )')  l, ik, xk_int(:,ik),real_tmp,bands(l,ik)
                  enddo
               enddo
            enddo




            ! DEBGUG
            ! DO ik=1,nk_int
            !    if (ik.ne.27)cycle

            !    write(comm_proj_unit,'((es14.7,2x) )') xk_int(:,ik)
            !    do mu=1,3
            !       do l=1,num_wann
            !          do m=1,num_wann
            !             if(abs( comm_on_path(l,m,mu,ik) ).gt.1d-14)then
            !                write(comm_proj_unit,'(4(i6,2x),3(es14.7,2x) )') ik,mu,l,m,comm_on_path(l,m,mu,ik), abs( comm_on_path(l,m,mu,ik) )
            !                ! write(comm_proj_unit,'(4(i6,2x),3(es14.7,2x) )') ik,mu,l,m,bands(m,ik),comm_on_path(l,m,mu,ik)
            !                ! write(comm_proj_unit,'(3(i6,2x),3(es14.7,2x) )') ik,mu,l,eig_int(l),comm_on_path_local(ik,l,l,mu)
            !             else
            !                write(comm_proj_unit,'(4(i6,2x),3(es14.7,2x) )') ik,mu,l,m, 0.,0.,0.
            !             endif
            !          end do
            !       end do
            !    enddo
            ! enddo !loop on k points
            ! DEBGUG





            ! write(comm_proj_unit,'((es14.7,2x) )') xq_s(:,ik)
            !writing data
            do mu=1,3
               do l=1, num_wann
                  real_tmp = 0
                  ik =1
                  write(comm_proj_unit,'( 3(E16.8,1x),3(I3,1x),3(E16.8,1x) )')  real_tmp,bands(l,ik),abs( comm_on_path(l,l,mu,ik) ),l, mu, ik, xk_int_crys(:,ik)
                  !write(file_unit,'( 2(I3,1x),5(E16.8,1x) )')  l, ik, xk_int(:,ik),real_tmp,bands(l,ik)
                  do ik=2,nk_int
                     real_tmp = real_tmp +  norm2(xk_int_crys(:,ik)-xk_int_crys(:,ik-1))

                     write(comm_proj_unit,'( 3(E16.8,1x),3(I3,1x),3(E16.8,1x) )')  real_tmp,bands(l,ik),abs( comm_on_path(l,l,mu,ik) ),l, mu, ik, xk_int_crys(:,ik)
                     !write(file_unit,'( 2(I3,1x),5(E16.8,1x) )')  l, ik, xk_int(:,ik),real_tmp,bands(l,ik)
                  enddo
               enddo
            enddo




            ! write(stdout,'(5x,A)') 'Writing electronic bands in file: '

            ! call open_file(file_unit,trim(adjustl(prefix))//'.EPIq-bands2.dat')

            ! write(file_unit,'(a,E16.8)') '# Fermi Energy ', efermi_calc(1)
            ! write(file_unit,'(a,I8)') '# total k points ', nk_int
            ! write(file_unit,'(a,I8)') '# num bands ', num_wann
            ! write(file_unit,'(a,I8)') '# l | ik | k-distance | bands(ik,l)'


            ! !writing data
            ! do l=1, num_wann
            !    real_tmp = 0
            !    ik =1
            !    write(file_unit,'( 2(E16.8,1x),2(I3,1x),3(E16.8,1x) )')  real_tmp,bands(l,ik),l, ik, xk_int_crys(:,ik)
            !    !write(file_unit,'( 2(I3,1x),5(E16.8,1x) )')  l, ik, xk_int(:,ik),real_tmp,bands(l,ik)
            !    do ik=2,nk_int
            !       real_tmp = real_tmp +  norm2(xk_int_crys(:,ik)-xk_int_crys(:,ik-1))
            !       write(file_unit,'( 2(E16.8,1x),2(I3,1x),3(E16.8,1x) )')  real_tmp,bands(l,ik),l, ik, xk_int_crys(:,ik)
            !       !write(file_unit,'( 2(I3,1x),5(E16.8,1x) )')  l, ik, xk_int(:,ik),real_tmp,bands(l,ik)
            !    enddo
            ! enddo

            ! close (file_unit)



            !if(out2json)then
            !call json_linewidth()
            !end if
         end if

      enddo  !end loop over nq_int

   end  subroutine project_on_path


   subroutine find_array_degeneracy(eig,deg_idx,n_deg,thrs)
      use w90_constants, only : dp
      implicit none
      ! input
      REAL(kind=dp) :: &
         eig(:),& ! array to study
         thrs     ! percentil
      ! output
      integer,allocatable,intent(out) ::  deg_idx(:),n_deg(:)
      ! computing var
      integer :: cc,l,m,d,deg_num,idx,tmp(size(eig))

      if(allocated(deg_idx)  ) deallocate(deg_idx)
      allocate( deg_idx(size(eig)) )
      deg_idx = 0

      tmp =  -1
      deg_num = 0
      idx = 0

      do l =1,size(eig)
         cc = 0
         do m =1,size(eig)
            if (.not.  ANY( deg_idx(:)==m ) ) then
               if( abs( (eig(m)-eig(l))/eig(l) ) .lt. thrs )then
                  cc = cc + 1
                  deg_idx(idx+cc) = m

               endif
            endif
         enddo

         idx = idx + cc
         if (cc .gt.0)then
            deg_num =   deg_num + 1
            tmp(deg_num) =   cc
         endif
      enddo

      if(allocated(n_deg)  ) deallocate(n_deg)
      allocate(n_deg(deg_num))
      n_deg = 0
      do d = 1,deg_num
         n_deg(d) = tmp(d)
      end do

   end  subroutine find_array_degeneracy




   subroutine get_dyn_mat_int(iq,iqph,iqph_start_buf,nq_buffer,w_interp,zz_interp)
      use w90_constants, only : pi,twopi,ryd2ev, bohr,dp
      use io_var, only : io_time,warning
      use espresso_dynamical_matrix
      use input_param, only : read_modes,real_lattice,recip_lattice, &
         Fourier_interp_dyn
      use quter_standalone, only : fftinterp_mat2
      use utility, only : utility_frac_to_cart
      use computing_var, only: iqs,dyn_interp,idynunit
      use parallel_var, only :  idx_q_pp
      use cpu_timing
      use kq_points

      implicit none
      ! input
      integer,intent(in) :: iq,iqph,nq_buffer
      ! output
      REAL(kind=dp) :: w_interp(:,:)
      COMPLEX(kind=dp) :: zz_interp(:,:,:)
      ! computing var
      integer :: iqph_start_buf,nu,iqs_idx

      time_read_dynmat(2)=io_time()

      if(mod(iq-1,nq_buffer).eq.0) then
         time_read_dynmat(1)=io_time()
         iqph_start_buf=iq-1

         !write(6,*) Fourier_interp_dyn,read_modes
         if(Fourier_interp_dyn) then
            do iqs=1,min(nq_buffer,size(idx_q_pp)+1-iq)
               iqs_idx = idx_q_pp(iq+iqs-1)
               !if (iqs_idx<=nq)then !DISCUSS W GUGLIELMO
               call utility_frac_to_cart(xq_int(:,iqs_idx),xq_s,recip_lattice)
               xq_s=xq_s*(celldm(1)*bohr)/twopi
               call fftinterp_mat2(xq_s,nat, nR, gridR, force_c, dyn_interp(1,1,iqs))
               zz_interp(:,:,iqs)=dyn_interp(:,:,iqs)
               call dyndia (xq_s,nmodes, nat, ntyp, ityp, amass, 0,&
                  zz_interp(1,1,iqs),w_interp(1,iqs))


               do nu = 1, nmodes
                  if(w_interp(nu,iqs) < 0.d0) then
                     w_interp(nu,iqs)= -sqrt(abs(w_interp(nu,iqs)))* ryd2ev
                  else
                     w_interp(nu,iqs)= sqrt(abs(w_interp(nu,iqs)))* ryd2ev
                  endif
               enddo
               !end if
            enddo


         elseif(.not.Fourier_interp_dyn.and.read_modes) then
            call read_interp_modes(iqph,nq_buffer,nq_int,nat,w_interp,&
               zz_interp,xq_int,amass,celldm,ntyp,ityp,real_lattice,idynunit)
            !write(6,'("q=",3f14.6)') (xq_int(j,iqph),j=1,3)
         elseif(.not.Fourier_interp_dyn.and..not.read_modes) then
            call read_interp_dyn(iqph,nq_buffer,nq_int,nat,dyn_interp,&
               xq_int,real_lattice,celldm,idynunit)

            do iqs=1,nq_buffer
               call utility_frac_to_cart(xq_int(:,iqph+iqs-1),xq_s,recip_lattice)
               xq_s=xq_s*(celldm(1)*bohr)/twopi
               zz_interp(:,:,iqs)=dyn_interp(:,:,iqs)
               call dyndia (xq_s,nmodes, nat, ntyp, ityp, amass, 0,&
                  zz_interp(1,1,iqs),w_interp(1,iqs))

               do nu = 1, nmodes
                  if(w_interp(nu,iqs) < 0.d0) then
                     w_interp(nu,iqs)= -sqrt(abs(w_interp(nu,iqs)))* ryd2ev
                  else
                     w_interp(nu,iqs)= sqrt(abs(w_interp(nu,iqs)))* ryd2ev
                  endif
               enddo

            enddo
         endif
         time_read_dynmat(2)=time_read_dynmat(2)+io_time()-time_read_dynmat(1)
      endif
   end  subroutine get_dyn_mat_int



end module proj_on_path
