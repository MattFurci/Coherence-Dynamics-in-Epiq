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




subroutine efermi_info_pro(do_ph_mesh)

  use w90_constants, only :dp,bohr,twopi
  use cpu_timing, only : time_efermi
  use io_var, only : io_time, stdout,io_file_unit
  use wannier_window, only :  num_wann, ham_r
  use kq_points,only :nk_int,xk_int,nk_int_ph,xk_int_ph,wk_ph,wk
  use computing_var, only : bands, efermi_calc, ndegen, &
    nel,k, nrpts,isigma,  irvec,efermi_ph
  use input_param, only : dsigma,degauss, ngauss,sigma_min,thr_compute_k, &
    nsigma, efermi,ef_from_input,sigma_ph,ngauss_ph,nel_r,write_bands,prefix,&
    recip_lattice
  use espresso_dynamical_matrix, only :  noncolin,celldm
  use parallel_var, only :  idx_k_pp,pe_id,parallelize_index_array, nproc, ionode
  use w90_comms, only: comms_barrier,comms_array_split,comms_bcast,&
    comms_gatherv
  use utility, only: utility_cart_to_frac,utility_frac_to_cart
  implicit none
  logical, optional:: do_ph_mesh
  logical          :: do_ph_mesh_read



  integer  :: ik
  integer  :: file_unit,l
  integer, dimension(nproc) :: counts,displs
  !external functions
  REAL(KIND=DP)                 :: real_tmp,xq_s(3)
  REAL(KIND=DP)                 :: efermig_monospin
  REAL(KIND=DP), allocatable   :: bands_local(:,:)
  character(len=256)            :: file_name
  real(kind=dp) :: xk_int_crys(3,nk_int)

  time_efermi(1)=io_time()

  do_ph_mesh_read = .true.
  if(present(do_ph_mesh))&
    do_ph_mesh_read = do_ph_mesh

  call comms_array_split(nk_int, counts, displs)
  call parallelize_index_array(nk_int,idx_k_pp)

  allocate(bands_local(num_wann,size(idx_k_pp)))
  allocate(efermi_calc(nsigma))

  if(ionode) then
    allocate(bands(num_wann,nk_int))
  else
    allocate(bands(0,0))
  end if


  do ik=1,size(idx_k_pp)
    k=idx_k_pp(ik)
    call interpolate_bands(nrpts,ndegen,num_wann,xk_int(1,k),irvec,bands_local(1,ik),ham_r)
  enddo

  call comms_gatherv(bands_local, num_wann*counts(pe_id), bands, num_wann*counts, num_wann*displs)

  deallocate(bands_local)

  if(ionode)then
    if(write_bands)then

      write(stdout,'(5x,A)') 'Writing electronic bands in file: '

      file_name = trim(adjustl(prefix))//'.EPIq-bands.dat'
      write (stdout, '(8x,a)') trim(adjustl(file_name))
      file_unit = io_file_unit()
      open (file_unit, FILE=file_name, STATUS='UNKNOWN', FORM='FORMATTED')

      write(file_unit,'(a,E16.8)') '# Fermi Energy ', efermi_calc(1)
      write(file_unit,'(a,I8)') '# total k points ', nk_int
      write(file_unit,'(a,I8)') '# num bands ', num_wann
      write(file_unit,'(a,I8)') '# l | ik | k-distance | bands(ik,l)'

      do ik=1,nk_int
        call utility_frac_to_cart(xk_int(:,ik),xq_s(:),recip_lattice*celldm(1)*bohr/twopi)
        xk_int_crys(:,ik)=xq_s(:)
      enddo

      !writing data
      do l=1, num_wann
        real_tmp = 0
        ik =1
        write(file_unit,'( 2(E16.8,1x),2(I3,1x),3(E16.8,1x) )')  real_tmp,bands(l,ik),l, ik, xk_int_crys(:,ik)
        !write(file_unit,'( 2(I3,1x),5(E16.8,1x) )')  l, ik, xk_int(:,ik),real_tmp,bands(l,ik)
        do ik=2,nk_int
          real_tmp = real_tmp +  norm2(xk_int_crys(:,ik)-xk_int_crys(:,ik-1))
          write(file_unit,'( 2(E16.8,1x),2(I3,1x),3(E16.8,1x) )')  real_tmp,bands(l,ik),l, ik, xk_int_crys(:,ik)
          !write(file_unit,'( 2(I3,1x),5(E16.8,1x) )')  l, ik, xk_int(:,ik),real_tmp,bands(l,ik)
        enddo
      enddo
      close (file_unit)
    endif
  endif


  if(ionode)then
    if((.not.do_ph_mesh_read).and.ef_from_input)then
      efermi_calc(1) = efermi
      write(stdout,'(5x,A,f13.6,A)') 'Fermi level dense mesh read from input is =',efermi_calc(1),' (eV)'
    else
      do isigma=1,nsigma
        degauss=sigma_min+dsigma*(isigma-1)
        call look_for_Fermi_level_nc(nel,nel_r,num_wann,nk_int,wk,bands,efermi,efermi_calc(isigma),degauss,ngauss,noncolin)
        if(isigma.eq.1)    write(stdout,'(5x,A,f13.6)')  'The number of electrons should be ',nel

        write(stdout,'(5x,A,i6,a,f13.6,a,f13.6)') 'The Fermi level on the dense grid for sigma(',isigma,')=',degauss,' is ',efermi_calc(isigma)
      enddo
    end if



  end if
  deallocate(bands)

  call comms_bcast(nel, 1)
  call comms_bcast(efermi_calc(1), nsigma)
  !
  ! I calculate the number of electrons and the Fermi level on the ph mesh
  !
  if(do_ph_mesh_read)then
    if(ef_from_input) then

      efermi_ph=efermi
      write(stdout,'(5x,A,f13.6,A)') 'Fermi level phonon grid read from input is =',efermi_ph,' (eV)'
    else
      allocate(bands(num_wann,nk_int_ph))
      do k=1,nk_int_ph
        call interpolate_bands(nrpts,ndegen,num_wann,xk_int_ph(1,k),irvec,bands(1,k),ham_r)
      enddo
      efermi_ph=efermig_monospin(bands,num_wann,nk_int_ph,wk_ph,nel,sigma_ph,ngauss_ph,noncolin)
      write(stdout,'(5x,A,f13.6,a,f13.6)') 'Fermi level phonon grid (calculated) is =',efermi_ph,' (eV) for sigma=',sigma_ph
    endif

    deallocate(bands)

  end if

  time_efermi(2)=io_time()

  write(stdout,'(5x,A,f13.6,a)') 'Elapsed time in calculating Fermi Energy ', &
    time_efermi(2)-time_efermi(1),' seconds'

end subroutine efermi_info_pro


subroutine efermi_info()

  use cpu_timing, only : time_efermi
  use io_var, only : io_time
  use io_var, only :  stdout
  use wannier_window, only :  num_wann, ham_r
  use kq_points,only :nk_int,xk_int,nk_int_ph,xk_int_ph,wk,wk_ph
  use computing_var, only : bands, efermi_calc, ndegen, &
    nel,k, nrpts,isigma,  irvec,efermi_ph
  use input_param, only : dsigma,degauss, ngauss,sigma_min,thr_compute_k, &
    nsigma, efermi,ef_from_input,sigma_ph,nel_r,ngauss_ph
  use espresso_dynamical_matrix, only :  noncolin
  use w90_constants, only :dp
  implicit none

  !external functions
  REAL(KIND=DP)                 :: efermig_monospin

  time_efermi(1)=io_time()
  allocate(bands(num_wann,nk_int))
  allocate(efermi_calc(nsigma))

  do k=1,nk_int
    call interpolate_bands(nrpts,ndegen,num_wann,xk_int(1,k),irvec,bands(1,k),ham_r)
  enddo


  do isigma=1,nsigma
    degauss=sigma_min+dsigma*(isigma-1)
    call look_for_Fermi_level_nc(nel,nel_r,num_wann,nk_int,wk,bands,efermi,efermi_calc(isigma),degauss,ngauss,noncolin)
    if(isigma.eq.1) write(stdout,*) 'The number of electrons should be ',nel
    write(stdout,*) 'The Fermi level on the dense grid for sigma=',degauss,' is ',efermi_calc(isigma),degauss
  enddo

  deallocate(bands)

  !
  ! I calculate the number of electrons and the Fermi level on the ph mesh
  !

  if(ef_from_input) then
    write(stdout,*) 'Fermi level phonon grid read from input is =',efermi_ph,' (eV)'
    efermi_ph=efermi
  else
    allocate(bands(num_wann,nk_int_ph))
    do k=1,nk_int_ph
      call interpolate_bands(nrpts,ndegen,num_wann,xk_int_ph(1,k),irvec,bands(1,k),ham_r)
    enddo
    efermi_ph=efermig_monospin(bands,num_wann,nk_int_ph,wk_ph,nel,sigma_ph,ngauss_ph,noncolin)
    write(stdout,*) 'Fermi level phonon grid (calculated) is =',efermi_ph,' (eV)','for sigma=',sigma_ph
    deallocate(bands)
  endif


  time_efermi(2)=io_time()

  write(stdout,*) 'Elapsed time in calculating Fermi Energy ', &
    time_efermi(2)-time_efermi(1),' seconds'


end subroutine efermi_info


subroutine efermi_info_freqgrid()

  use cpu_timing, only : time_efermi
  use io_var, only : io_time
  use io_var, only :  stdout
  use wannier_window, only :  num_wann, ham_r
  use kq_points,only :nk_int_ph,xk_int_ph,wk_ph
  use computing_var, only : bands, efermi_calc, ndegen, &
    nel,k, nrpts,isigma,  irvec,efermi_ph
  use input_param, only : dsigma,degauss, ngauss,sigma_min,thr_compute_k, &
    nsigma, efermi,ef_from_input,sigma_ph,ngauss_ph,nel_r
  use espresso_dynamical_matrix, only :  noncolin
  use w90_constants, only :dp
  implicit none

  !external functions
  REAL(KIND=DP)                 :: efermig_monospin


  time_efermi(1)=io_time()
  allocate(bands(num_wann,nk_int_ph))
  allocate(efermi_calc(nsigma))
  do k=1,nk_int_ph
    call interpolate_bands(nrpts,ndegen,num_wann,xk_int_ph(:,k),irvec,bands(:,k),ham_r)
  enddo

  do isigma=1,nsigma
    degauss=sigma_min+dsigma*(isigma-1)
    !   write(stdout,*)&
    !nel,nel_r,num_wann,nk_int_ph,bands,efermi,efermi_calc(isigma),degauss,ngauss,noncolin
    call look_for_Fermi_level_nc(nel,nel_r,num_wann,nk_int_ph,wk_ph,bands,efermi,&
      efermi_calc(isigma),degauss,ngauss,noncolin)
    if(isigma.eq.1) write(stdout,*) 'The number of electrons should be ',nel
  enddo

  write(stdout,*) 'The Fermi level on the dense grid for min. sigma=',&
    sigma_min,' (eV) is ',efermi_calc(1),' (eV)'
  if(nsigma.gt.1) then
    write(stdout,*) 'The Fermi level on the dense grid for max. sigma=',&
      sigma_min+dsigma*(nsigma-1),' is ',efermi_calc(nsigma)
  endif

  !
  !  Then I determine Fermi level on the phonon grid
  !

  if(ef_from_input) then
    efermi_ph=efermi
    write(stdout,*) 'Fermi level phonon grid read from input is =',efermi_ph,' (eV)'
  else
    efermi_ph=efermig_monospin(bands,num_wann,nk_int_ph,wk_ph,nel,sigma_ph,ngauss_ph,noncolin)
    write(stdout,*) 'Fermi level phonon grid (calculated) for sigma=',sigma_ph,&
      ' (eV) is =',efermi_ph,' (eV)'
  endif

  deallocate(bands)
  time_efermi(2)=io_time()

  write(stdout,*) 'Elapsed time in calculating Fermi Energy ', &
    time_efermi(2)-time_efermi(1),' seconds'

end subroutine efermi_info_freqgrid

subroutine efermi_dos_info()
  !
  !  First I need to calculate the Fermi level on the interpolated mesh
  !        (interpolate_bands is identical to get_U_int except that it
  !           does not calculate eigenvectors)
  !


  use cpu_timing, only : time_efermi
  use w90_constants, only :dp

  use computing_var, only : dosef,bands, efermi_calc,num_accept_k, ndegen, &
    nel,k, nrpts,isigma,  irvec
  use input_param, only : dsigma,degauss, ngauss,sigma_min,thr_compute_k, &
    nsigma, efermi,nel_r,ef_from_input
  use kq_points,only :nk_int,xk_int,wk
  use io_var, only : io_time
  use io_var, only :  stdout
  use control_flags, only :  compute_k
  use wannier_window, only :  num_wann, ham_r
  use espresso_dynamical_matrix, only :  noncolin
  implicit none

  !external functions
  REAL(kind=dp)                 :: dos_ef  !functions for smearing from PWSCF
  REAL(KIND=DP)                 :: efermig_monospin

  time_efermi(1)=io_time()
  allocate(dosef(nsigma))
  allocate(bands(num_wann,nk_int))
  allocate(compute_k(nk_int))
  allocate(efermi_calc(nsigma))



  do k=1,nk_int
    call interpolate_bands(nrpts,ndegen,num_wann,xk_int(1,k),irvec,bands(1,k),ham_r)
  enddo
  if(ef_from_input) then
    efermi_calc=efermi
    write(stdout,*) '   The Fermi level (eV) is set from input to ',efermi_calc(1)
    if(noncolin) then
      dosef(1)=dos_ef(ngauss, degauss, efermi_calc(1), bands, nk_int, num_wann,noncolin)/2.d0
      do isigma=1,nsigma
        degauss=sigma_min+(isigma-1)*dsigma
        dosef(isigma)=dos_ef(ngauss, degauss, efermi_calc(1), bands, nk_int, num_wann,noncolin)/2.d0
      enddo
    else
      dosef(1)=dos_ef(ngauss, degauss, efermi_calc(1), bands, nk_int, num_wann,noncolin)/2.0 !per spin
      do isigma=1,nsigma
        degauss=sigma_min+(isigma-1)*dsigma
        dosef(isigma)=dos_ef(ngauss, degauss, efermi_calc(1), bands, nk_int, num_wann,noncolin)/2.0 !per spin
      enddo
    endif
  else
    degauss=sigma_min
    call look_for_Fermi_level_nc(nel,nel_r,num_wann,nk_int,wk,bands,efermi,efermi_calc(1),degauss,ngauss,noncolin)
    write(stdout,*) '  Number of electrons should be ',nel, '( Always check ! ) '
    write(stdout,'( "   Fermi level for minimal smearing    =",1f16.8," (eV)")') efermi_calc(1)
    if(noncolin) then
      dosef(1)=dos_ef(ngauss, degauss, efermi_calc(1), bands, nk_int, num_wann,noncolin)/2.d0
      do isigma=2,nsigma
        degauss=sigma_min+(isigma-1)*dsigma
        efermi_calc(isigma)=efermig_monospin(bands,num_wann,nk_int,wk,nel,degauss,ngauss,noncolin)
        dosef(isigma)=dos_ef(ngauss, degauss, efermi_calc(isigma), bands, nk_int, num_wann,noncolin)/2.d0
      enddo
    else
      dosef(1)=dos_ef(ngauss, degauss, efermi_calc(1), bands, nk_int, num_wann,noncolin)/2.0 !per spin
      do isigma=2,nsigma
        degauss=sigma_min+(isigma-1)*dsigma
        efermi_calc(isigma)=efermig_monospin(bands,num_wann,nk_int,wk,nel,degauss,ngauss,noncolin)
        dosef(isigma)=dos_ef(ngauss, degauss, efermi_calc(isigma), bands, nk_int, num_wann,noncolin)/2.0 !per spin
      enddo
    endif
    write(stdout,'( "   Fermi level for maximal smearing    =",1f16.8," (eV)")') efermi_calc(nsigma)
  endif

  if (thr_compute_k .gt. 1.E-10)then
    compute_k=.false.
    num_accept_k=0

    do k=1,nk_int
      if(minval(dabs(bands(:,k)-efermi_calc(nsigma))).lt.thr_compute_k) then
        compute_k(k)=.true.
        num_accept_k=num_accept_k+1
      endif
    enddo

    write(stdout,'( "   Threashold for double delta condition   =",1f16.8," (eV)")') thr_compute_k
    write(stdout, &
      '( "   Percentage of k-points compatible with delta(e_kn) condition = ",1f16.8," %")')&
      real(num_accept_k,dp)/real(nk_int,dp)*100.0
  else

    num_accept_k = nk_int
    compute_k = .true.
    write(stdout,'( "   Ignored threshold for double delta condition since ",1f16.8," (eV) is less than 1e-10")') thr_compute_k

  endif

  deallocate(bands)
  time_efermi(2)=io_time()

  write(stdout,*) '  Elapsed time in calculating Fermi Energy ', &
    time_efermi(2)-time_efermi(1),' seconds'

end subroutine efermi_dos_info

