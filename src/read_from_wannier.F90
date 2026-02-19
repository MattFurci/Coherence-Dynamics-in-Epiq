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


!===========================================================
!-------------------------------------------------
!          read U_mn(k) from wannier (1.0.2)     |
!-------------------------------------------------
subroutine read_U_from_wannier(real_lattice, recip_lattice, old_format_dat,prefix,stdout)
  use w90_constants, only : dp
  use wannier_window
  use io_var, only : io_file_unit

  use input_param, only : write_bands
  use parallel_var, only :  ionode
  implicit none
  logical                       ::  old_format_dat
  integer                       ::  stdout
  real(kind=dp)                 ::  real_lattice(3,3), recip_lattice(3,3)
  CHARACTER(len=20)             ::  prefix
  ! internal
  integer                       :: iounit
  integer                       :: i,j,k

  REAL(KIND=dp)                 :: real_tmp,xq_s(3)
  character(len=256)            :: file_name

  iounit=io_file_unit()
  open(unit=iounit,file=trim(adjustl(prefix))//'_u.dat',status='unknown',form='unformatted')
  rewind(iounit)

  read(iounit) ((real_lattice(i,j),j=1,3),i=1,3)
  read(iounit) ((recip_lattice(i,j),j=1,3),i=1,3)
  read(iounit) num_wann,num_kpts,num_bands

  write(stdout,*) 'Reading Wannier output '
  write(stdout,*) '------ real lattice vectors -------------'
  write(stdout,*) ((real_lattice(i,j),j=1,3),i=1,3)
  write(stdout,*) '------ reciprocal lattice vectors -------'
  write(stdout,*) ((recip_lattice(i,j),j=1,3),i=1,3)
  write(stdout,*) '----------------------------------------'
  write(stdout,*) '# of bands from which to disentangle = ',num_bands
  write(stdout,*) '# of wannier functions =',num_wann
  write(stdout,*) '# k-points for Wannier =',num_kpts


  ALLOCATE(kpt_all(3,num_kpts))
  ALLOCATE(u_mat(num_wann,num_wann,num_kpts))
  ALLOCATE(u_opt(num_bands,num_wann,num_kpts))
  ALLOCATE(lwindow(num_bands,num_kpts))
  ALLOCATE(ndimwin(num_kpts))
  ALLOCATE(eigval(num_bands,num_kpts))

  read(iounit) (mp_grid(i),i=1,3)
  write(stdout,*) '# mpgrid(1:3) =',(mp_grid(i),i=1,3)

  do k=1,num_kpts
    read(iounit) (kpt_all(i,k),i=1,3)
    read(iounit) ((u_mat(i,j,k),i=1,num_wann),j=1,num_wann)
    read(iounit) ((u_opt(i,j,k),i=1,num_bands),j=1,num_wann)
  enddo

  if(.not.old_format_dat) then

    read(iounit) have_disentangled

    if(have_disentangled) then
      do k=1,num_kpts
        read(iounit) (eigval(i,k),i=1,num_bands)
        read(iounit) (lwindow(i,k),i=1,num_bands)
      enddo


      read(iounit) (ndimwin(k),k=1,num_kpts)

    else

      do k=1,num_kpts
        read(iounit) (eigval(i,k),i=1,num_bands)
      enddo
      lwindow=.true.
      ndimwin=num_bands
    endif

  else

    have_disentangled=.true.
    ndimwin=num_bands
    lwindow=.true.

  endif


  close(iounit)



  if(ionode)then
    if(write_bands)then

      write(stdout,'(5x,A)') 'Writing electronic bands read in file: '

      file_name = trim(adjustl(prefix))//'.EPIq-bands_read.dat'
      write (stdout, '(8x,a)') file_name
      iounit = io_file_unit()
      open (iounit, FILE=file_name, STATUS='UNKNOWN', FORM='FORMATTED')

      !write(iounit,'(a,E16.8)') '# Fermi Energy ', efermi_calc(1)
      write(iounit,'(a,I8)') '# total k points ', num_kpts
      write(iounit,'(a,I8)') '# num bands ', num_bands
      write(iounit,'(a,I8)') '# l | ik | k-distance | bands(ik,l)'


      !xk_int=xk_int*celldm(1)*bohr
      !do k=1,nk_int
      !call utility_cart_to_frac(xk_int(:,k),xq_s(:),recip_lattice)
      !xk_int(:,k)=xq_s(:)
      !enddo


      !writing data
      do i=1, num_bands
        real_tmp = 0
        k =1
        write(iounit,'( 2(I3,1x),2(E16.8,1x) )')  i, k, real_tmp,eigval(i,k)
        do k=2,num_kpts
          real_tmp = real_tmp + sqrt( norm2(kpt_all(:,k)-kpt_all(:,k-1)) )
          write(iounit,'( 2(I3,1x),2(E16.8,1x) )')  i, k, real_tmp,eigval(i,k)
        enddo
      enddo

      !xk_int=xk_int*twopi/celldm(1)/bohr
      !do k=1,nk_int
      !call utility_cart_to_frac(xk_int(:,k),xq_s,real_lattice)
      !xk_int(:,k)=xq_s(:)
      !enddo
      close (iounit)
    endif
  endif




end subroutine read_U_from_wannier

subroutine param_read_chkpt_and_eig(real_latt, recip_latt, prefix )
  !=======================================!
  ! Read checkpoint file                  !
  !=======================================!

  use w90_constants, only :  dp
  use wannier_window
  use io_var,        only : io_error,io_file_unit
  use io_var,        only : stdout

  use input_param, only : write_bands
  use parallel_var, only :  ionode

  implicit none
  real(kind=dp) :: real_latt(3,3), recip_latt(3,3)
  character(len=20) :: prefix

  logical :: eig_found
  integer :: chk_unit,nkp,i,j,k,l,n,ierr, eig_unit
  integer :: nntot
  character(len=33) :: header
  character(len=20) :: checkpoint
  complex(kind=dp), allocatable :: m_matrix(:,:,:,:)

  integer :: iounit
  REAL(KIND=dp)                 :: real_tmp,xq_s(3)
  character(len=256)            :: file_name


  write(stdout,'(1x,3a)') 'Reading restart information from file ',trim(prefix),'.chk :'

  chk_unit=io_file_unit()
  open(unit=chk_unit,file=trim(prefix)//'.chk',status='old',form='unformatted',err=121)

  ! Read comment line
  read(chk_unit) header
  write(stdout,'(1x,a)',advance='no') trim(header)

  ! Consistency checks
  read(chk_unit) num_bands                           ! Number of bands
  read(chk_unit) num_exclude_bands                           ! Number of excluded bands

  ALLOCATE (exclude_bands(num_exclude_bands))

  read(chk_unit) (exclude_bands(i),i=1,num_exclude_bands) ! Excluded bands
  read(chk_unit) ((real_latt(i,j),i=1,3),j=1,3)  ! Real lattice
  read(chk_unit) ((recip_latt(i,j),i=1,3),j=1,3)  ! Reciprocal lattice
  read(chk_unit) num_kpts                ! K-points

  ALLOCATE(kpt_all(3,num_kpts))

  read(chk_unit) (mp_grid(i),i=1,3)         ! M-P grid
  read(chk_unit) ((kpt_all(i,nkp),i=1,3),nkp=1,num_kpts)
  read(chk_unit) nntot                ! nntot
  read(chk_unit) num_wann                ! num_wann

  ALLOCATE(u_mat(num_wann,num_wann,num_kpts))
  ALLOCATE(u_opt(num_bands,num_wann,num_kpts))
  ALLOCATE(lwindow(num_bands,num_kpts))
  ALLOCATE(ndimwin(num_kpts))
  ALLOCATE(eigval(num_bands,num_kpts))

  allocate(wannier_centres(3,num_wann))
  allocate(wannier_spreads(num_wann))

  read(chk_unit) checkpoint             ! checkpoint
  checkpoint=adjustl(trim(checkpoint))

  read(chk_unit) have_disentangled      ! whether a disentanglement has been performed

  if (have_disentangled) then

    read(chk_unit) omega_invariant     ! omega invariant

    ! lwindow
    if (.not.allocated(lwindow)) then
      allocate(lwindow(num_bands,num_kpts),stat=ierr)
      if (ierr/=0) then
        write(stdout,*) 'Error allocating lwindow in param_read_chkpt'
        stop
      endif
    endif
    read(chk_unit,err=122) ((lwindow(i,nkp),i=1,num_bands),nkp=1,num_kpts)

    ! ndimwin
    read(chk_unit,err=123) (ndimwin(nkp),nkp=1,num_kpts)

    ! U_matrix_opt
    read(chk_unit,err=124) (((u_opt(i,j,nkp),i=1,num_bands),j=1,num_wann),nkp=1,num_kpts)

  endif

  ! U_matrix
  read(chk_unit,err=125) (((u_mat(i,j,k),i=1,num_wann),j=1,num_wann),k=1,num_kpts)

  ! M_matrix
  allocate(m_matrix(num_wann,num_wann,nntot,num_kpts))
  read(chk_unit,err=126) ((((m_matrix(i,j,k,l),i=1,num_wann),j=1,num_wann),k=1,nntot),l=1,num_kpts)
  deallocate(m_matrix)

  ! wannier_centres
  read(chk_unit,err=127) ((wannier_centres(i,j),i=1,3),j=1,num_wann)

  ! wannier spreads
  read(chk_unit,err=128) (wannier_spreads(i),i=1,num_wann)

  close(chk_unit)

  inquire(file=trim(prefix)//'.eig',exist=eig_found)
  if(.not. eig_found) then
    call io_error('No '//trim(prefix)//'.eig file found. ')
  else
    eig_unit=io_file_unit()
    open(unit=eig_unit,file=trim(prefix)//'.eig',form='formatted',status='old',err=105)
    do k=1,num_kpts
      do n=1,num_bands
        read(eig_unit,*,err=106,end=106) i,j,eigval(n,k)
        if ((i.ne.n).or.(j.ne.k)) then
          write(stdout,'(a)') 'Found a mismatch in '//trim(prefix)//'.eig'
          write(stdout,'(a,i0,a,i0)') 'Wanted band  : ',n,' found band  : ',i
          write(stdout,'(a,i0,a,i0)') 'Wanted kpoint: ',k,' found kpoint: ',j
          write(stdout,'(a)') ' '
          write(stdout,'(a)') 'A common cause of this error is using the wrong'
          write(stdout,'(a)') 'number of bands. Check your input files.'
          write(stdout,'(a)') 'If your pseudopotentials have shallow core states remember'
          write(stdout,'(a)') 'to account for these electrons.'
          write(stdout,'(a)') ' '
          call io_error('param_read: mismatch in '//trim(prefix)//'.eig')
        end if
      enddo
    end do
    close(eig_unit)
  end if

  !


  write(stdout,'(a/)') ' ... done'

  if(ionode)then
    if(write_bands)then

      write(stdout,'(5x,A)') 'Writing electronic bands read in file: '

      file_name = trim(adjustl(prefix))//'.EPIq-bands_read.dat'
      write (stdout, '(8x,a)') file_name
      iounit = io_file_unit()
      open (iounit, FILE=file_name, STATUS='UNKNOWN', FORM='FORMATTED')

      !write(iounit,'(a,E16.8)') '# Fermi Energy ', efermi_calc(1)
      write(iounit,'(a,I8)') '# total k points ', num_kpts
      write(iounit,'(a,I8)') '# num bands ', num_bands
      write(iounit,'(a,I8)') '# l | ik | k-distance | bands(ik,l)'


      !xk_int=xk_int*celldm(1)*bohr
      !do k=1,nk_int
      !call utility_cart_to_frac(xk_int(:,k),xq_s(:),recip_lattice)
      !xk_int(:,k)=xq_s(:)
      !enddo


      !writing data
      do i=1, num_bands
        real_tmp = 0
        k =1
        write(iounit,'( 2(I3,1x),2(E16.8,1x) )')  i, k, real_tmp,eigval(i,k)
        do k=2,num_kpts
          real_tmp = real_tmp + sqrt( norm2(kpt_all(:,k)-kpt_all(:,k-1)) )
          write(iounit,'( 2(I3,1x),2(E16.8,1x) )')  i, k, real_tmp,eigval(i,k)
        enddo
      enddo

      !xk_int=xk_int*twopi/celldm(1)/bohr
      !do k=1,nk_int
      !call utility_cart_to_frac(xk_int(:,k),xq_s,real_lattice)
      !xk_int(:,k)=xq_s(:)
      !enddo
      close (iounit)
    endif
  endif



  return

  105 call io_error('Error: Problem opening eigenvalue file '//trim(prefix)//'.eig')
  106 call io_error('Error: Problem reading eigenvalue file '//trim(prefix)//'.eig')
  121 call io_error('Error opening '//trim(prefix)//'.chk in param_read_chkpt')
  122 call io_error('Error reading lwindow from '//trim(prefix)//'.chk in param_read_chkpt')
  123 call io_error('Error reading ndimwin from '//trim(prefix)//'.chk in param_read_chkpt')
  124 call io_error('Error reading u_matrix_opt from '//trim(prefix)//'.chk in param_read_chkpt')
  125 call io_error('Error reading u_matrix from '//trim(prefix)//'.chk in param_read_chkpt')
  126 call io_error('Error reading m_matrix from '//trim(prefix)//'.chk in param_read_chkpt')
  127 call io_error('Error reading wannier_centres from '//trim(prefix)//'.chk in param_read_chkpt')
  128 call io_error('Error reading wannier_spreads from '//trim(prefix)//'.chk in param_read_chkpt')




end subroutine param_read_chkpt_and_eig

