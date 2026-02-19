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
!  read k and q-points for interpolation
!
!  q-points are read if iqread=.true.
!  k-points are read if ikread=.true.
!
subroutine read_k_and_q_points_to_interp(celldm, &
&                                        real_lattice,nproc,pe_id,ikread,iqread)
  use w90_constants, only : dp, twopi,bohr
  use utility,   only : utility_cart_to_frac
  use kq_points,     only : xk_int,xq_int,nk_int,nq_int,wq_int, lnkfs, &
    nk1ef, nk2ef, nk3ef, kdim1, kdim2, kdim3
  use input_param,   only : iseed, calculation
  use cpu_timing, only : time_identify_kpq
  use parallel_var, only : ionode
  use io_var, only : input_p_unit, stdout,io_time
  implicit none
  include 'mpif.h'
  logical                :: iqread, ikread
  integer                ::nproc,pe_id
  integer*4              :: now(3)
  real(kind=dp)          :: celldm,real_lattice(3,3)
  ! internal
  integer                :: nk1,nk2,nk3,nq1_int,nq2_int,nq3_int,i,j,k,n,info,nq_int_r,iqph
  integer                :: nk_int_
  real(kind=dp)          :: xq_s(3),dummy,sh(3), sh_ph(3)
  real(kind=dp)          :: drand1
  real(kind=dp), allocatable :: xq_int_(:,:)
  CHARACTER(len=20)                  ::k_string

  sh=0.d0
  lnkfs=.false.

  if(iseed.eq.0) then
    !             write(stdout,*) 'Time inizialization of random number generator'
    !              call itime(now)     ! now(1)=hour, (2)=minute, (3)=second
    !              iseed=now(1)*now(2)*now(3)
    iseed=473989
    call rand_init(iseed)

    write(stdout,*) 'using iseed=',iseed
  else
    write(stdout,*) 'using iseed=',iseed
  endif

  if(ikread) then

    !
    !First I read k-points
    !
    read(input_p_unit,*) k_string
    !REMEMBER k-points in reduced coordinates.
    if(trim(adjustl(k_string)).eq.'automatic'.or.trim(adjustl(k_string)).eq.'AUTOMATIC') then
      write(stdout,*) 'automatic generation k-points'
      read(input_p_unit,*) nk1,nk2,nk3,sh(1),sh(2),sh(3)
      if((sh(1).lt.0.d0.or.sh(2).lt.0.d0.or.sh(3).lt.0.d0)) then
        write(stdout,*) 'Adding a random shift to the k-points'

        if(sh(1).lt.0.d0) sh(1)=drand1()
        if(sh(2).lt.0.d0) sh(2)=drand1()
        if(sh(3).lt.0.d0) sh(3)=drand1()
      endif
      nk_int=nk1*nk2*nk3
      allocate(xk_int(3,nk_int))
      do i=0,nk1-1
        do j=0,nk2-1
          do k=0,nk3-1
            !  this is nothing but consecutive ordering
            n = k + j*nk3 + i*nk2*nk3 + 1
            xk_int(1,n) = DBLE(i)/nk1 + sh(1)/2.0/nk1
            xk_int(2,n) = DBLE(j)/nk2 + sh(2)/2.0/nk2
            xk_int(3,n) = DBLE(k)/nk3 + sh(3)/2.0/nk3
          end do
        end do
      end do
    elseif(trim(adjustl(k_string)).eq.'crystal'.or.trim(adjustl(k_string)).eq.'CRYSTAL') then
      if(calculation.eq.'migdal_eliashberg') then
        write(stdout,*) 'In Migdal Eliashberg, only automatic grids are allowed'
        stop
      endif
      write(stdout,*) 'reading k-points in reduced coordinates from input'
      read(input_p_unit,*) nk_int
      allocate(xk_int(3,nk_int))
      do k=1,nk_int
        read(input_p_unit,*) (xk_int(i,k),i=1,3)
      enddo
    elseif((trim(adjustl(k_string)).eq.'tpiba').or. (trim(adjustl(k_string)).eq.'TPIBA')) then
      if(calculation.eq.'migdal_eliashberg') then
        write(stdout,*) 'In Migdal Eliashberg, only automatic grids are allowed'
        stop
      endif
      write(stdout,*) 'reading k-points in cartesian coordinates from input'
      read(input_p_unit,*) nk_int

      allocate(xk_int(3,nk_int))
      do k=1,nk_int
        read(input_p_unit,*) (xk_int(i,k),i=1,3)
      enddo

      xk_int=xk_int*twopi/celldm/bohr
      do n=1,nk_int
        call utility_cart_to_frac(xk_int(:,n),xq_s,real_lattice)
        xk_int(:,n)=xq_s(:)
      enddo
    elseif(trim(adjustl(k_string)).eq.'nkfs'.or.trim(adjustl(k_string)).eq.'NKFS') then
      write(stdout,*) 'Extracting random k-points on FS'
      read(input_p_unit,*) nk1ef, nk2ef, nk3ef
      read(input_p_unit,*) nk_int
      lnkfs=.true.
      nk_int_=nk_int/nproc
      write(stdout,*) 'number of q-points/proc = ', real(nk_int/nproc,dp)
      if(nproc*nk_int_.ne.nk_int) then
        write(stdout,*) 'Error, in ME, the number of k/q-point must be a multiple of #processors'
        call mpi_finalize(info)
        stop
      endif
      allocate(xk_int(3,nk_int))
    endif

  endif


  if(iqread) then

    !-----------------------------------------
    !   reading q=points for interpolation
    !-----------------------------------------

    k_string=' '
    read(input_p_unit,*) k_string
    if(trim(adjustl(k_string)).eq.'automatic'.or.trim(adjustl(k_string)).eq.'AUTOMATIC') then
      !        if(nproc.gt.1) then
      !           write(stdout,*) 'not implemented in parallel case !'
      !           call mpi_finalize(info)
      !        endif
      write(stdout,*) 'automatic generation q-points'
      read(input_p_unit,*) nq1_int,nq2_int,nq3_int, sh_ph(1),sh_ph(2),sh_ph(3)
      nq_int=nq1_int*nq2_int*nq3_int
      if((sh_ph(1).lt.0.d0.or.sh_ph(2).lt.0.d0.or.sh_ph(3).lt.0.d0)) then
        write(stdout,*) 'Adding a random shift to the k-points'
        if(sh_ph(1).lt.0.d0) sh_ph(1)=drand1()
        if(sh_ph(2).lt.0.d0) sh_ph(2)=drand1()
        if(sh_ph(3).lt.0.d0) sh_ph(3)=drand1()
      else
        sh_ph=0.d0
      endif
      allocate(xq_int(3,nq_int))
      allocate(wq_int(nq_int))
      allocate(xq_int_(3,nq1_int*nq2_int*nq3_int))

      do i=0,nq1_int-1
        do j=0,nq2_int-1
          do k=0,nq3_int-1
            !  this is nothing but consecutive ordering
            n = k + j*nq3_int + i*nq2_int*nq3_int + 1
            !  xkg are the components of the complete grid in crystal axis
            xq_int_(1,n) = DBLE(i)/nq1_int  + sh_ph(1)/2.0/nq1_int 
            xq_int_(2,n) = DBLE(j)/nq2_int  + sh_ph(2)/2.0/nq2_int 
            xq_int_(3,n) = DBLE(k)/nq3_int  + sh_ph(3)/2.0/nq3_int 
          end do
        end do
      end do
      wq_int=1.0/DBLE(nq1_int*nq2_int*nq3_int)
      xq_int=xq_int_
      deallocate(xq_int_)
    elseif(trim(adjustl(k_string)).eq.'crystal'.or.trim(adjustl(k_string)).eq.'CRYSTAL') then
      read(input_p_unit,*) nq_int
      allocate(xq_int(3,nq_int))
      allocate(wq_int(nq_int))
      do k=1,nq_int
        read(input_p_unit,*) (xq_int(i,k),i=1,3)
      enddo
    elseif(trim(adjustl(k_string)).eq.'tpiba'.or. &
        trim(adjustl(k_string)).eq.'TPIBA') then
        read(input_p_unit,*) nq_int
        allocate(xq_int(3,nq_int))
        allocate(wq_int(nq_int))
        do k=1,nq_int
          read(input_p_unit,*) (xq_int(i,k),i=1,3)
        enddo

        xq_int=xq_int*twopi/celldm/bohr
        do n=1,nq_int
          call utility_cart_to_frac(xq_int(:,n),xq_s,real_lattice)
          xq_int(:,n)=xq_s(:)
        enddo

      endif


    endif


    !close(input_p_unit)



  end subroutine read_k_and_q_points_to_interp

subroutine read_weighted_k_and_q_points_to_interp(celldm, &
    real_lattice,nproc,pe_id,ikread,iqread)
  use w90_constants, only : dp, twopi,bohr
  use utility,   only : utility_cart_to_frac
  use kq_points,     only : xk_int,wk,xq_int,nk_int,nq_int,wq_int, lnkfs, &
    nk1ef, nk2ef, nk3ef, kdim1, kdim2, kdim3
  use input_param,   only : iseed, calculation,verbosity,forceq_dot5
  use cpu_timing, only : time_identify_kpq
  use io_var, only : io_time,io_file_unit, input_p_unit, stdout,str_to_lower,&
    warning,error,err_str
  use parallel_var, only : ionode
  use computing_var, only : automatic_kmesh
  implicit none
  include 'mpif.h'
  logical                :: iqread, ikread
  integer                :: nproc,pe_id,ios,iounit
  integer*4              :: now(3)
  real(kind=dp)          :: celldm,real_lattice(3,3)
  ! internal
  integer                :: nk1,nk2,nk3,nq1_int,nq2_int,nq3_int,i,j,k,n,info,nq_int_r,iqph
  integer                :: nk_int_
  real(kind=dp)          :: xq_s(3),dummy,sh(3), sh_ph(3)
  real(kind=dp)          :: drand1,wktot
  real(kind=dp), allocatable :: xq_int_(:,:)
  CHARACTER(len=20)                  ::k_string
  CHARACTER(len=256)                  ::filename

  sh=0.d0
  lnkfs=.false.

  if(iseed.eq.0) then
    !             write(stdout,*) 'Time inizialization of random number generator'
    !              call itime(now)     ! now(1)=hour, (2)=minute, (3)=second
    !              iseed=now(1)*now(2)*now(3)
    iseed=473989
    call rand_init(iseed)

    write(stdout,*) 'using iseed=',iseed
  else
    write(stdout,*) 'using iseed=',iseed
  endif

  automatic_kmesh=.false.
  if(ikread) then

    !
    !First I read k-points
    !
    k_string=' '
    read(input_p_unit,*) k_string
    k_string = str_to_lower(trim(adjustl(k_string)))
    if(trim(adjustl(k_string)).ne.'k-points') then
      call error('read_k_and_q_points','Not found k-points declaration in input. I got: '//k_string,2)
    endif
    k_string=' '
    read(input_p_unit,*) k_string
    k_string = str_to_lower(trim(adjustl(k_string)))

    !write(stdout,*) 'k_string ', trim(adjustl(k_string))
    !REMEMBER k-points in reduced coordinates.
    if(trim(adjustl(k_string)).eq.'automatic') then
      automatic_kmesh=.true.
      write(stdout,*) 'automatic generation k-points'
      read(input_p_unit,*) nk1,nk2,nk3,sh(1),sh(2),sh(3)
      kdim1 = nk1
      kdim2 = nk2
      kdim3 = nk3
      if((sh(1).lt.0.d0.or.sh(2).lt.0.d0.or.sh(3).lt.0.d0)) then
        write(stdout,*) 'Adding a random shift to the k-points'

        if(sh(1).lt.0.d0) sh(1)=drand1()
        if(sh(2).lt.0.d0) sh(2)=drand1()
        if(sh(3).lt.0.d0) sh(3)=drand1()
      endif
      nk_int=nk1*nk2*nk3
      allocate(xk_int(3,nk_int))
      allocate(wk(nk_int))
      wk=1_dp/real(nk_int,dp)
      do i=0,nk1-1
        do j=0,nk2-1
          do k=0,nk3-1
            !  this is nothing but consecutive ordering
            n = k + j*nk3 + i*nk2*nk3 + 1
            xk_int(1,n) = DBLE(i)/nk1 + sh(1)/2.0/nk1
            xk_int(2,n) = DBLE(j)/nk2 + sh(2)/2.0/nk2
            xk_int(3,n) = DBLE(k)/nk3 + sh(3)/2.0/nk3
          end do
        end do
      end do
    elseif(trim(adjustl(k_string)).eq.'crystal') then
      if(calculation.eq.'migdal_eliashberg') then
        write(stdout,*) 'In Migdal Eliashberg, only automatic grids are allowed'
        stop
      endif
      write(stdout,*) 'reading k-points in reduced coordinates from input'
      read(input_p_unit,*) nk_int
      allocate(xk_int(3,nk_int))
      allocate(wk(nk_int))
      wk=1_dp/real(nk_int,dp)
      do k=1,nk_int
        read(input_p_unit,*) (xk_int(i,k),i=1,3)
      enddo
    elseif(trim(adjustl(k_string)).eq.'tpiba') then
      if(calculation.eq.'migdal_eliashberg') then
        write(stdout,*) 'In Migdal Eliashberg, only automatic grids are allowed'
        stop
      endif
      write(stdout,*) 'reading k-points in cartesian coordinates from input'
      read(input_p_unit,*) nk_int

      allocate(xk_int(3,nk_int))
      allocate(wk(nk_int))
      do k=1,nk_int
        read(input_p_unit,*) (xk_int(i,k),i=1,3), wk(k)
      enddo

      xk_int=xk_int*twopi/celldm/bohr
      do n=1,nk_int
        call utility_cart_to_frac(xk_int(:,n),xq_s,real_lattice)
        xk_int(:,n)=xq_s(:)
      enddo
    elseif(trim(adjustl(k_string)).eq.'nkfs') then
      write(stdout,*) 'Extracting random k-points on FS'
      read(input_p_unit,*) nk1ef, nk2ef, nk3ef
      read(input_p_unit,*) nk_int
      lnkfs=.true.
      nk_int_=nk_int/nproc
      write(stdout,*) 'number of q-points/proc = ', real(nk_int/nproc,dp)
      if(nproc*nk_int_.ne.nk_int) then
        write(stdout,*) 'Error, in ME, the number of k/q-point must be a multiple of #processors'
        call mpi_finalize(info)
        stop
      endif
      allocate(xk_int(3,nk_int))

    else if(trim(adjustl(k_string)).eq.'file-crystal') then
      read(input_p_unit,'(a)') filename
      filename = trim(adjustl(filename))
      write(stdout,*) 'Reading k-grid  in crystal coor. from file: '
      write(stdout,*) filename

      iounit=io_file_unit()
      open(unit=iounit,file=filename,status='unknown',form='formatted',IOSTAT=ios)
      if(ios.ne.0) then
        write(6,*) 'ERROR reading ',filename
      end if 

      read(iounit,*) nk_int

      allocate(xk_int(3,nk_int))
      allocate(wk(nk_int))

      do k=1,nk_int
        read(iounit,*) (xk_int(i,k),i=1,3),wk(k)
      enddo

    else if(trim(adjustl(k_string)).eq.'file-tpiba') then
      read(input_p_unit,'(a)') filename
      filename = trim(adjustl(filename))
      write(stdout,*) 'Reading k-grid in tpiba coor. from file: '
      write(stdout,*) filename

      iounit=io_file_unit()
      open(unit=iounit,file=filename,status='unknown',form='formatted',IOSTAT=ios)
      if(ios.ne.0) then
        write(6,*) 'ERROR reading ',filename
      end if 

      read(iounit,*) nk_int

      allocate(xk_int(3,nk_int))
      allocate(wk(nk_int))
      do k=1,nk_int
        read(iounit,*) (xk_int(i,k),i=1,3),wk(k)
      enddo

      xk_int=xk_int*twopi/celldm/bohr
      do n=1,nk_int
        call utility_cart_to_frac(xk_int(:,n),xq_s,real_lattice)
        xk_int(:,n)=xq_s(:)
      enddo

    else   
      call error('read_weighted_k_and_q','Wrong weighted Kpoint type: '//trim(adjustl(k_string)),1)
    endif

    wktot=0.d0
    do k=1,nk_int
      wktot=wktot+wk(k)
    end do
    if (wktot .ne. 1) then
      write(err_str,*) 'k point weight to be renormalized: sum = ',wktot
      call warning ('read_k_and_q_points', TRIM(err_str), 0 ) 
      do k=1,nk_int
        wk(k)=wk(k)/wktot
      end do
    end if

    if(verbosity.eq.'high')then
      if(ionode)then
        write(stdout,*) 'Writing k mesh file ', 'kmesh.dat'
        open (777, FILE='kmesh.dat', form='formatted',   IOSTAT=ios)
        if(ios.ne.0)  write(stdout,*) 'problem opening file ', 'kmesh.dat'
        do k=1,nk_int
          write(777,*) (xk_int(i,k),i=1,3),wk(k)
        enddo
        close(777)
      end if
    end if


  endif



  if(iqread) then

    !-----------------------------------------
    !   reading q=points for interpolation
    !-----------------------------------------

    k_string=' '
    read(input_p_unit,*) k_string
    k_string = str_to_lower(trim(adjustl(k_string)))
    if(trim(adjustl(k_string)).ne.'q-points') then
      call error('read_k_and_q_points','Not found q-points declaration in input. I got: '//k_string,2)
    endif
    k_string=' '
    read(input_p_unit,*) k_string
    k_string = str_to_lower(trim(adjustl(k_string)))
    if(trim(adjustl(k_string)).eq.'automatic') then
      !        if(nproc.gt.1) then
      !           write(stdout,*) 'not implemented in parallel case !'
      !           call mpi_finalize(info)
      !        endif
      write(stdout,*) 'automatic generation q-points'
      read(input_p_unit,*) nq1_int,nq2_int,nq3_int, sh_ph(1),sh_ph(2),sh_ph(3)

      nq_int=nq1_int*nq2_int*nq3_int
      if((sh_ph(1).lt.0.d0.or.sh_ph(2).lt.0.d0.or.sh_ph(3).lt.0.d0)) then
        write(stdout,*) 'Adding a random shift to the k-points'
        if(sh_ph(1).lt.0.d0) sh_ph(1)=drand1()
        if(sh_ph(2).lt.0.d0) sh_ph(2)=drand1()
        if(sh_ph(3).lt.0.d0) sh_ph(3)=drand1()
      else
        sh_ph=0.d0
      endif
      allocate(xq_int(3,nq_int))
      allocate(wq_int(nq_int))
      allocate(xq_int_(3,nq1_int*nq2_int*nq3_int))

      do i=0,nq1_int-1
        do j=0,nq2_int-1
          do k=0,nq3_int-1
            !  this is nothing but consecutive ordering
            n = k + j*nq3_int + i*nq2_int*nq3_int + 1
            !  xkg are the components of the complete grid in crystal axis
            xq_int_(1,n) = DBLE(i)/nq1_int  + sh_ph(1)/2.0/nq1_int 
            xq_int_(2,n) = DBLE(j)/nq2_int  + sh_ph(2)/2.0/nq2_int 
            xq_int_(3,n) = DBLE(k)/nq3_int  + sh_ph(3)/2.0/nq3_int 
          end do
        end do
      end do
      wq_int=1.0/DBLE(nq1_int*nq2_int*nq3_int)
      xq_int=xq_int_
      deallocate(xq_int_)
    elseif(trim(adjustl(k_string)).eq.'crystal') then
      read(input_p_unit,*) nq_int
      allocate(xq_int(3,nq_int))
      allocate(wq_int(nq_int))
      do k=1,nq_int
        read(input_p_unit,*) (xq_int(i,k),i=1,3),wq_int(k)
      enddo
    elseif(trim(adjustl(k_string)).eq.'tpiba') then
      read(input_p_unit,*) nq_int
      allocate(xq_int(3,nq_int))
      allocate(wq_int(nq_int))
      do k=1,nq_int
        read(input_p_unit,*) (xq_int(i,k),i=1,3),wq_int(k)
      enddo

      xq_int=xq_int*twopi/celldm/bohr
      do n=1,nq_int
        call utility_cart_to_frac(xq_int(:,n),xq_s,real_lattice)
        xq_int(:,n)=xq_s(:)
      enddo

    else if(trim(adjustl(k_string)).eq.'file-tpiba') then
      read(input_p_unit,'(a)') filename
      filename = trim(adjustl(filename))
      write(stdout,*) 'Reading q-grid from file: '
      write(stdout,*) filename

      iounit=io_file_unit()
      open(unit=iounit,file=filename,status='unknown',form='formatted',IOSTAT=ios)
      if(ios.ne.0) then
        write(6,*) 'ERROR reading ',filename
      end if 

      read(iounit,*) nq_int
      allocate(xq_int(3,nq_int))
      allocate(wq_int(nq_int))

      do k=1,nq_int
        read(iounit,*) (xq_int(i,k),i=1,3),wq_int(k)
      enddo

      xq_int=xq_int*twopi/celldm/bohr
      do n=1,nq_int
        call utility_cart_to_frac(xq_int(:,n),xq_s,real_lattice)
        xq_int(:,n)=xq_s(:)
      enddo

    else if(trim(adjustl(k_string)).eq.'file-crystal') then
      read(input_p_unit,'(a)') filename
      filename = trim(adjustl(filename))
      write(stdout,*) 'Reading q-grid from file: '
      write(stdout,*) filename

      iounit=io_file_unit()
      open(unit=iounit,file=filename,status='unknown',form='formatted',IOSTAT=ios)
      if(ios.ne.0) then
        write(6,*) 'ERROR reading ',filename
      end if 

      read(iounit,*) nq_int
      allocate(xq_int(3,nq_int))
      allocate(wq_int(nq_int))

      do k=1,nq_int
        read(iounit,*) (xq_int(i,k),i=1,3),wq_int(k)
      enddo
    else   
      call error('read_weighted_k_and_q','Wrong weighted Qpoint type: '//trim(adjustl(k_string)),1)
    endif
  endif

  wktot=0.d0
  do k=1,nq_int
    wktot=wktot+wq_int(k)
  end do
  if (wktot .ne. 1) then
    write(err_str,*) 'q point weight to be renormalized: sum = ',wktot
    call warning ('read_k_and_q_points', TRIM(err_str), 0 ) 
    do k=1,nq_int
      wq_int(k)=wq_int(k)/wktot
    end do
  end if



  if (forceq_dot5)then
    do n=1,nq_int
      do i=1,3
        if(abs(xq_int(i,n)).ge.1.0) xq_int(i,n)=xq_int(i,n)-int(xq_int(i,n))
        if(xq_int(i,n).ge.0.5d0) xq_int(i,n)=xq_int(i,n)-1.0d0
        if(xq_int(i,n).lt.-0.5d0) xq_int(i,n)=xq_int(i,n)+1.0d0
      enddo
    end do
  endif

  !close(input_p_unit)

  if(verbosity.eq.'high')then
    if(pe_id.eq.1)then
      write(stdout,*) 'Writing k mesh file', 'kmesh.dat'
      open (777, FILE='kmesh.dat', position="append",  IOSTAT=ios)
      if(ios.ne.0)  write(stdout,*) 'problem opening file ', 'kmesh.dat'
      do k=1,nk_int
        WRITE(UNIT=777, FMT = "(3ES20.10)") (xk_int(j,k),j=1,3)
      enddo 
      close(777)
    end if
  end if

end subroutine read_weighted_k_and_q_points_to_interp


