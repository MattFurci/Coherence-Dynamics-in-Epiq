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


subroutine read_q_points_from_gmat(nq,xq,celldm,prefix,stdout)

  use w90_constants, only : dp
  use io_var, only : io_file_unit
  use input_param, only : elphmat_dir

  implicit none 

  integer, INTENT(IN) :: nq, stdout
  real(kind=dp), INTENT(OUT) :: xq(3,nq), celldm(6)
  CHARACTER(len=20), INTENT(in)             :: prefix
  ! internal
  logical :: ldummy
  integer                 :: iqph, lstr_j, iounit, idummy
  real(kind=dp)           :: xq_r(3),rdummy
  CHARACTER(len=3)        :: band_i
  CHARACTER(len=256)        :: fname

  iqph=1
  
  call define_band_string(iqph,band_i,lstr_j)

  iounit=io_file_unit()
  fname = trim(adjustl(elphmat_dir))//trim(adjustl(prefix))//'_elph.mat.q_'//band_i(1:lstr_j)
  open(unit=iounit,file=trim(adjustl(fname)),status='unknown',form='unformatted') 
  REWIND (iounit)
  READ (iounit) (xq(j,iqph),j=1,3)
  READ(iounit) ldummy, idummy, ldummy
  READ (iounit) rdummy

  READ (iounit) idummy, idummy, idummy !nbnd_r = total number of bands in pw
  READ (iounit) idummy, idummy, idummy, idummy

  READ (iounit) idummy,(celldm(j),j=1,6)

  close(iounit)

  do iqph=2,nq
     call define_band_string(iqph,band_i,lstr_j)
!     write(stdout,*) '++++++++++++++++++++'
!     write(stdout,*) 'Reading file ... ',trim(adjustl(prefix))//'_elph.mat.q'//band_i(1:lstr_j)
     
      iounit=io_file_unit()
      fname = trim(adjustl(elphmat_dir))//trim(adjustl(prefix))//'_elph.mat.q_'//band_i(1:lstr_j)
      open(unit=iounit,file=trim(adjustl(fname)),status='unknown',form='unformatted') 
      REWIND (iounit)
     READ (iounit) (xq(j,iqph),j=1,3)
     
     close(iounit)
  enddo

  !
  ! I should probably add here a check to see if the momenta are
  !    not equivalent
  !

  return
end subroutine read_q_points_from_gmat


!
!  read k and q-points for interpolation
!
!  q-points are read if iqread=.true.
!  k-points are read if ikread=.true.
!
subroutine read_k_and_q_points_to_interp(input_p_unit,celldm, &
     real_lattice,stdout,nproc,pe_id,ikread,iqread)
  use w90_constants, only : dp
  use w90_constants, only : twopi,bohr
  use utility,   only : utility_cart_to_frac
  use kq_points,     only : xk_int,xq_int,nk_int,nq_int,wq_int, lnkfs, &
    nk1ef, nk2ef, nk3ef
  use input_param,   only : iseed, calculation
  use cpu_timing, only : time_identify_kpq
  use io_var, only : io_time
  implicit none
  include 'mpif.h'
  logical                :: iqread, ikread
  integer                :: input_p_unit,nproc,pe_id,stdout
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
     elseif(trim(adjustl(k_string)).eq.'tpiba'.or. &
          trim(adjustl(k_string)).eq.'TPIBA') then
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
        if(nproc.eq.1) then
           nq_int=nq1_int*nq2_int*nq3_int
        else
           nq_int=nq1_int*nq2_int*nq3_int/nproc
           if(nq_int*nproc.ne.nq1_int*nq2_int*nq3_int) then
              write(stdout,*) 'Number of q-points must be a multiple of nproc!'
              write(stdout,*) 'STOPPED'
              call mpi_finalize(info)
              stop
           endif
        endif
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
        if(nproc.eq.1) then
           xq_int=xq_int_
        else
           do j=1,nproc
              if(j.eq.pe_id) then
                 do iqph=1,nq_int
                    xq_int(1:3,iqph)=xq_int_(1:3,(j-1)*nq_int+iqph)
                 enddo
              endif
           enddo
           deallocate(xq_int_)
        endif
     elseif(trim(adjustl(k_string)).eq.'crystal'.or.trim(adjustl(k_string)).eq.'CRYSTAL') then
        if(nproc.eq.1) then
           read(input_p_unit,*) nq_int
           allocate(xq_int(3,nq_int))
           allocate(wq_int(nq_int))
           do k=1,nq_int
              read(input_p_unit,*) (xq_int(i,k),i=1,3)
           enddo
        else
           read(input_p_unit,*) nq_int_r
           nq_int=nq_int_r/nproc
           
           allocate(xq_int(3,nq_int))
           allocate(wq_int(nq_int))
           if(nproc*nq_int.ne.nq_int_r) then
              write(stdout,*) 'Error, the number of q-point must be a multiple of #processors'
              call mpi_finalize(info)
           endif
           
           do j=1,nproc
              if(j.eq.pe_id) then
                 do k=1,nq_int
                    read(input_p_unit,*) (xq_int(i,k),i=1,3)
                 enddo
              else
                 do k=1,nq_int
                    read(input_p_unit,*) dummy,dummy,dummy,dummy
                 enddo
              endif
           enddo
           !              iqstart=(pe_id - 1)*nq_int+1
           !              iqend  = pe_id*nq_int
           !              if(iqstart.ne.1) then
           !                 do k=1,iqstart-1
           !                    read(input_p_unit,*) dummy,dummy,dummy,dummy
           !                 enddo
           !                 do k=iqstart,iqend
           !                    read(input_p_unit,*) (xq_int(i,k-iqstart+1),i=1,3),wq_int(k-iqstart+1)
           !                 enddo
           !                 do k=iqend+1,nq_int
           !                    read(input_p_unit,*) dummy,dummy,dummy,dummy
           !                 enddo
           !              else
           !                 do k=iqstart,iqend
           !                    read(input_p_unit,*) (xq_int(i,k),i=1,3),wq_int(k)
           !                 enddo
           !                 do k=iqend+1,nq_int
           !                    read(input_p_unit,*) dummy,dummy,dummy,dummy
           !                 enddo
           !              endif
        endif
     elseif(trim(adjustl(k_string)).eq.'tpiba'.or. &
          trim(adjustl(k_string)).eq.'TPIBA') then
        if(nproc.eq.1) then
           read(input_p_unit,*) nq_int
           allocate(xq_int(3,nq_int))
           allocate(wq_int(nq_int))
           do k=1,nq_int
              read(input_p_unit,*) (xq_int(i,k),i=1,3)
           enddo
        else
           read(input_p_unit,*) nq_int_r
           nq_int=nq_int_r/nproc
           
           allocate(xq_int(3,nq_int))
           allocate(wq_int(nq_int))
           
           if(nproc*nq_int.ne.nq_int_r) then
              write(stdout,*) 'Error, the number of q-point must be a multiple of #processors'
              call mpi_finalize(info)
           endif
           do j=1,nproc
              if(j.eq.pe_id) then
                 do k=1,nq_int
                    read(input_p_unit,*) (xq_int(i,k),i=1,3)
                 enddo
              else
                 do k=1,nq_int
                    read(input_p_unit,*) dummy,dummy,dummy,dummy
                 enddo
              endif
           enddo
           
           !              iqstart=(pe_id - 1)*nq_int+1
           !              iqend  = pe_id*nq_int
           !              if(iqstart.ne.1) then
           !                 do k=1,iqstart-1
           !                    read(input_p_unit,*) dummy,dummy,dummy,dummy
           !                 enddo
           !                 do k=iqstart,iqend
           !                    read(input_p_unit,*) (xq_int(i,k-iqstart+1),i=1,3),wq_int(k-iqstart+1)
           !                 enddo
           !                 do k=iqend+1,nq_int
           !                    read(input_p_unit,*) dummy,dummy,dummy,dummy
           !                 enddo
           !              else
           !                 do k=iqstart,iqend
           !                    read(input_p_unit,*) (xq_int(i,k),i=1,3),wq_int(k)
           !                 enddo
           !                 do k=iqend+1,nq_int
           !                    read(input_p_unit,*) dummy,dummy,dummy,dummy
           !                 enddo
           !              endif
        endif
        
        
        xq_int=xq_int*twopi/celldm/bohr
        do n=1,nq_int
           call utility_cart_to_frac(xq_int(:,n),xq_s,real_lattice)
           xq_int(:,n)=xq_s(:)
        enddo
        
     endif
     
     
  endif
  
  
  close(input_p_unit)
  
     

end subroutine read_k_and_q_points_to_interp



