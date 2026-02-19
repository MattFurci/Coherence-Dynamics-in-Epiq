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


program alpha2F
  use w90_constants, only :dp,ryd2eV,pi
  use kq_points,     only : xq_int,nq_int,wq_int
  use io_var, only : io_file_unit,stdout
  implicit none
!
! input variables
!
  integer                       :: nom, nsigma, n_mustar,wan_start,wan_end
  real(kind=dp)                 :: omega_min, omega_max
  real(kind=dp)                 :: chosen_sigma 
  real(kind=dp)                 :: celldm1
  real(kind=dp)                 :: sigma_a2f(4)
  CHARACTER(len=20)             :: prefix
 
!
! logical
!
!  lkp_sequential is used when the q-points in input are
!  not mixed with respect to the ones in the lambda file 
  logical                       :: lfound,lkp_sequential,bandres_lw
!
! integer variables
!
  integer                       :: ios, ilambdaunit,iunit2, nlines,idosunit
  integer                       :: iqs,i, mu, iqph, isigma,j, imu,iom
  integer                       :: nmodes, isigma_a2F,iwan,jwan,num_wann

!
! real variables
!

  real(kind=dp)                 :: dmu,dom, omega
  real(kind=dp)                 :: dummy,  conv_factor_lw, degauss, dsigma, w0g
  real(kind=dp)                 :: w0gauss
  real(kind=dp), allocatable    :: sigma_(:)
  real(kind=dp), allocatable    :: lambda(:,:)
  real(kind=dp), allocatable    :: gamma_allen(:,:), gamma_fermi(:,:),gamma_se(:,:)
  real(kind=dp), allocatable    :: double_delta(:),dosef(:),efermi_calc(:)
  real(kind=dp), allocatable    :: omega_ph(:), gamma_factor(:),a2F(:,:)
  real(kind=dp), allocatable    :: a2F_na(:,:),dos(:,:),a2F_res(:,:,:,:)
  real(kind=dp), allocatable    :: gamma_allen_res(:,:,:,:),lambda_res(:,:,:,:)

  

!
! real variables
!

  character(len=256)                 :: kline

  namelist / input_a2F / prefix,  nsigma, &
        omega_min, omega_max, nom, sigma_a2f,celldm1, &
        chosen_sigma, lkp_sequential,bandres_lw,wan_start,wan_end,num_wann

!
! Namelist defaults
!

  prefix=' '
  chosen_sigma=0.01
  celldm1=1.d0
  wan_start=1
  wan_end=0
  num_wann=0
  nsigma=-1
  bandres_lw=.false.
  omega_min=-5.d0
  omega_max=-5.d0
  nom=200
  lkp_sequential=.false.
  sigma_a2f(1)=0.1
  sigma_a2f(2)=0.2
  sigma_a2f(3)=0.3
  sigma_a2f(4)=0.4

!
! some constants
!
  conv_factor_lw=ryd2eV*1000.d0

!
! read namelist
!

  read(5,input_a2F,err=200,iostat=ios)

200 continue
  if(ios.ne.0) then 
     write(6,*) 'error in reading input',ios
     stop
  endif

   

  if(prefix.eq.' ') then
    write(6,*) 'Prefix missing!'
    stop
  endif

  if (bandres_lw )then
  if(num_wann.eq.0) then
    write(6,*) 'Please indicate the number of Wannier functions!'
    stop
  endif

  if(wan_end.eq.0) then
    write(6,*) 'Please explicitly indicate the band resolved a2F range using wan_start and wan_end!'
    stop
  endif
  end if



  call read_q_points_a2f(celldm1)

!
!   The I verify that the sum over the weights is one, otherwise
!   I renormalize the weights
!
  dummy=0.d0
  do iqs=1,nq_int
     if(dabs(xq_int(1,iqs)).gt.1.d-8.or.dabs(xq_int(2,iqs)).gt.1.d-8 &
          .or.dabs(xq_int(3,iqs)).gt.1.d-8) then
        dummy=dummy+wq_int(iqs)
     endif
  enddo

  write(6,*) ' sum of weights is ',dummy
  wq_int=wq_int/dummy

  write(6,*) ' renormalized to ',sum(wq_int)


  ilambdaunit=io_file_unit()
  if (.not.bandres_lw) open(unit=ilambdaunit,file=trim(adjustl(prefix))//'_lambda.d',status='unknown',form='formatted')
  if (bandres_lw) open(unit=ilambdaunit,file=trim(adjustl(prefix))//'_lambda_res.d',status='unknown',form='formatted')
  rewind(ilambdaunit)
     
!
!   How many lines in file ?
!

     call file_count_line(ilambdaunit,nlines)
     if (bandres_lw) write(6,*) trim(adjustl(prefix))//'_lambda_res.d has ',nlines,' lines'
     if (.not.bandres_lw) write(6,*) trim(adjustl(prefix))//'_lambda.d has ',nlines,' lines'
     rewind(ilambdaunit)

!
!   How many modes in file ?
!

     nmodes=0
     do i=1,nlines
        read(ilambdaunit,'(a)') kline
        if(kline(1:15)==' #  mode number') then
           read(kline(16:),*) mu
           if(mu.gt.nmodes) then
              nmodes=mu
           else
              exit
           endif
        endif
     enddo

     write(6,*) 'Number of modes is ',nmodes

     allocate(sigma_(nsigma))
     allocate(lambda(nsigma,nmodes))
     allocate(gamma_allen(nsigma,nmodes),gamma_fermi(nsigma,nmodes),gamma_se(nsigma,nmodes))
     allocate(double_delta(nsigma),dosef(nsigma),efermi_calc(nsigma))     
     allocate(omega_ph(nmodes))
     allocate(gamma_factor(nmodes))
     allocate(a2F(nom,4))
     allocate(dos(nom,4))
     !allocate(a2F_na(nom,4))
     if (bandres_lw) allocate(lambda_res(nsigma,nmodes,num_wann,num_wann))
     if (bandres_lw) allocate (gamma_allen_res(nsigma,nmodes,num_wann,num_wann))
     if (bandres_lw) allocate(a2F_res(nom,4,num_wann,num_wann))

     rewind(ilambdaunit) 
     a2F=0.0     
     dos=0.0
     !a2F_na=0.0     
     if (bandres_lw) a2F_res=0.0

     dom=(omega_max-omega_min)/nom 

     do iqph=1,nq_int
!
!      first I look
!
if (bandres_lw) then 
           call find_q_in_lambda_res_file(xq_int(1,iqph),sigma_,nsigma,nmodes,gamma_allen_res,&
             lambda_res,dosef,efermi_calc,omega_ph,num_wann,wan_start,wan_end,nlines,&
             ilambdaunit,lfound,lkp_sequential,6)
     else 
           
        call find_q_in_lambda_file(xq_int(1,iqph),sigma_,nsigma,nmodes,gamma_allen,gamma_se,&
             gamma_fermi,lambda,double_delta,dosef,efermi_calc,omega_ph,nlines,&
             ilambdaunit,lfound,lkp_sequential,6)
        end if

        if(.not.lfound) then 
        write(6,*) 'not all the q-points are in lambda file'
        write(6,*) 'As an example number ',iqph,' :'
write(6,*)  (xq_int(j,iqph),j=1,3)
        write(6,*) 'is not included. I cannot continue'
        stop
        endif
        chosen_sigma=chosen_sigma*Ryd2eV

        if(iqph.eq.1) then
        isigma_a2F=0
        do isigma=1,nsigma
        if(dabs(chosen_sigma-sigma_(isigma)).lt.1.d-4) then
        isigma_a2F=isigma
        exit
        endif
        enddo
        if( isigma_a2F.eq.0 ) then
        write(6,*) 'Value of sigma=',chosen_sigma,'  not included in lambda file'
        do isigma=1,nsigma
        write(6,'(f14.8)') sigma_(isigma)
        enddo
        stop
        else
        write(6,*) 'chosen_sigma= ', sigma_(isigma_a2F)
        endif
        endif

        do i=1,nom
        omega=omega_min+(i-1)*dom
        do isigma=1,4
        do mu=1,nmodes
        w0g = w0gauss ( (omega - omega_ph (mu)) / sigma_a2f(isigma), 0) &
/  sigma_a2f(isigma)
        if (.not.bandres_lw) then
        gamma_factor(mu)=lambda(isigma,mu)/gamma_allen(isigma,mu)
        a2F(i,isigma)=a2F(i,isigma)+lambda(isigma_a2F,mu)*omega_ph(mu)*wq_int(iqph)*w0g/2.0
        dos(i,isigma)=dos(i,isigma)+w0g*wq_int(iqph)*dom
        !a2F_na(i,isigma)=a2F_na(i,isigma)+&
        !gamma_fermi(isigma_a2F,mu)*gamma_factor(mu)*wq_int(iqph)*w0g/2.0 
        else 
        do iwan=wan_start,wan_end
        do jwan=wan_start,wan_end
        a2F_res(i,isigma,iwan,jwan)=a2F_res(i,isigma,iwan,jwan)+lambda_res(isigma_a2F,mu,iwan,jwan)&
        *w0g*wq_int(iqph)*omega_ph(mu)/2.0
        !write(stdout,*) a2F_res(i,isigma,iwan,jwan),lambda_res(i,isigma,iwan,jwan),w0g,wq_int(iqph)
        enddo
        enddo
        end if
        enddo
        enddo

        enddo



        enddo

close(ilambdaunit)



        if (.not.bandres_lw) then
ilambdaunit=io_file_unit()
        open(unit=ilambdaunit,file=trim(adjustl(prefix))//'_a2F.d',status='unknown',form='formatted')
rewind(ilambdaunit)

        idosunit=io_file_unit()
        open(unit=idosunit,file=trim(adjustl(prefix))//'_phdos.d',status='unknown',form='formatted')
rewind(idosunit)
        end if 

        if (bandres_lw) then 
ilambdaunit=io_file_unit()
open(unit=ilambdaunit,file=trim(adjustl(prefix))//'_a2F_res.d',status='unknown',form='formatted')
rewind(ilambdaunit)
        end if
        !iunit2=io_file_unit()
        !open(unit=iunit2,file=trim(adjustl(prefix))//'_a2F_na.d',status='unknown',form='formatted')
!rewind(iunit2)
        write(stdout,*) 'units of omega are are meV, a2F is adimensional'
  if (bandres_lw) then
   do iwan=wan_start,wan_end
    do jwan=wan_start,wan_end
          write(ilambdaunit,'(2i4)') iwan,jwan
        do i=1,nom
        omega=omega_min+(i-1)*dom
        write(ilambdaunit,'(5f14.8)') omega, (a2F_res(i,j,iwan,jwan),j=1,4)
        enddo
        end do
       end do
 else
        do i=1,nom
        omega=omega_min+(i-1)*dom
        write(ilambdaunit,'(5f14.8)') omega, (a2F(i,j),j=1,4)
        write(idosunit,'(5f14.8)') omega, (dos(i,j),j=1,4)
        !write(iunit2,'(5f14.8)') omega, (a2F_na(i,j),j=1,4)
        enddo
 end if
        write(stdout,*) 'done!'
        !close(ilambdaunit)
        !close(iunit2)
        !if (.not.bandres_lw) close(idosunit)



        !deallocate(sigma_)
        !deallocate(lambda)
        !deallocate(gamma_allen,gamma_fermi,gamma_se)
        !deallocate(double_delta,dosef, efermi_calc)
        !deallocate(omega_ph)
        !deallocate(gamma_factor) 
        !deallocate(a2F)
        !if (bandres_lw) deallocate (lambda_res)
        !if (bandres_lw) deallocate (gamma_allen_res)
        !if (bandres_lw) deallocate (a2F_res)
!deallocate(a2F_na)


        end program alpha2F




subroutine read_q_points_a2f(celldm)
        use w90_constants, only : dp
        use w90_constants, only : twopi,bohr
        use utility,   only : utility_cart_to_frac
        use kq_points,     only : xq_int,nq_int,wq_int
        implicit none

        integer                :: k,n,i,j,start_k,nq1_int,nq2_int,nq3_int
        real(kind=dp)          :: xq_s(3),dummy,sh(3), celldm
real(kind=dp)          :: real_lattice(3,3)
  real(kind=dp) ,allocatable::xq_int_(:,:)
        CHARACTER(len=20)      ::k_string

        !
        ! here I should read the lattice vectors
        ! 

        k_string=' '
        read(5,*) k_string
            if(trim(adjustl(k_string)).eq.'automatic'.or.trim(adjustl(k_string)).eq.'AUTOMATIC') then
      !        if(nproc.gt.1) then
      !           write(stdout,*) 'not implemented in parallel case !'
      !           call mpi_finalize(info)
      !        endif
      write(6,*) 'automatic generation q-points'
      read(5,*) nq1_int,nq2_int,nq3_int, sh(1),sh(2),sh(3)
      nq_int=nq1_int*nq2_int*nq3_int
      if((sh(1).lt.0.d0.or.sh(2).lt.0.d0.or.sh(3).lt.0.d0)) then
        write(6,*) 'please specify the random q-points using the CRYSTAL option'
        stop
      else
        sh=0.d0
      endif
      allocate(xq_int(3,nq_int))
      allocate(wq_int(nq_int))
      allocate(xq_int_(3,nq1_int*nq2_int*nq3_int))

      do i=0,nq1_int-1
        do j=0,nq2_int-1
          do k=0,nq3_int-1
            !  this is nothing but consecutive ordering
            n = k + j*nq3_int + i*nq2_int*nq3_int
            !  xkg are the components of the complete grid in crystal axis
            if (n.gt.0) then
            xq_int_(1,n) = DBLE(i)/nq1_int  + sh(1)/2.0/nq1_int
            xq_int_(2,n) = DBLE(j)/nq2_int  + sh(2)/2.0/nq2_int
            xq_int_(3,n) = DBLE(k)/nq3_int  + sh(3)/2.0/nq3_int
            end if
          end do
        end do
      end do
      nq_int= nq_int-1
      wq_int=1.0/DBLE(nq1_int*nq2_int*nq3_int)
      xq_int=xq_int_
      deallocate(xq_int_)

        elseif(trim(adjustl(k_string)).eq.'crystal'.or.trim(adjustl(k_string)).eq.'CRYSTAL') then
        read(5,*) nq_int
        start_k=2
        allocate(xq_int(3,nq_int))
        allocate(wq_int(nq_int))
        read(5,*) (xq_int(i,1),i=1,3),wq_int(1)
        if(dabs(xq_int(1,1)).lt.1.d-6.and. &        
        dabs(xq_int(2,1)).lt.1.d-6.and. &        
        dabs(xq_int(3,1)).lt.1.d-6) then
        nq_int= nq_int-1
        start_k = 1
        endif
        do k=start_k,nq_int
        read(5,*) (xq_int(i,k),i=1,3),wq_int(k)
        enddo
  elseif(trim(adjustl(k_string)).eq.'tpiba'.or. &
       trim(adjustl(k_string)).eq.'TPIBA') then
      read(5,*) (real_lattice(1,i), i=1,3)  
      read(5,*) (real_lattice(2,i), i=1,3)
      read(5,*) (real_lattice(3,i), i=1,3)     
     read(5,*) nq_int
     allocate(xq_int(3,nq_int))
     allocate(wq_int(nq_int))
     do k=1,nq_int
        read(5,*) (xq_int(i,k),i=1,3),wq_int(k)
     enddo
     xq_int=xq_int*twopi/celldm/bohr
     do n=1,nq_int
        call utility_cart_to_frac(xq_int(:,n),xq_s,real_lattice)
        xq_int(:,n)=xq_s(:)
     enddo
  endif



  return
end subroutine read_q_points_a2f
