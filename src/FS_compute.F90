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

!This module is adapted from wannier90
!this routine compute the FS to be used for the gap plot and writes it in a .bxsf format
subroutine FS_compute(nk1ef,nk2ef,nk3ef,nk_int, xk_int, nrpts,&
     ndegen, irvec, nel, nel_r, bands, sigma, Fermi_thickness, efermi_calc, stdout)
  use w90_constants, only : dp
  use wannier_window, only : num_kpts, num_wann, num_kpts, ham_r
  use parallel_var, only : pe_id
  use input_param, only : efermi, verbosity, ef_from_input
  use io_var, only : io_file_unit, io_time
  use cpu_timing, only : time_efermi
  use kq_points, only : nk_tot_gen
  implicit none
  integer :: nk_int, nq_int, nkfs, nkpqfs, nrpts, stdout
  integer :: nk1ef, nk2ef, nk3ef
  integer :: irvec(3,3*num_kpts)
  integer :: ndegen(3*num_kpts)
  real(kind=dp) :: nel, nel_r, sigma, efermi_calc, Fermi_thickness
  real(kind=dp) :: bands(num_wann,nk_int), xk_int(3,nk_int)
! internal
  logical :: wann_on_Fsurf
  integer :: nk_target, nk_guess
  INTEGER :: iounit, ierr 
  real(kind=dp) :: efermi_stored, error_on_efermi,  maxerror, maxerror_
  real(kind=dp),allocatable :: xk_guess(:,:), bands_guess(:,:),wk_guess(:)
! functions
  real(kind=dp)          :: drand1
! loops
  integer :: k, j,i, ikx,iky,ikz
  integer :: igriddim(3)

  time_efermi(1)=io_time()

  nk_guess=nk1ef*nk2ef*nk3ef
  
  !
  !  I first have to determine the Fermi level, at least roughly
  !
  
  
  if(ef_from_input) then
     efermi_calc=efermi
     write(stdout,*) '   The Fermi level (eV) is set from input to ',efermi_calc
  else

     allocate(xk_guess(3,nk_guess))
     allocate(bands_guess(num_wann,nk_guess))
     allocate(wk_guess(nk_guess))
     igriddim(1)=1
     igriddim(2)=1
     igriddim(3)=1
     k=0
     if(nk1ef.eq.1) igriddim(1)=0
     if(nk2ef.eq.1) igriddim(2)=0
     if(nk3ef.eq.1) igriddim(3)=0

     do ikx=1,nk1ef
        do iky=1,nk2ef
          do ikz=1,nk3ef
             k=k+1
	     do j=1,3
	       xk_guess(j,k)=drand1()*real(igriddim(j))
	     enddo  
             
	  enddo
        enddo
     enddo

     do k=1,nk_guess
        call interpolate_bands(nrpts,ndegen,num_wann,xk_guess(1,k),irvec,bands_guess(1,k),ham_r)
     enddo
  
     
     !call look_for_Fermi_level_nc(nel,nel_r,num_wann,nk_guess,bands_guess,efermi,efermi_calc,sigma,0,.false.)     
      wk_guess=1.0/real(nk_guess)
     call look_for_Fermi_level(nel,nel_r,num_wann,nk_guess,wk_guess,bands_guess,efermi,efermi_calc,sigma,0)     
     write(stdout,*) 'Fermi level using ',nk_guess,'k-points is',efermi_calc,'(eV)'

     deallocate(xk_guess)
     deallocate(bands_guess)
     
  endif

  time_efermi(2)=io_time()-time_efermi(1)

  call plot_fermi_surface(nk1ef,nk2ef,nk3ef,efermi_calc)
  !
  ! I generate first Nk k-points on FS
  !


  return

end subroutine FS_compute

  !===========================================================!
  subroutine plot_fermi_surface(nkx,nky,nkz,efermi_calc)
    !===========================================================!
    !                                                           !
    !!  Prepares a Xcrysden bxsf file to view the fermi surface 
    !                                                           !
    !===========================================================!
    use w90_constants,   only : dp,cmplx_0,cmplx_i,twopi
    use io_var,          only : io_error,stdout,io_file_unit,&
                                io_date,io_time
    use input_param,   only : recip_lattice,prefix
    use computing_var, only : irvec,nrpts,ndegen
    use wannier_window, only : ham_r,num_wann

    implicit none

    complex(kind=dp) ,allocatable :: ham_pack(:)
    complex(kind=dp)   :: fac
    complex(kind=dp) ,allocatable :: ham_kprm(:,:)
    complex(kind=dp) ,allocatable :: U_int(:,:)
    complex(kind=dp) ,allocatable :: cwork(:)
    real(kind=dp) ,allocatable    :: rwork(:)
    real(kind=dp),allocatable  :: eig_int(:,:)
    real(kind=dp)      :: rdotk,time0,efermi_calc
    integer, allocatable :: iwork(:),ifail(:)
    integer              :: loop_x,loop_y,loop_z,INFO,ikp,i,j,ierr
    integer              :: nkx,nky,nkz
    integer              :: irpt,nfound,npts_plot,loop_kpt,bxsf_unit
    character(len=9)     :: cdate, ctime
    !
    !if (timing_level>1) call io_stopwatch('plot: fermi_surface',1)
    time0=io_time()
    write(stdout,*)
    write(stdout,'(1x,a)') 'Calculating Fermi surface'
    write(stdout,*)
    !
    allocate(ham_pack((num_wann*(num_wann+1))/2),stat=ierr)
    if (ierr/=0) call io_error('Error in allocating ham_pack plot_fermi_surface') 
    allocate(ham_kprm(num_wann,num_wann),stat=ierr)
    if (ierr/=0) call io_error('Error in allocating ham_kprm plot_fermi_surface')
    allocate(U_int(num_wann,num_wann),stat=ierr)
    if (ierr/=0) call io_error('Error in allocating U_int in plot_fermi_surface')
    allocate(cwork(2*num_wann),stat=ierr)
    if (ierr/=0) call io_error('Error in allocating cwork in plot_fermi_surface')
    allocate(rwork(7*num_wann),stat=ierr)
    if (ierr/=0) call io_error('Error in allocating rwork in plot_fermi_surface')
    allocate(iwork(5*num_wann),stat=ierr)
    if (ierr/=0) call io_error('Error in allocating iwork in plot_fermi_surface')
    allocate(ifail(num_wann),stat=ierr)
    if (ierr/=0) call io_error('Error in allocating ifail in plot_fermi_surface')
    !
    npts_plot=(nkx+1)*(nky+1)*(nkz+1)
    allocate(eig_int(num_wann,npts_plot),stat=ierr)
    if (ierr/=0) call io_error('Error in allocating eig_int in plot_fermi_surface')
    eig_int=0.0_dp
    U_int=(0.0_dp,0.0_dp)
    !
    ikp=0
    do loop_x=1,nkx+1
       do loop_y=1,nky+1
          do loop_z=1,nkz+1
             ikp=ikp+1

             ham_kprm=cmplx_0
             do irpt=1,nrpts
                rdotk=twopi*real( (loop_x-1)*irvec(1,irpt)/real(nkx,dp)+ &
                     (loop_y-1)*irvec(2,irpt)/real(nky,dp) + (loop_z-1)* &
                     irvec(3,irpt)/real(nkz,dp) ,dp)
                fac=cmplx(cos(rdotk),sin(rdotk),dp)/real(ndegen(irpt),dp)
                ham_kprm=ham_kprm+fac*ham_r(:,:,irpt)
             end do
             ! Diagonalise H_k (->basis of eigenstates)
             do j=1,num_wann
                do i=1,j
                   ham_pack(i+((j-1)*j)/2)=ham_kprm(i,j)
                enddo
             enddo
             call ZHPEVX('N','A','U',num_wann,ham_pack,0.0_dp,0.0_dp,0,0,-1.0_dp, &
                  nfound,eig_int(1,ikp),U_int,num_wann,cwork,rwork,iwork,ifail,info)
             if(info < 0) then
                write(stdout,'(a,i3,a)') 'THE ',-info, ' ARGUMENT OF ZHPEVX HAD AN ILLEGAL VALUE'
                call io_error('Error in plot_fermi_surface')
             endif
             if(info > 0) then
                write(stdout,'(i3,a)') info,' EIGENVECTORS FAILED TO CONVERGE'
                call io_error('Error in plot_fermi_surface')
             endif
          end do
       end do
    end do

    call io_date(cdate, ctime)
    bxsf_unit=io_file_unit()
    open(bxsf_unit,FILE=trim(prefix)//'.bxsf',STATUS='UNKNOWN',FORM='FORMATTED')
    write(bxsf_unit,*) ' BEGIN_INFO'
    write(bxsf_unit,*) '      #'
    write(bxsf_unit,*) '      # this is a Band-XCRYSDEN-Structure-File'
    write(bxsf_unit,*) '      # for Fermi Surface Visualisation'
    write(bxsf_unit,*) '      #'
    write(bxsf_unit,*) '      # Generated by the EPIq code (adapted from the wannier90 code)'
    write(bxsf_unit,*) '      # On ',cdate,' at ',ctime
    write(bxsf_unit,*) '      #'
    write(bxsf_unit,*) efermi_calc, '  (Fermi Energy)'
    write(bxsf_unit,*) ' END_INFO'
    write(bxsf_unit,*) 
    write(bxsf_unit,*) ' BEGIN_BLOCK_BANDGRID_3D'
    write(bxsf_unit,*) 'from_wannier_code'
    write(bxsf_unit,*) ' BEGIN_BANDGRID_3D_fermi'
    write(bxsf_unit,*) num_wann
    write(bxsf_unit,*) nkx+1,nky+1,nkz+1
    write(bxsf_unit,*) '0.0 0.0 0.0'
    write(bxsf_unit,*) (recip_lattice(1,i), i=1,3)
    write(bxsf_unit,*) (recip_lattice(2,i), i=1,3)
    write(bxsf_unit,*) (recip_lattice(3,i), i=1,3)
    do i=1,num_wann
       write(bxsf_unit,*) 'BAND: ',i
       do loop_kpt=1,npts_plot
          write(bxsf_unit,'(2E16.8)') eig_int(i,loop_kpt)
       enddo
    enddo
    write(bxsf_unit,*) 'END_BANDGRID_3D'
    write(bxsf_unit,*) ' END_BLOCK_BANDGRID_3D'
    close(bxsf_unit)

    write(stdout,'(1x,a,f11.3,a)') 'Time to calculate interpolated Fermi surface ',io_time()-time0,' (sec)'
    write(stdout,*)
    !    
    !if (timing_level>1) call io_stopwatch('plot: fermi_surface',2)
    !
    return

  end subroutine plot_fermi_surface


