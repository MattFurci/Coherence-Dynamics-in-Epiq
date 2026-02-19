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

subroutine generate_k_points_random_on_FS(nk1ef,nk2ef,nk3ef,nk_int, xk_int, nrpts,&
     ndegen, irvec, nel, nel_r, bands, sigma, Fermi_thickness, efermi_calc, stdout)
  use w90_constants, only : dp
  use wannier_window, only : num_kpts, num_wann, num_kpts, ham_r
  use parallel_var, only : pe_id
  use input_param, only : efermi, verbosity, ef_from_input
  use io_var, only : io_file_unit, io_time
  use cpu_timing, only : time_efermi
  use kq_points, only : nk_tot_gen
  implicit none
  include 'mpif.h'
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

  !
  ! I generate first Nk k-points on FS
  !
  
  nkfs=0
  nk_tot_gen=0

      igriddim(1)=1
     igriddim(2)=1
     igriddim(3)=1
     k=0
     if(nk1ef.eq.1) igriddim(1)=0
     if(nk2ef.eq.1) igriddim(2)=0
     if(nk3ef.eq.1) igriddim(3)=0
 

 
  whilelooponk : do while(nkfs.lt.nk_int)

     !
     ! I start with the first guess of random k-points
     !
     do j=1,3
        xk_int(j,nkfs+1) = drand1()*real(igriddim(j))
     enddo
     nk_tot_gen=nk_tot_gen+1
     
     call interpolate_bands(nrpts,ndegen,num_wann,xk_int(1,nkfs+1),irvec,bands(1,nkfs+1),ham_r)
     
     !
     !  
     !  I establish if it is on the FS
     !
     
     
     wannierloop1 : do i=1,num_wann
        if (dabs(bands(i,nkfs+1)-efermi_calc).lt.Fermi_thickness) then
           nkfs=nkfs+1
           exit wannierloop1
        endif
     enddo wannierloop1

  
  enddo whilelooponk

  

  write(stdout,*) '   Number of random k-points generated : ', nk_tot_gen
  write(stdout,*) '   Number of k-points on Fermi surface obtained : ', nkfs
  
  write(stdout,*) '   Number of electrons should be ',nel, '( Always check ! ) '

  if(verbosity.eq.'high') then
     iounit=io_file_unit()
     if(pe_id.eq.1) then
        open(unit=iounit,file='K_POINTS.D',status='unknown',form='formatted')
     else
        OPEN( UNIT = stdout, FILE = '/dev/null', STATUS = 'UNKNOWN', form='formatted' )
     endif
     rewind(iounit)
     write(iounit,*) '# nk_on_FS,  nk_total, weight'
     write(iounit,'(2i10,1F20.12)') nk_int, nk_tot_gen,2.d0/real(nk_tot_gen,dp) 
     do k=1,nk_int
        write(iounit,'(3F16.8)') (xk_int(j,k),j=1,3)
     enddo

  endif

  time_efermi(2)=io_time()-time_efermi(1)

  return

end subroutine generate_k_points_random_on_FS
