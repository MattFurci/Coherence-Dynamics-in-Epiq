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


!================================================================================!
subroutine wigner_seitz_copy(nrpts,num_kpts,ndegen,irvec,mp_grid,real_metric,count_pts)
  !================================================================================!
  ! Calculates a grid of points that fall inside of (and eventually on the         !
  ! surface of) the Wigner-Seitz supercell centered on the origin of the B         !
  ! lattice with primitive translations nmonkh(1)*a_1+nmonkh(2)*a_2+nmonkh(3)*a_3  !
  !================================================================================!

  use w90_constants, only : dp

  ! irvec(i,irpt)     The irpt-th Wigner-Seitz grid point has components
  !                   irvec(1:3,irpt) in the basis of the lattice vectors
  ! ndegen(irpt)      Weight of the irpt-th point is 1/ndegen(irpt)
  ! nrpts             number of Wigner-Seitz grid points

  implicit none

  logical, intent(in) :: count_pts
  integer :: ndegen(3*num_kpts),irvec(3,3*num_kpts),nrpts,num_kpts
  real(kind=dp) :: real_metric(3,3) 
  integer       :: ndiff (3), mp_grid(3)
  real(kind=dp) :: dist(125),tot,dist_min
  integer       :: n1,n2,n3,i1,i2,i3,icnt,i,j



  ! The Wannier functions live in a supercell of the real space unit cell
  ! this supercell is mp_grid unit cells long in each direction
  !
  ! We loop over grid points r on a unit cell that is 8 times larger than this
  ! primitive supercell. 
  !
  ! One of these points is in the W-S cell if it is closer to R=0 than any of the
  ! other points, R (where R are the translation vectors of the supercell)

  ! In the end nrpts contains the total number of grid
  ! points that have been found in the Wigner-Seitz cell

  nrpts = 0  
  do n1 = -mp_grid(1) , mp_grid(1)  
    do n2 = -mp_grid(2), mp_grid(2)  
      do n3 = -mp_grid(3),  mp_grid(3)  
        ! Loop over the 125 points R. R=0 corresponds to i1=i2=i3=1, or icnt=14
        icnt = 0  
        do i1 = -2, 2
          do i2 = -2, 2  
            do i3 = -2, 2  
              icnt = icnt + 1  
              ! Calculate distance squared |r-R|^2
              ndiff(1) = n1 - i1 * mp_grid(1)  
              ndiff(2) = n2 - i2 * mp_grid(2)  
              ndiff(3) = n3 - i3 * mp_grid(3)  
              dist(icnt) = 0.0_dp  
              do i = 1, 3  
                do j = 1, 3  
                  dist(icnt) = dist(icnt) + real(ndiff(i),dp) * real_metric(i,j) &
                    * real(ndiff(j),dp)
                enddo
              enddo
            enddo
          enddo


        enddo
        dist_min=minval(dist)
        if (abs(dist(63) - dist_min ) .lt.1.d-7) then
          nrpts = nrpts + 1  
          if(.not. count_pts) then
            ndegen(nrpts)=0
            do i=1,125
              if (abs (dist (i) - dist_min) .lt.1.d-7) ndegen(nrpts)=ndegen(nrpts)+1
            end do
            irvec(1, nrpts) = n1  
            irvec(2, nrpts) = n2   
            irvec(3, nrpts) = n3   
          endif
        end if

        !n3
      enddo
      !n2
    enddo
    !n1
  enddo
  !
  if(count_pts) return


  ! Check the "sum rule"
  tot = 0.0_dp  
  do i = 1, nrpts  
    tot = tot + 1.0_dp/real(ndegen(i),dp)  
  enddo
  if (abs (tot - real(mp_grid(1) * mp_grid(2) * mp_grid(3),dp) ) > 1.e-8_dp) then
    write(6,*) 'ERROR in plot_wigner_seitz: error in finding Wigner-Seitz points'
    stop
  endif


  return  
end subroutine wigner_seitz_copy


!==========================================================!
subroutine plot_get_Or_forchi(nrpts,num_kpts,num_wann,kpt_latt,u_matrix,&
    u_matrix_k,irvec,nmodes,Op,O_r)
  !==========================================================!
  !                                                          !
  !  Calculate un operator in real space and in the WF basis !
  !                                                          !
  !    u_matrix=U(k+q)                                       !
  !                                                          !
  !    u_matrix_k=U(k)                                       !
  !==========================================================!
  use w90_constants, only : dp,cmplx_0,cmplx_i,twopi

  implicit none

  integer :: nrpts,num_kpts,num_wann,nmodes
  integer :: irvec(3,3*num_kpts)
  real(kind=dp) :: kpt_latt(3,num_kpts)
  complex(kind=dp) :: u_matrix(num_wann,num_wann,num_kpts)
  complex(kind=dp) :: u_matrix_k(num_wann,num_wann,num_kpts)


  complex(kind=dp)   :: O_k(num_wann,num_wann,nmodes,num_kpts)
  complex(kind=dp)   :: Op(num_wann,num_wann,nmodes,num_kpts)
  complex(kind=dp)   :: O_r(num_wann,num_wann,nmodes,nrpts)
  complex(kind=dp)   :: fac
  real(kind=dp)      :: rdotk
  integer            :: loop_kpt,i,j,m,loop_rpt,counter,mu,n


  O_k=cmplx_0
  O_r=cmplx_0



  ! Rotate operator into the basis of smooth bloch states 
  !          O(k)=U^{dagger}(k).Op(k).U(k)
  ! 

  do loop_kpt=1,num_kpts
    do i=1,num_wann
      do j=1,num_wann
        do m=1,num_wann
          do n=1,num_wann
            O_k(j,i,:,loop_kpt)=O_k(j,i,:,loop_kpt)+Op(n,m,:,loop_kpt)* &
              u_matrix(m,i,loop_kpt)*conjg(u_matrix_k(n,j,loop_kpt))
          enddo
        enddo
      enddo
    enddo
  enddo


  ! Fourier transform rotated hamiltonian into WF basis
  ! H_ij(k) --> H_ij(R) = (1/N_kpts) sum_k e^{-ikR} H_ij(k)

  do loop_rpt=1,nrpts
    do loop_kpt=1,num_kpts
      rdotk=twopi*dot_product(kpt_latt(:,loop_kpt),real(irvec(:,loop_rpt),dp))
      fac=exp(-cmplx_i*rdotk)/real(num_kpts,dp)
      O_r(:,:,:,loop_rpt)=O_r(:,:,:,loop_rpt)+fac*O_k(:,:,:,loop_kpt)
    enddo
  enddo


end subroutine plot_get_Or_forchi


!==========================================================!
subroutine plot_get_Or(nrpts,num_kpts,num_wann,kpt_latt,u_matrix,&
    u_matrix_k,irvec,nmodes,Op,O_r)
  !==========================================================!
  !                                                          !
  !  Calculate un operator in real space and in the WF basis !
  !                                                          !
  !    u_matrix=U(k+q)                                       !
  !                                                          !
  !    u_matrix_k=U(k)                                       !
  !==========================================================!
  use w90_constants, only : dp,cmplx_0,cmplx_i,twopi

  implicit none

  integer :: nrpts,num_kpts,num_wann,nmodes
  integer :: irvec(3,3*num_kpts)
  real(kind=dp) :: kpt_latt(3,num_kpts)
  complex(kind=dp) :: u_matrix(num_wann,num_wann,num_kpts)
  complex(kind=dp) :: u_matrix_k(num_wann,num_wann,num_kpts)


  complex(kind=dp)   :: O_k(num_wann,num_wann,nmodes,num_kpts)
  complex(kind=dp)   :: Op(num_wann,num_wann,nmodes,num_kpts)
  complex(kind=dp)   :: O_r(num_wann,num_wann,nmodes,nrpts)
  complex(kind=dp)   :: fac
  real(kind=dp)      :: rdotk
  integer            :: loop_kpt,i,j,m,loop_rpt,counter,mu,n


  O_k=cmplx_0
  O_r=cmplx_0



  ! Rotate operator into the basis of smooth bloch states 
  !          O(k)=U^{dagger}(k).Op(k).U(k)
  ! 

  do loop_kpt=1,num_kpts
    do i=1,num_wann
      do j=1,num_wann
        do m=1,num_wann
          do n=1,num_wann
            O_k(i,j,:,loop_kpt)=O_k(i,j,:,loop_kpt)+Op(m,n,:,loop_kpt)* &
              conjg(u_matrix(m,i,loop_kpt))*u_matrix_k(n,j,loop_kpt)
          enddo
        enddo
      enddo
    enddo
  enddo


  ! Fourier transform rotated hamiltonian into WF basis
  ! H_ij(k) --> H_ij(R) = (1/N_kpts) sum_k e^{-ikR} H_ij(k)

  do loop_rpt=1,nrpts
    do loop_kpt=1,num_kpts
      rdotk=twopi*dot_product(kpt_latt(:,loop_kpt),real(irvec(:,loop_rpt),dp))
      fac=exp(-cmplx_i*rdotk)/real(num_kpts,dp)
      O_r(:,:,:,loop_rpt)=O_r(:,:,:,loop_rpt)+fac*O_k(:,:,:,loop_kpt)
    enddo
  enddo


end subroutine plot_get_Or


!==========================================================!
subroutine plot_get_Or_pro(nrpts,num_kpts,num_wann,kpt_latt,u_matrix,&
    u_matrix_k,irvec,nmodes,O_k,O_r)
  !==========================================================!
  !                                                          !
  !  Calculate un operator in real space and in the WF basis !
  !                                                          !
  !    u_matrix=U(k+q)                                       !
  !                                                          !
  !    u_matrix_k=U(k)                                       !
  !==========================================================!
  use w90_constants, only : dp,cmplx_0,cmplx_i,twopi,cmplx_1
  use utility, only :  antifourier_phase,utility_zgemm_new

  implicit none

  integer :: nrpts,num_kpts,num_wann,nmodes
  integer :: irvec(3,3*num_kpts)
  real(kind=dp) :: kpt_latt(3,num_kpts)
  complex(kind=dp) :: u_matrix(num_wann,num_wann,num_kpts)
  complex(kind=dp) :: u_matrix_k(num_wann,num_wann,num_kpts)

  complex(kind=dp),allocatable :: Fphase(:)

  complex(kind=dp)   :: O_k(num_wann,num_wann,nmodes,num_kpts)
  !complex(kind=dp)   :: Op(num_wann,num_wann,nmodes,num_kpts)
  complex(kind=dp)   :: O_r(num_wann,num_wann,nmodes,nrpts)
  complex(kind=dp)   :: tmp(num_wann,num_wann)
  complex(kind=dp)   :: fac
  real(kind=dp)      :: rdotk
  integer            :: loop_kpt,i,j,m,loop_rpt,counter,mu,n


  !Op=cmplx_0
  O_r=cmplx_0

  ! Rotate operator into the basis of smooth bloch states 
  !          O(k)=U^{dagger}(k).Op(k).U(k)
  do loop_kpt=1,num_kpts
    !call U_transf_op(u_matrix(:,:,loop_kpt), Op(:,:,:,loop_kpt),O_k(:,:,:,loop_kpt),2)

    do i=1,size(O_k(1,1,:,1))
      call utility_zgemm_new(O_k(:,:,i,loop_kpt), u_matrix(:,:,loop_kpt), tmp, 'C', 'N')
      call utility_zgemm_new(tmp, u_matrix_k(:,:,loop_kpt), O_k(:,:,i,loop_kpt), 'C', 'N')
    enddo
  enddo
  allocate(Fphase(num_kpts))
  ! Fourier transform rotated hamiltonian into WF basis
  ! H_ij(k) --> H_ij(R) = (1/N_kpts) sum_k e^{-ikR} H_ij(k)
  do loop_rpt=1,nrpts
    call antifourier_phase(kpt_latt, irvec(:,loop_rpt),num_kpts, Fphase)

    call zgemv('N',num_wann*num_wann*nmodes,num_kpts,cmplx_1,&
      O_k(:,:,:,:), num_wann*num_wann*nmodes,Fphase,1,&
      cmplx_0, O_r(:,:,:,loop_rpt),1)

  enddo
  deallocate(Fphase)

end subroutine plot_get_Or_pro






subroutine plot_get_O_r_R(nrpts,nrpts_q,num_kpts,nq,num_wann,kpt_latt,xq,u_matrix,&
    u_matrix_q,irvec,irvec_q,nmodes,Op,O_r)
  !==========================================================!
  !                                                          !
  !  Calculate un operator in real space and in the WF basis !
  !                                                          !
  !==========================================================!
  use w90_constants, only : dp,cmplx_0,cmplx_i,twopi
  use computing_var, only: diel_term
  use input_param, only: diel
  use dielectric
  implicit none

  integer :: nrpts,num_kpts,num_wann,nmodes,nq,nrpts_q
  integer :: irvec(3,3*num_kpts),irvec_q(3,3*nq)
  real(kind=dp) :: kpt_latt(3,num_kpts),xq(3,nq)
  complex(kind=dp) :: u_matrix(num_wann,num_wann,num_kpts)
  complex(kind=dp) :: u_matrix_q(num_wann,num_wann,num_kpts,nq)


  complex(kind=dp), allocatable   :: O_k(:,:,:,:,:)
  complex(kind=dp)   :: Op(num_wann,num_wann,nmodes,num_kpts,nq)
  complex(kind=dp)   :: O_r(num_wann,num_wann,nmodes,nrpts,nrpts_q)
  complex(kind=dp)   :: fac,facq
  real(kind=dp)      :: rdotk,rdotq
  integer            :: loop_kpt,i,j,m,loop_rpt,loop_rpt_q,mu,n,iqph
  character*3        :: iqph_char   

  allocate(O_k(num_wann,num_wann,nmodes,num_kpts,nq))


  O_k=cmplx_0
  O_r=cmplx_0



  ! Rotate operator into the basis of smooth bloch states 
  !          O(k)=U^{dagger}(k).Op(k).U(k)
  ! 

  do iqph=1,nq
    if (diel) then
      call diel_matr(xq(1,iqph),diel_term)
    endif
    do loop_kpt=1,num_kpts
      do i=1,num_wann
        do j=1,num_wann
          do m=1,num_wann
            do n=1,num_wann
              O_k(i,j,:,loop_kpt,iqph)=O_k(i,j,:,loop_kpt,iqph)+Op(m,n,:,loop_kpt,iqph)* &
                conjg(u_matrix_q(m,i,loop_kpt,iqph))*u_matrix(n,j,loop_kpt)
            enddo
          enddo
        enddo
      enddo
      if (diel) then
        if (loop_kpt.eq.1) then
          write(iqph_char,'(I3)') iqph
          iqph_char=adjustl(iqph_char)
          open(unit=66,file='Ok_matrix'//trim(iqph_char)//'.dat',status='unknown',form='formatted')
          rewind(66)
          do i=1,nmodes
            write(66,*)  O_k(4,4,i,loop_kpt,iqph)
          enddo
          close(66)
        endif

        do i=1,num_wann
          do j=1,nmodes
            O_k(i,i,j,loop_kpt,iqph)=O_k(i,i,j,loop_kpt,iqph)-diel_term(j)
          enddo
        enddo
      endif
    enddo
  enddo


  ! Fourier transform rotated hamiltonian into WF basis
  ! H_ij(q,k) --> H_ij(R,r) = (1/N_kpts n_q) sum_k e^{-ikR} H_ij(k)




  do loop_rpt_q=1,nrpts_q
    do iqph=1,nq
      rdotq=twopi*dot_product(xq(:,iqph),real(irvec_q(:,loop_rpt_q),dp))
      facq=exp(-cmplx_i*rdotq)/real(nq,dp)
      do loop_rpt=1,nrpts
        do loop_kpt=1,num_kpts
          rdotk=twopi*dot_product(kpt_latt(:,loop_kpt),real(irvec(:,loop_rpt),dp))
          fac=exp(-cmplx_i*rdotk)/real(num_kpts,dp)
          O_r(:,:,:,loop_rpt,loop_rpt_q)=O_r(:,:,:,loop_rpt,loop_rpt_q)+fac*facq*O_k(:,:,:,loop_kpt,iqph)
        enddo
      enddo
    enddo
  enddo

  deallocate(O_k)

end subroutine plot_get_O_r_R




subroutine plot_get_O_r_R_pro(nrpts,nrpts_q,num_kpts,nq,num_wann,kpt_latt,xq,u_matrix,&
    u_matrix_q,irvec,irvec_q,nmodes,Op,O_r)
  !==========================================================!
  !                                                          !
  !  Calculate un operator in real space and in the WF basis !
  !                                                          !
  !==========================================================!
  use w90_constants, only : dp,cmplx_0,cmplx_i,twopi
  use parallel_var, only:  idx_q_pp,pe_id
  use io_var, only : io_time
  use io_var, only : stdout
  use computing_var, only: diel_term
  use input_param, only: diel
  use dielectric
  use parallel_var, only: ionode,loop_percentage

  implicit none

  integer :: nrpts,num_kpts,num_wann,nmodes,nq,nrpts_q
  integer :: irvec(3,3*num_kpts),irvec_q(3,3*nq)
  real(kind=dp) :: kpt_latt(3,num_kpts),xq(3,nq)
  complex(kind=dp) :: u_matrix(num_wann,num_wann,num_kpts)
  complex(kind=dp) :: u_matrix_q(num_wann,num_wann,num_kpts,nq)


  complex(kind=dp), allocatable   :: O_k(:,:,:,:,:)
  complex(kind=dp)   :: Op(num_wann,num_wann,nmodes,num_kpts,nq)
  complex(kind=dp)   :: O_r(num_wann,num_wann,nmodes,nrpts,nrpts_q)
  complex(kind=dp)   :: fac,facq
  real(kind=dp)      :: rdotk,rdotq
  integer            :: loop_kpt,i,j,m,loop_rpt,loop_rpt_q,mu,n,iqph,iq
  character*3        :: iqph_char 

  allocate(O_k(num_wann,num_wann,nmodes,num_kpts,nq))


  O_k=cmplx_0
  O_r=cmplx_0



  ! Rotate operator into the basis of smooth bloch states 
  !          O(k)=U^{dagger}(k).Op(k).U(k)
  ! 

  do iq=1,size(idx_q_pp)
    iqph = idx_q_pp(iq)
    if(ionode)&
      call loop_percentage("Rotate q:",iq,size(idx_q_pp))
    if (diel) then
      call diel_matr(xq(1,iqph),diel_term)
    endif
    do loop_kpt=1,num_kpts
      do i=1,num_wann
        do j=1,num_wann
          do m=1,num_wann
            do n=1,num_wann
              O_k(i,j,:,loop_kpt,iq)=O_k(i,j,:,loop_kpt,iq)+Op(m,n,:,loop_kpt,iq)* &
                conjg(u_matrix_q(m,i,loop_kpt,iqph))*u_matrix(n,j,loop_kpt)
            enddo
          enddo
        enddo
      enddo
      if (diel) then
        if (loop_kpt.eq.1) then
          write(iqph_char,'(I3)') iqph
          iqph_char=adjustl(iqph_char)
          open(unit=66,file='Ok_matrix'//trim(iqph_char)//'.dat',status='unknown',form='formatted')
          rewind(66)
          do i=1,nmodes
            write(66,*)  O_k(4,4,i,loop_kpt,iq)
          enddo
          close(66)
        endif

        do i=1,num_wann
          do j=1,nmodes
            O_k(i,i,j,loop_kpt,iq)=O_k(i,i,j,loop_kpt,iq)-diel_term(j)
          enddo
        enddo
      endif
    enddo
  enddo

  ! Fourier transform rotated hamiltonian into WF basis
  ! H_ij(q,k) --> H_ij(R,r) = (1/N_kpts n_q) sum_k e^{-ikR} H_ij(k)


  do iq=1,size(idx_q_pp)
    iqph = idx_q_pp(iq)
    if(ionode)&
      call loop_percentage("Interpolate q:",iq,size(idx_q_pp))
    !print*,pe_id,' - ',iqph,iq,xq(1:3,iqph)
    do loop_rpt_q=1,nrpts_q
      rdotq=twopi*dot_product(xq(:,iqph),real(irvec_q(:,loop_rpt_q),dp))
      facq=exp(-cmplx_i*rdotq)/real(nq,dp)
      do loop_rpt=1,nrpts
        do loop_kpt=1,num_kpts
          rdotk=twopi*dot_product(kpt_latt(:,loop_kpt),real(irvec(:,loop_rpt),dp))
          fac=exp(-cmplx_i*rdotk)/real(num_kpts,dp)
          O_r(:,:,:,loop_rpt,loop_rpt_q)=O_r(:,:,:,loop_rpt,loop_rpt_q)+fac*facq*O_k(:,:,:,loop_kpt,iq)
        enddo
      enddo
    enddo
  enddo
  deallocate(O_k)

end subroutine plot_get_O_r_R_pro







subroutine plot_get_Hamil(num_kpts,num_wann,nrpts,irvec,ndegen,eig_ham_wann,xk_r, &
    u_matrix,ham_r)
  use w90_constants, only : dp,twopi,cmplx_0,cmplx_i

  implicit none
  integer num_wann,nrpts,num_kpts
  integer :: irvec(3,3*num_kpts),ndegen(3*num_kpts)
  real(KIND=DP) :: eig_ham_wann(num_wann,num_kpts),xk_r(3,num_kpts)
  complex(kind=dp) :: ham_r(num_wann,num_wann,nrpts)
  complex(kind=dp) :: u_matrix(num_wann,num_wann,num_kpts)
  ! internal
  integer loop_kpt,i,j,m,loop_rpt
  real(kind=dp) rdotk
  complex(kind=dp) fac
  complex(kind=dp) ham_k(num_wann,num_wann,num_kpts)

  ham_k=cmplx_0
  ham_r=cmplx_0

  do loop_kpt=1,num_kpts
    do j=1,num_wann
      do i=1,j
        do m=1,num_wann
          ham_k(i,j,loop_kpt)=ham_k(i,j,loop_kpt)+eig_ham_wann(m,loop_kpt)* &
            conjg(u_matrix(m,i,loop_kpt))*u_matrix(m,j,loop_kpt)
        enddo
        if(i.lt.j) ham_k(j,i,loop_kpt)=conjg(ham_k(i,j,loop_kpt))
      enddo
    enddo
  enddo


  ! Fourier transform rotated hamiltonian into WF basis
  ! H_ij(k) --> H_ij(R) = (1/N_kpts) sum_k e^{-ikR} H_ij(k)



  do loop_rpt=1,nrpts
    do loop_kpt=1,num_kpts
      rdotk=twopi*dot_product(xk_r(:,loop_kpt),real(irvec(:,loop_rpt),dp))
      fac=exp(-cmplx_i*rdotk)/real(num_kpts,dp)
      ham_r(:,:,loop_rpt)=ham_r(:,:,loop_rpt)+fac*ham_k(:,:,loop_kpt) !h_r
    enddo
  enddo


end subroutine plot_get_Hamil

subroutine interpolate_bands(nrpts,ndegen,num_wann,xk_int,irvec,eig_int,ham_r)

  !===============================================================================
  !             Interpolate band structure or in general bands
  !===============================================================================
  use ftransf_module
  use input_param, only : use_ws_distance
  use w90_constants, only : dp,twopi,cmplx_0,cmplx_i
  implicit none
  integer :: nrpts,num_wann,num_kpts
  integer :: irvec(3,*),ndegen(*)

  real(KIND=DP) :: xk_int(3)


  integer i,j,loop_rpt
  integer            :: INFO,ifail,nfound,loop_kpt,m
  integer            :: iwork(5*num_wann)
  real(kind=dp) :: eig_int(num_wann)
  complex(kind=dp) :: U_int(num_wann,num_wann)
  real(kind=dp) rdotk
  real(kind=dp)      :: rwork(7*num_wann)
  complex(kind=dp)   :: cwork(2*num_wann)
  complex(kind=dp) :: ham_r(num_wann,num_wann,nrpts)
  complex(kind=dp) :: ham_kprm(num_wann,num_wann),ham_pack((num_wann*(num_wann+1))/2)
  complex(kind=dp) :: fac


  eig_int=0.d0
  U_int=(0.d0,0.d0)
  ham_kprm=(0.d0,0.d0)

  if (use_ws_distance) then
  call Ftransf_H_ws_no_paral(xk_int, irvec, ndegen,nrpts,ham_r,ham_kprm)
  else
  do loop_rpt=1,nrpts
    rdotk=twopi*real( xk_int(1)*irvec(1,loop_rpt)+ &
      xk_int(2)*irvec(2,loop_rpt) + xk_int(3)* irvec(3,loop_rpt) ,dp)
    fac=exp(cmplx_i*rdotk)/real(ndegen(loop_rpt),dp)
    ham_kprm=ham_kprm+fac*ham_r(:,:,loop_rpt)
  end do

  !do loop_rpt=1,nrpts
  !  ham_kprm=ham_kprm+Fphase(loop_rpt)*ham_r(:,:,loop_rpt)
  !end do
 end if


  ham_pack=(0.d0,0.d0)
  ! Diagonalise H_k (->basis of eigenstates)
  do j=1,num_wann
    do i=1,j
      ham_pack(i+((j-1)*j)/2)=ham_kprm(i,j)
    enddo
  enddo

  !  call zhpev('N','U',num_wann,ham_pack, eig_int, U_int, num_wann, &
  !     cwork, rwork,info)   
  call ZHPEVX('N','A','U',num_wann,ham_pack,0.d0,0.d0,0,0,-1.0d0, &
    nfound,eig_int,U_int,num_wann,cwork,rwork,iwork,ifail,info)
  if(info < 0) then
    write(6,'(a,i3,a)') 'THE ',-info, ' ARGUMENT OF ZHPEVX HAD AN ILLEGAL VALUE'
    stop
  endif
  if(info > 0) then
    write(6,'(i3,a)') info,' EIGENVALUE FAILED TO CONVERGE'
    stop
  endif


end subroutine interpolate_bands

!=================================

subroutine get_U_int_tab(tab_exp,nrpts,num_kpts,ndegen,num_wann,xk_int,irvec,U_int,eig_int,ham_r)

  !===============================================================================
  !             Calculate the U_int matrices that diagonalize the Hamiltonian 
  !===============================================================================

  use w90_constants, only : dp,twopi,cmplx_0,cmplx_i
  implicit none
  integer :: nrpts,num_wann,num_kpts
  integer :: irvec(3,3*num_kpts),ndegen(3*num_kpts)

  real(KIND=DP) :: xk_int(3)
  complex(kind=dp) :: tab_exp(nrpts)


  integer i,j,loop_rpt
  integer            :: INFO,ifail,nfound,loop_kpt,m
  integer            :: iwork(5*num_wann)
  real(kind=dp) :: eig_int(num_wann)
  complex(kind=dp) :: U_int(num_wann,num_wann)
  real(kind=dp) rdotk
  real(kind=dp)      :: rwork(7*num_wann)
  complex(kind=dp)   :: cwork(2*num_wann)
  complex(kind=dp) :: ham_r(num_wann,num_wann,nrpts)
  complex(kind=dp) :: ham_kprm(num_wann,num_wann),ham_pack((num_wann*(num_wann+1))/2)
  complex(kind=dp) :: fac


  eig_int=0.d0
  U_int=(0.d0,0.d0)
  ham_kprm=(0.d0,0.d0)


  !  do loop_rpt=1,nrpts
  !     rdotk=twopi*real( xk_int(1)*irvec(1,loop_rpt)+ &
  !          xk_int(2)*irvec(2,loop_rpt) + xk_int(3)* irvec(3,loop_rpt) ,dp)
  !     fac=exp(cmplx_i*rdotk)/real(ndegen(loop_rpt),dp)
  !     ham_kprm=ham_kprm+fac*ham_r(:,:,loop_rpt)
  !  end do

  do loop_rpt=1,nrpts
    ham_kprm=ham_kprm+ham_r(:,:,loop_rpt)*tab_exp(loop_rpt)
  end do


  ham_pack=(0.d0,0.d0)
  ! Diagonalise H_k (->basis of eigenstates)
  do j=1,num_wann
    do i=1,j
      ham_pack(i+((j-1)*j)/2)=ham_kprm(i,j)
    enddo
  enddo

  call zhpev('V','U',num_wann,ham_pack, eig_int, U_int, num_wann, &
    cwork, rwork,info) 
  !  call ZHPEVX('V','A','U',num_wann,ham_pack,0.d0,0.d0,0,0,-1.0d0, &
  !       nfound,eig_int,U_int,num_wann,cwork,rwork,iwork,ifail,info)
  if(info < 0) then
    write(6,'(a,i3,a)') 'THE ',-info, ' ARGUMENT OF ZHPEVX HAD AN ILLEGAL VALUE'
    stop
  endif
  if(info > 0) then
    write(6,'(i3,a)') info,' EIGENVECTORS FAILED TO CONVERGE'
    stop
  endif


end subroutine get_U_int_tab


subroutine get_U_int(nrpts,num_kpts,ndegen,num_wann,xk_int,irvec,U_int,eig_int,ham_r)

  !===============================================================================
  !             Calculate the U_int matrices that diagonalize the Hamiltonian 
  !===============================================================================
  use ftransf_module
  use input_param, only : use_ws_distance
  use w90_constants, only : dp,twopi,cmplx_0,cmplx_1,cmplx_i
  implicit none
  integer :: nrpts,num_wann,num_kpts
  integer :: irvec(3,3*num_kpts),ndegen(3*num_kpts)

  real(KIND=DP) :: xk_int(3)

  integer i,j,loop_rpt
  integer            :: INFO,ifail,nfound,loop_kpt,m
  integer            :: iwork(5*num_wann)
  real(kind=dp) :: eig_int(num_wann)
  complex(kind=dp) :: U_int(num_wann,num_wann)
  real(kind=dp) rdotk
  real(kind=dp)      :: rwork(7*num_wann)
  complex(kind=dp)   :: cwork(2*num_wann)
  complex(kind=dp) :: ham_r(num_wann,num_wann,nrpts)
  complex(kind=dp) :: ham_kprm(num_wann,num_wann),ham_pack((num_wann*(num_wann+1))/2)
  complex(kind=dp) :: fac

 ! complex(kind=dp),allocatable :: Fphase(:)

 ! allocate(Fphase(nrpts))

  eig_int=0.d0
  U_int=(0.d0,0.d0)
  ham_kprm=(0.d0,0.d0)
  if (use_ws_distance) then
  call Ftransf_H_ws_no_paral(xk_int, irvec, ndegen,nrpts,ham_r,ham_kprm)
  else
  do loop_rpt=1,nrpts
    rdotk=twopi*real( xk_int(1)*irvec(1,loop_rpt)+ &
      xk_int(2)*irvec(2,loop_rpt) + xk_int(3)* irvec(3,loop_rpt) ,dp)
    fac=exp(cmplx_i*rdotk)/real(ndegen(loop_rpt),dp)
    ham_kprm=ham_kprm+fac*ham_r(:,:,loop_rpt)
  end do

  !do loop_rpt=1,nrpts
  !  ham_kprm=ham_kprm+Fphase(loop_rpt)*ham_r(:,:,loop_rpt)
  !end do
 end if

 ! deallocate(Fphase)

  ham_pack=(0.d0,0.d0)
  do j=1,num_wann
    do i=1,j
      ham_pack(i+((j-1)*j)/2)=ham_kprm(i,j)
    enddo
  enddo

  call zhpev('V','U',num_wann,ham_pack, eig_int, U_int, num_wann, &
    cwork, rwork,info) 

  if(info < 0) then
    write(6,'(a,i3,a)') 'THE ',-info, ' ARGUMENT OF ZHPEVX HAD AN ILLEGAL VALUE'
    stop
  endif
  if(info > 0) then
    write(6,'(i3,a)') info,' EIGENVECTORS FAILED TO CONVERGE'
    stop
  endif


end subroutine get_U_int

!=========================================================== 
subroutine interp_on_k(k, k_int, irvec, ndegen, num_wann,nmodes, &
    xq,ham_r ,nrpts,g_int,gw_R,num_kpts, &
    eig_int,eig_int_q)
  !=====================================================       


  use w90_constants, only : dp,cmplx_0,cmplx_i,twopi,ryd2ev,cmplx_1
  use cpu_timing, only : time_fft_r2k_int, time_get_Uint, time_UgU
  use io_var, only : io_time
  implicit none
  integer :: nrpts,num_wann,nmodes,k,ir,num_kpts
  integer :: irvec(3,3*num_kpts),ndegen(3*num_kpts),iounit,ialpha,nu
  real(kind=dp) :: kpt_latt(3,3),arg,xkq_int(3),k_int(3),xq(3)


  complex(kind=dp) :: ham_r(num_wann,num_wann,nrpts)
  complex(kind=dp) :: gw_R(num_wann,num_wann,nmodes,nrpts)

  complex(kind=dp)  :: gw_k(num_wann,num_wann,nmodes)
  real(kind=dp)     :: eig_int(num_wann),eig_int_q(num_wann)
  complex(kind=dp)  :: U_int(num_wann,num_wann),U_int_q(num_wann,num_wann)
  complex(kind=dp)  :: g_int(num_wann,num_wann,nmodes)
  complex(kind=dp)  :: fac

  real(kind=dp)     :: rdotk
  integer           :: loop_kpt,i,j,m,loop_rpt,counter,mu,n

  complex(kind=dp),allocatable :: Fphase(:)

  allocate(Fphase(nrpts))

  time_fft_r2k_int(1)=io_time()

  !
  !VERY IMPORTANT, WRITING THIS LOOP WITH DGEMV
  !ALLOWS SPEED UP OF A FACTOR OF TWO!
  !

  gw_k=(0.d0,0.d0)
  DO ir = 1, nrpts
    arg = twopi*DOT_PRODUCT( k_int(:), real(irvec(:,ir)) )
    Fphase(ir)=CMPLX( COS(arg), SIN(arg), dp )/real(ndegen(ir),dp)
  enddo

  !call fourier_phase_ws(k_int, irvec, ndegen,nrpts,Fphase)


  call zgemv('N',num_wann*num_wann*nmodes,nrpts,cmplx_1,gw_R(1,1,1,1),&
    num_wann*num_wann*nmodes,Fphase,1,cmplx_0, gw_k,1)

  deallocate(Fphase)


  !  gw_k=(0.d0,0.d0)
  !  DO ir = 1, nrpts
  !     arg = twopi*DOT_PRODUCT( k_int(:), real(irvec(:,ir)) )
  !     fac=CMPLX( COS(arg), SIN(arg), dp )/real(ndegen(ir),dp)
  !     do i=1,num_wann
  !        do j=1,num_wann
  !           gw_k(i,j,:)=gw_k(i,j,:)+fac*gw_R(i,j,:,ir)
  !        enddo
  !     enddo
  !  enddo


  time_fft_r2k_int(2)=time_fft_r2k_int(2)+io_time()-time_fft_r2k_int(1)


  ! change the basis for each k

  xkq_int(:)=k_int(:)+xq(:)


  time_get_Uint(1)=io_time()

  call get_U_int(nrpts,num_kpts,ndegen,num_wann,xkq_int,irvec,U_int_q,eig_int_q,ham_r)
  call get_U_int(nrpts,num_kpts,ndegen,num_wann,k_int(:),irvec,U_int,eig_int,ham_r)
  time_get_Uint(2)=time_get_Uint(2)+io_time()-time_get_Uint(1)


  time_UgU(1)=io_time()

  g_int=(0.d0,0.d0)

  do j=1,num_wann
    do i=1,num_wann
      do m=1,num_wann
        do n=1,num_wann
          g_int(i,j,:)=g_int(i,j,:)+gw_k(m,n,:)* &
            conjg(U_int_q(m,i))*U_int(n,j)
        enddo
      enddo
    enddo
  enddo



  time_UgU(2)=time_UgU(2)+io_time()-time_UgU(1)




end subroutine interp_on_k

!=========================================================== 
subroutine interp_on_q(xq_int, irvec_q, ndegen_q, &
    num_wann,nmodes, nrpts,nrpts_q , g_int_q, gw_R, nq, &
    eig_int_q)
  !=====================================================       

  use ftransf_module
  use w90_constants, only : dp,cmplx_0,cmplx_i,twopi,ryd2ev,cmplx_1
  use cpu_timing, only : time_fft_r2k_int, time_get_Uint, time_UgU
  use io_var, only : io_time
  use computing_var, only: diel_term,g_flag,w_interp
  use input_param, only: diel,sigma_max,calculation,wan_start,wan_end,use_ws_distance_elph
  use dielectric
  implicit none
  integer :: nrpts,nrpts_q,num_wann,nmodes,k,ir,nq
  integer :: irvec_q(3,3*nq),ndegen_q(3*nq)
  integer :: iounit,ialpha,nu
  real(kind=dp) :: kpt_latt(3,3),arg,xkq_int(3),k_int(3),xq_int(3)

  complex(kind=dp) :: gw_R(num_wann,num_wann,nmodes,nrpts,nrpts_q)

  real(kind=dp)     :: eig_int_q(num_wann)
  complex(kind=dp)  :: g_int_q(num_wann,num_wann,nmodes,nrpts)
  complex(kind=dp)  :: fac,facq,facall

  real(kind=dp)     :: rdotk
  integer           :: loop_kpt,i,j,m,loop_rpt,counter,mu,n,irq
  complex(kind=dp),allocatable :: Fphaseq(:)

  allocate(Fphaseq(nrpts_q))

#ifdef TIMING
  time_fft_r2k_int(1)=io_time()
#endif

  do irq=1,nrpts_q
    arg = twopi*DOT_PRODUCT( xq_int(:), real(irvec_q(:,irq)) )
    Fphaseq(irq)=CMPLX( COS(arg), SIN(arg), dp )/real(ndegen_q(irq),dp)
  enddo
  !g_int_q=(0.d0,0.d0)


  ! This loop below shoould be replaced by a dgemm.


  call zgemv('N',num_wann*num_wann*nmodes*nrpts,nrpts_q,cmplx_1,&
    gw_R(1,1,1,1,1), num_wann*num_wann*nmodes*nrpts,Fphaseq,1,&
    cmplx_0, g_int_q,1)



  deallocate(Fphaseq)

#ifdef TIMING
  time_fft_r2k_int(2)=time_fft_r2k_int(2)+io_time()-time_fft_r2k_int(1)
#endif

end subroutine interp_on_q
!=========================================================== 
subroutine interp_on_k_after_q(k_int, irvec, xq_int, irvec_q, ndegen, ndegen_q, &
    num_wann,nmodes, ham_r ,nrpts, nrpts_q , g_int, g_int_q, gw_R, num_kpts, nq, &
    eig_int,eig_int_q)
  !=====================================================       

  use ftransf_module
  use w90_constants, only : dp,cmplx_0,cmplx_i,twopi,ryd2ev,cmplx_1
  use cpu_timing, only : time_fft_r2k_int, time_get_Uint, time_UgU
  use io_var, only : io_time
  use computing_var, only: diel_term,g_flag,w_interp
  use input_param, only: diel,sigma_max,calculation,wan_start,wan_end,use_ws_distance_elph
  use dielectric
  implicit none
  integer :: nrpts,nrpts_q,num_wann,nmodes,k,ir,num_kpts,nq
  integer :: irvec(3,3*num_kpts),irvec_q(3,3*nq),ndegen(3*num_kpts),ndegen_q(3*nq)
  integer :: iounit,ialpha,nu
  real(kind=dp) :: kpt_latt(3,3),arg,xkq_int(3),k_int(3),xq_int(3)

  complex(kind=dp) :: ham_r(num_wann,num_wann,nrpts)
  complex(kind=dp) :: g_int_q(num_wann,num_wann,nmodes,nrpts)
  complex(kind=dp) :: gw_R(num_wann,num_wann,nmodes,nrpts,nrpts_q)

  complex(kind=dp)  :: gw_kq(num_wann,num_wann,nmodes)
  real(kind=dp)     :: eig_int(num_wann),eig_int_q(num_wann)
  complex(kind=dp)  :: U_int(num_wann,num_wann),U_int_q(num_wann,num_wann)
  complex(kind=dp)  :: g_int(num_wann,num_wann,nmodes)
  complex(kind=dp)  :: fac,facq,facall

  real(kind=dp)     :: rdotk
  integer           :: loop_kpt,i,j,m,loop_rpt,counter,mu,n,irq
  complex(kind=dp),allocatable :: Fphase(:)
  complex(kind=dp),allocatable :: g_scra(:,:,:,:)

  allocate(Fphase(nrpts))

#ifdef TIMING
  time_fft_r2k_int(1)=io_time()
#endif

  DO ir = 1, nrpts
    arg = twopi*DOT_PRODUCT( k_int(:), real(irvec(:,ir)) )
    Fphase(ir)=CMPLX( COS(arg), SIN(arg), dp )/real(ndegen(ir),dp)
  enddo
  xkq_int(:)=k_int(:)+xq_int(:)


#ifdef TIMING
  time_get_Uint(1)=io_time()
#endif
  call get_U_int(nrpts,num_kpts,ndegen,num_wann,xkq_int,irvec,U_int_q,eig_int_q,ham_r)
  call get_U_int(nrpts,num_kpts,ndegen,num_wann,k_int(:),irvec,U_int,eig_int,ham_r)
#ifdef TIMING
  time_get_Uint(2)=time_get_Uint(2)+io_time()-time_get_Uint(1)
#endif

#ifdef TIMING
  time_UgU(1)=io_time()
#endif
  g_int=(0.d0,0.d0)

  gw_kq=(0.d0,0.d0)

  ! This loop below shoould be replaced by a dgemm.


 if (use_ws_distance_elph) then
  call Ftransf_ws_no_paral_r_R(k_int,xq_int,irvec,irvec_q,ndegen,ndegen_q,nrpts,nrpts_q,nmodes,nq,gw_R,gw_kq)
else
  call zgemv('N',num_wann*num_wann*nmodes,nrpts,cmplx_1,&
    g_int_q(1,1,1,1), num_wann*num_wann*nmodes,Fphase,1,&
    cmplx_0, gw_kq,1)
end if


  deallocate(Fphase)

#ifdef TIMING
  time_fft_r2k_int(2)=time_fft_r2k_int(2)+io_time()-time_fft_r2k_int(1)
#endif

  if (diel) then
    do i=1,num_wann
      do j=1,nmodes
        !!    gw_kq(i,i,j)=diel_term(j)
        !write(6,*) 'gw_kq=',i,j,gw_kq(i,i,j),diel_term(j)
        gw_kq(i,i,j)=gw_kq(i,i,j)+diel_term(j)
      enddo
    enddo
  endif

  ! change the basis for each k

  do j=1,num_wann
    do i=1,num_wann
      do m=1,num_wann
        do n=1,num_wann
          g_int(i,j,:)=g_int(i,j,:)+gw_kq(m,n,:)* &
            conjg(U_int_q(m,i))*U_int(n,j)
          ! write(6,*)'g_int: ', g_int(i,j,:)
        enddo
      enddo
    enddo
  enddo

#ifdef TIMING
  time_UgU(2)=time_UgU(2)+io_time()-time_UgU(1)
#endif



end subroutine interp_on_k_after_q

!=========================================================== 
subroutine interp_on_k_and_q(k_int, irvec, xq_int, irvec_q, ndegen, ndegen_q, &
    num_wann,nmodes, ham_r ,nrpts, nrpts_q , g_int, gw_R, num_kpts, nq, &
    eig_int,eig_int_q)
  !=====================================================       

  use ftransf_module
  use w90_constants, only : dp,cmplx_0,cmplx_i,twopi,ryd2ev,cmplx_1
  use cpu_timing, only : time_fft_r2k_int, time_get_Uint, time_UgU
  use io_var, only : io_time
  use computing_var, only: diel_term,g_flag,w_interp
  use input_param, only: diel,sigma_max,calculation,wan_start,wan_end,use_ws_distance_elph
  use dielectric
  implicit none
  integer :: nrpts,nrpts_q,num_wann,nmodes,k,ir,num_kpts,nq
  integer :: irvec(3,3*num_kpts),irvec_q(3,3*nq),ndegen(3*num_kpts),ndegen_q(3*nq)
  integer :: iounit,ialpha,nu
  real(kind=dp) :: kpt_latt(3,3),arg,xkq_int(3),k_int(3),xq_int(3)

  complex(kind=dp) :: ham_r(num_wann,num_wann,nrpts)
  complex(kind=dp) :: gw_R(num_wann,num_wann,nmodes,nrpts,nrpts_q)

  complex(kind=dp)  :: gw_kq(num_wann,num_wann,nmodes)
  real(kind=dp)     :: eig_int(num_wann),eig_int_q(num_wann)
  complex(kind=dp)  :: U_int(num_wann,num_wann),U_int_q(num_wann,num_wann)
  complex(kind=dp)  :: g_int(num_wann,num_wann,nmodes)
  complex(kind=dp)  :: fac,facq,facall

  real(kind=dp)     :: rdotk
  integer           :: loop_kpt,i,j,m,loop_rpt,counter,mu,n,irq
  complex(kind=dp),allocatable :: Fphase(:),Fphaseq(:)
  complex(kind=dp),allocatable :: g_scra(:,:,:,:)

  allocate(Fphase(nrpts),Fphaseq(nrpts_q))

#ifdef TIMING
  time_fft_r2k_int(1)=io_time()
#endif

  do irq=1,nrpts_q
    arg = twopi*DOT_PRODUCT( xq_int(:), real(irvec_q(:,irq)) )
    Fphaseq(irq)=CMPLX( COS(arg), SIN(arg), dp )/real(ndegen_q(irq),dp)
  enddo

  DO ir = 1, nrpts
    arg = twopi*DOT_PRODUCT( k_int(:), real(irvec(:,ir)) )
    Fphase(ir)=CMPLX( COS(arg), SIN(arg), dp )/real(ndegen(ir),dp)
  enddo

  !call fourier_phase_ws(xq_int, irvec_q, ndegen_q,nrpts_q,Fphaseq)

  !call fourier_phase_ws(k_int, irvec, ndegen,nrpts,Fphase)

  xkq_int(:)=k_int(:)+xq_int(:)


#ifdef TIMING
  time_get_Uint(1)=io_time()
#endif
  call get_U_int(nrpts,num_kpts,ndegen,num_wann,xkq_int,irvec,U_int_q,eig_int_q,ham_r)
  call get_U_int(nrpts,num_kpts,ndegen,num_wann,k_int(:),irvec,U_int,eig_int,ham_r)
#ifdef TIMING
  time_get_Uint(2)=time_get_Uint(2)+io_time()-time_get_Uint(1)
#endif

#ifdef TIMING
  time_UgU(1)=io_time()
#endif
  g_int=(0.d0,0.d0)

  gw_kq=(0.d0,0.d0)

  ! This loop below shoould be replaced by a dgemm.

 if (use_ws_distance_elph) then
  call Ftransf_ws_no_paral_r_R(k_int,xq_int,irvec,irvec_q,ndegen,ndegen_q,nrpts,nrpts_q,nmodes,nq,gw_R,gw_kq)
else
  allocate(g_scra(num_wann,num_wann,nmodes,nrpts))

  call zgemv('N',num_wann*num_wann*nmodes*nrpts,nrpts_q,cmplx_1,&
    gw_R(1,1,1,1,1), num_wann*num_wann*nmodes*nrpts,Fphaseq,1,&
    cmplx_0, g_scra,1)

  call zgemv('N',num_wann*num_wann*nmodes,nrpts,cmplx_1,&
    g_scra(1,1,1,1), num_wann*num_wann*nmodes,Fphase,1,&
    cmplx_0, gw_kq,1)
  deallocate(g_scra)
end if



  deallocate(Fphase,Fphaseq)

#ifdef TIMING
  time_fft_r2k_int(2)=time_fft_r2k_int(2)+io_time()-time_fft_r2k_int(1)
#endif

  if (diel) then
    do i=1,num_wann
      do j=1,nmodes
        !!    gw_kq(i,i,j)=diel_term(j)
        !write(6,*) 'gw_kq=',i,j,gw_kq(i,i,j),diel_term(j)
        gw_kq(i,i,j)=gw_kq(i,i,j)+diel_term(j)
      enddo
    enddo
  endif

  ! change the basis for each k

  do j=1,num_wann
    do i=1,num_wann
      do m=1,num_wann
        do n=1,num_wann
          g_int(i,j,:)=g_int(i,j,:)+gw_kq(m,n,:)* &
            conjg(U_int_q(m,i))*U_int(n,j)
          ! write(6,*)'g_int: ', g_int(i,j,:)
        enddo
      enddo
    enddo
  enddo

#ifdef TIMING
  time_UgU(2)=time_UgU(2)+io_time()-time_UgU(1)
#endif



end subroutine interp_on_k_and_q

!=========================================================== 
subroutine interp_on_k_before_q(k_int, irvec, ndegen, &
  num_wann,nmodes, nrpts, nrpts_q , g_int_k, gw_R, num_kpts)
!=====================================================       

  use ftransf_module
  use w90_constants, only : dp,cmplx_0,twopi,cmplx_1
  use cpu_timing, only : time_fft_r2k_int
  use io_var, only : io_time
  implicit none
  integer :: i,j,mu, irq
  integer :: nrpts,nrpts_q,num_wann,nmodes,ir,num_kpts
  integer :: irvec(3,3*num_kpts),ndegen(3*num_kpts)
  real(kind=dp) :: arg,k_int(3)

  complex(kind=dp) :: gw_R(num_wann,num_wann,nmodes,nrpts_q,nrpts)

  complex(kind=dp),allocatable :: Fphase(:)
  complex(kind=dp),intent(out):: g_int_k(num_wann,num_wann,nmodes,nrpts_q)

  allocate(Fphase(nrpts))

#ifdef TIMING
  time_fft_r2k_int(1)=io_time()
#endif

  DO ir = 1, nrpts
    arg = twopi*DOT_PRODUCT( k_int(:), real(irvec(:,ir)) )
    Fphase(ir)=CMPLX( COS(arg), SIN(arg), dp )/real(ndegen(ir),dp)
  enddo


  ! This loop below shoould be replaced by a dgemm.

  call zgemv('N',num_wann*num_wann*nmodes*nrpts_q,nrpts,cmplx_1,&
    gw_R(1,1,1,1,1), num_wann*num_wann*nmodes*nrpts_q,Fphase,1,&
    cmplx_0, g_int_k,1)



  deallocate(Fphase)

#ifdef TIMING
  time_fft_r2k_int(2)=time_fft_r2k_int(2)+io_time()-time_fft_r2k_int(1)
#endif


end subroutine interp_on_k_before_q

!=========================================================== 
subroutine interp_on_q_after_k(k_int, irvec, xq_int, irvec_q, ndegen, ndegen_q, &
  num_wann,nmodes, ham_r ,nrpts, nrpts_q , g_int, g_int_k, gw_R, num_kpts, nq, &
  eig_int,eig_int_q)
!=====================================================       

use ftransf_module
use w90_constants, only : dp,cmplx_0,cmplx_i,twopi,ryd2ev,cmplx_1
use cpu_timing, only : time_fft_r2k_int, time_get_Uint, time_UgU
use io_var, only : io_time
use computing_var, only: diel_term,g_flag,w_interp
use input_param, only: diel,sigma_max,calculation,wan_start,wan_end,use_ws_distance_elph
use dielectric
implicit none
integer :: nrpts,nrpts_q,num_wann,nmodes,k,ir,num_kpts,nq
integer :: irvec(3,3*num_kpts),irvec_q(3,3*nq),ndegen(3*num_kpts),ndegen_q(3*nq)
integer :: iounit,ialpha,nu
real(kind=dp) :: kpt_latt(3,3),arg,xkq_int(3),k_int(3),xq_int(3)

complex(kind=dp) :: ham_r(num_wann,num_wann,nrpts)
complex(kind=dp) :: gw_R(num_wann,num_wann,nmodes,nrpts,nrpts_q)

complex(kind=dp)  :: gw_kq(num_wann,num_wann,nmodes)
real(kind=dp)     :: eig_int(num_wann),eig_int_q(num_wann)
complex(kind=dp)  :: U_int(num_wann,num_wann),U_int_q(num_wann,num_wann)
complex(kind=dp)  :: g_int(num_wann,num_wann,nmodes)
complex(kind=dp)  :: fac,facq,facall

real(kind=dp)     :: rdotk
integer           :: loop_kpt,i,j,m,loop_rpt,counter,mu,n,irq
complex(kind=dp),allocatable :: Fphase(:),Fphaseq(:)
complex(kind=dp) :: g_int_k(num_wann,num_wann,nmodes,nrpts_q)

allocate(Fphaseq(nrpts_q))

#ifdef TIMING
time_fft_r2k_int(1)=io_time()
#endif

do irq=1,nrpts_q
  arg = twopi*DOT_PRODUCT( xq_int(:), real(irvec_q(:,irq)) )
  Fphaseq(irq)=CMPLX( COS(arg), SIN(arg), dp )/real(ndegen_q(irq),dp)
enddo

!call fourier_phase_ws(xq_int, irvec_q, ndegen_q,nrpts_q,Fphaseq)

!call fourier_phase_ws(k_int, irvec, ndegen,nrpts,Fphase)

xkq_int(:)=k_int(:)+xq_int(:)


#ifdef TIMING
time_get_Uint(1)=io_time()
#endif
call get_U_int(nrpts,num_kpts,ndegen,num_wann,xkq_int,irvec,U_int_q,eig_int_q,ham_r)
call get_U_int(nrpts,num_kpts,ndegen,num_wann,k_int(:),irvec,U_int,eig_int,ham_r)
#ifdef TIMING
time_get_Uint(2)=time_get_Uint(2)+io_time()-time_get_Uint(1)
#endif

#ifdef TIMING
time_UgU(1)=io_time()
#endif
g_int=(0.d0,0.d0)

gw_kq=(0.d0,0.d0)

! This loop below shoould be replaced by a dgemm.
if (use_ws_distance_elph) then
  call Ftransf_ws_no_paral_r_R(k_int,xq_int,irvec,irvec_q,ndegen,ndegen_q,nrpts,nrpts_q,nmodes,nq,gw_R,gw_kq)
else
  call zgemv('N',num_wann*num_wann*nmodes,nrpts_q,cmplx_1,&
    g_int_k(1,1,1,1), num_wann*num_wann*nmodes,Fphaseq,1,&
    cmplx_0, gw_kq,1)
end if



deallocate(Fphaseq)

#ifdef TIMING
time_fft_r2k_int(2)=time_fft_r2k_int(2)+io_time()-time_fft_r2k_int(1)
#endif

if (diel) then
  do i=1,num_wann
    do j=1,nmodes
      !!    gw_kq(i,i,j)=diel_term(j)
      !write(6,*) 'gw_kq=',i,j,gw_kq(i,i,j),diel_term(j)
      gw_kq(i,i,j)=gw_kq(i,i,j)+diel_term(j)
    enddo
  enddo
endif
! ------------------------------------------------------------------------- !
!               CHECK DEGENERACY ERROR IN SPLINE                            !
! ------------------------------------------------------------------------- !
!do i=1,num_wann
!do j=1,num_wann
!do m=1,nmodes
! write(15,*) i,j,m,k_int, real(gw_kq(i,j,m)),imag(gw_kq(i,j,m))
!end do
!end do
!end do

! change the basis for each k

do j=1,num_wann
  do i=1,num_wann
    do m=1,num_wann
      do n=1,num_wann
        g_int(i,j,:)=g_int(i,j,:)+gw_kq(m,n,:)* &
          conjg(U_int_q(m,i))*U_int(n,j)
        ! write(6,*)'g_int: ', g_int(i,j,:)
      enddo
    enddo
  enddo
enddo

#ifdef TIMING
time_UgU(2)=time_UgU(2)+io_time()-time_UgU(1)
#endif



end subroutine interp_on_q_after_k



!=========================================================== 
subroutine interp_on_k_and_q_imel(k_int, irvec, xq_int, irvec_q, ndegen, ndegen_q, &
    num_wann,nmodes, ham_r ,nrpts, nrpts_q , g_int, gw_R, num_kpts, nq, &
    eig_int,eig_int_q,omega_ph)
  !=====================================================       


  use w90_constants, only : dp,cmplx_0,cmplx_i,twopi,ryd2ev,cmplx_1
  use cpu_timing, only : time_fft_r2k_int, time_get_Uint, time_UgU
  use io_var, only : io_time
  use computing_var, only: diel_term,g_flag,w_interp
  use input_param, only: diel,sigma_max,calculation,wan_start,wan_end,wan_lt,use_ws_distance_elph,fdos_only
  use dielectric
  use ftransf_module
  implicit none
  integer :: nrpts,nrpts_q,num_wann,nmodes,k,ir,num_kpts,nq
  integer :: irvec(3,3*num_kpts),irvec_q(3,3*nq),ndegen(3*num_kpts),ndegen_q(3*nq)
  integer :: iounit,ialpha,nu
  real(kind=dp) :: kpt_latt(3,3),arg,xkq_int(3),k_int(3),xq_int(3),e01,e1

  complex(kind=dp) :: ham_r(num_wann,num_wann,nrpts)
  complex(kind=dp) :: gw_R(num_wann,num_wann,nmodes,nrpts,nrpts_q)

  complex(kind=dp)  :: gw_kq(num_wann,num_wann,nmodes)
  real(kind=dp)  :: eig_int(num_wann),eig_int_q(num_wann),omega_ph(nmodes)
  complex(kind=dp)  :: U_int(num_wann,num_wann),U_int_q(num_wann,num_wann)
  complex(kind=dp)  :: g_int(num_wann,num_wann,nmodes)
  complex(kind=dp)  :: fac,facq,facall

  real(kind=dp)     :: rdotk
  integer           :: loop_kpt,i,j,m,loop_rpt,counter,mu,n,irq
  complex(kind=dp),allocatable :: Fphase(:),Fphaseq(:)
  complex(kind=dp),allocatable :: g_scra(:,:,:,:)

  allocate(Fphase(nrpts),Fphaseq(nrpts_q))

#ifdef TIMING
  time_fft_r2k_int(1)=io_time()
#endif


  do irq=1,nrpts_q
    arg = twopi*DOT_PRODUCT( xq_int(:), real(irvec_q(:,irq)) )
    Fphaseq(irq)=CMPLX( COS(arg), SIN(arg), dp )/real(ndegen_q(irq),dp)
  enddo

  DO ir = 1, nrpts
    arg = twopi*DOT_PRODUCT( k_int(:), real(irvec(:,ir)) )
    Fphase(ir)=CMPLX( COS(arg), SIN(arg), dp )/real(ndegen(ir),dp)
  enddo

!  call fourier_phase_ws(xq_int, irvec_q, ndegen_q,nrpts_q,Fphaseq)

!  call fourier_phase_ws(k_int, irvec, ndegen,nrpts,Fphase)


  xkq_int(:)=k_int(:)+xq_int(:)

#ifdef TIMING
  time_get_Uint(1)=io_time()
#endif
  call get_U_int(nrpts,num_kpts,ndegen,num_wann,xkq_int,irvec,U_int_q,eig_int_q,ham_r)
  call get_U_int(nrpts,num_kpts,ndegen,num_wann,k_int(:),irvec,U_int,eig_int,ham_r)
#ifdef TIMING
  time_get_Uint(2)=time_get_Uint(2)+io_time()-time_get_Uint(1)
#endif

#ifdef TIMING
  time_UgU(1)=io_time()
#endif
  g_int=(0.d0,0.d0)
    if (fdos_only) return    
    g_flag=.false.
    e01=10000d0
    e1=10000d0
    do i=wan_lt,wan_lt
      do j=wan_start,wan_end
       do mu=1,nmodes
        e1 = abs(abs(eig_int(i)-eig_int_q(j))-omega_ph(mu))
        if (e1.le.e01) then
          e01=e1
        end if
       end do
      end do
    end do 
    if (e01.gt.3*sigma_max) g_flag=.true.
     !    write(*,*) g_flag,e01,sigma_max
    if (e01.gt.3*sigma_max) return


  gw_kq=(0.d0,0.d0)

  ! This loop below shoould be replaced by a dgemm.
 if (use_ws_distance_elph) then
  call Ftransf_ws_no_paral_r_R(k_int,xq_int,irvec,irvec_q,ndegen,ndegen_q,nrpts,nrpts_q,nmodes,nq,gw_R,gw_kq)
else
  allocate(g_scra(num_wann,num_wann,nmodes,nrpts))

  call zgemv('N',num_wann*num_wann*nmodes*nrpts,nrpts_q,cmplx_1,&
    gw_R(1,1,1,1,1), num_wann*num_wann*nmodes*nrpts,Fphaseq,1,&
    cmplx_0, g_scra,1)

  call zgemv('N',num_wann*num_wann*nmodes,nrpts,cmplx_1,&
    g_scra(1,1,1,1), num_wann*num_wann*nmodes,Fphase,1,&
    cmplx_0, gw_kq,1)
  deallocate(g_scra)
end if

  deallocate(Fphase,Fphaseq)

#ifdef TIMING
  time_fft_r2k_int(2)=time_fft_r2k_int(2)+io_time()-time_fft_r2k_int(1)
#endif

  if (diel) then
    do i=1,num_wann
      do j=1,nmodes
        !!    gw_kq(i,i,j)=diel_term(j)
        !write(6,*) 'gw_kq=',i,j,gw_kq(i,i,j),diel_term(j)
        gw_kq(i,i,j)=gw_kq(i,i,j)+diel_term(j)
      enddo
    enddo
  endif

  ! change the basis for each k

  do j=1,num_wann
    do i=1,num_wann
      do m=1,num_wann
        do n=1,num_wann
          g_int(i,j,:)=g_int(i,j,:)+gw_kq(m,n,:)* &
            conjg(U_int_q(m,i))*U_int(n,j)
             !(U_int_q(m,i))*conjg(U_int(n,j))
          ! write(6,*)'g_int: ', g_int(i,j,:)
        enddo
      enddo
    enddo
  enddo

#ifdef TIMING
  time_UgU(2)=time_UgU(2)+io_time()-time_UgU(1)
#endif



end subroutine interp_on_k_and_q_imel



!=========================================================== 
subroutine interp_on_q_imel(xq_int, irvec_q, ndegen_q, &
    num_wann,nmodes, nrpts, nrpts_q , g_int_q, gw_R, num_kpts, nq, &
    eig_int_q,omega_ph)
  !=====================================================       


  use w90_constants, only : dp,cmplx_0,cmplx_i,twopi,ryd2ev,cmplx_1
  use cpu_timing, only : time_fft_r2k_int, time_get_Uint, time_UgU
  use io_var, only : io_time
  use computing_var, only: diel_term,g_flag,w_interp
  use input_param, only: diel,sigma_max,calculation,wan_start,wan_end,wan_lt,use_ws_distance_elph,fdos_only
  use dielectric
  use ftransf_module
  implicit none
  integer :: nrpts,nrpts_q,num_wann,nmodes,k,ir,num_kpts,nq
  integer :: irvec_q(3,3*nq),ndegen_q(3*nq)
  integer :: iounit,ialpha,nu
  real(kind=dp) :: kpt_latt(3,3),arg,xkq_int(3),k_int(3),xq_int(3),e01,e1

  complex(kind=dp) :: gw_R(num_wann,num_wann,nmodes,nrpts,nrpts_q)

  real(kind=dp)  :: eig_int_q(num_wann),omega_ph(nmodes)
  complex(kind=dp)  :: g_int_q(num_wann,num_wann,nmodes,nrpts)
  complex(kind=dp)  :: fac,facq,facall

  real(kind=dp)     :: rdotk
  integer           :: loop_kpt,i,j,m,loop_rpt,counter,mu,n,irq
  complex(kind=dp),allocatable :: Fphaseq(:)

  allocate(Fphaseq(nrpts_q))

#ifdef TIMING
  time_fft_r2k_int(1)=io_time()
#endif


  do irq=1,nrpts_q
    arg = twopi*DOT_PRODUCT( xq_int(:), real(irvec_q(:,irq)) )
    Fphaseq(irq)=CMPLX( COS(arg), SIN(arg), dp )/real(ndegen_q(irq),dp)
  enddo

!  call fourier_phase_ws(xq_int, irvec_q, ndegen_q,nrpts_q,Fphaseq)

!  call fourier_phase_ws(k_int, irvec, ndegen,nrpts,Fphase)


  call zgemv('N',num_wann*num_wann*nmodes*nrpts,nrpts_q,cmplx_1,&
    gw_R(1,1,1,1,1), num_wann*num_wann*nmodes*nrpts,Fphaseq,1,&
    cmplx_0, g_int_q,1)

  deallocate(Fphaseq)

#ifdef TIMING
  time_fft_r2k_int(2)=time_fft_r2k_int(2)+io_time()-time_fft_r2k_int(1)
#endif

end subroutine interp_on_q_imel



!=========================================================== 
subroutine interp_on_k_after_q_imel(k_int, irvec, xq_int, irvec_q, ndegen, ndegen_q, &
    num_wann,nmodes, ham_r ,nrpts, nrpts_q , g_int, g_int_q,gw_R, num_kpts, nq, &
    eig_int,eig_int_q,omega_ph)
  !=====================================================       


  use w90_constants, only : dp,cmplx_0,cmplx_i,twopi,ryd2ev,cmplx_1
  use cpu_timing, only : time_fft_r2k_int, time_get_Uint, time_UgU
  use io_var, only : io_time
  use computing_var, only: diel_term,g_flag,w_interp
  use input_param, only: diel,sigma_max,calculation,wan_start,wan_end,wan_lt,use_ws_distance_elph,fdos_only
  use dielectric
  use ftransf_module
  implicit none
  integer :: nrpts,nrpts_q,num_wann,nmodes,k,ir,num_kpts,nq
  integer :: irvec(3,3*num_kpts),irvec_q(3,3*nq),ndegen(3*num_kpts),ndegen_q(3*nq)
  integer :: iounit,ialpha,nu
  real(kind=dp) :: kpt_latt(3,3),arg,xkq_int(3),k_int(3),xq_int(3),e01,e1

  complex(kind=dp) :: ham_r(num_wann,num_wann,nrpts)
  complex(kind=dp) :: g_int_q(num_wann,num_wann,nmodes,nrpts)
  complex(kind=dp) :: gw_R(num_wann,num_wann,nmodes,nrpts,nrpts_q)

  complex(kind=dp)  :: gw_kq(num_wann,num_wann,nmodes)
  real(kind=dp)  :: eig_int(num_wann),eig_int_q(num_wann),omega_ph(nmodes)
  complex(kind=dp)  :: U_int(num_wann,num_wann),U_int_q(num_wann,num_wann)
  complex(kind=dp)  :: g_int(num_wann,num_wann,nmodes)
  complex(kind=dp)  :: fac,facq,facall

  real(kind=dp)     :: rdotk
  integer           :: loop_kpt,i,j,m,loop_rpt,counter,mu,n,irq
  complex(kind=dp),allocatable :: Fphase(:),Fphaseq(:)
  complex(kind=dp),allocatable :: g_scra(:,:,:,:)

  allocate(Fphase(nrpts),Fphaseq(nrpts_q))

#ifdef TIMING
  time_fft_r2k_int(1)=io_time()
#endif


  DO ir = 1, nrpts
    arg = twopi*DOT_PRODUCT( k_int(:), real(irvec(:,ir)) )
    Fphase(ir)=CMPLX( COS(arg), SIN(arg), dp )/real(ndegen(ir),dp)
  enddo

!  call fourier_phase_ws(xq_int, irvec_q, ndegen_q,nrpts_q,Fphaseq)

!  call fourier_phase_ws(k_int, irvec, ndegen,nrpts,Fphase)


  xkq_int(:)=k_int(:)+xq_int(:)

#ifdef TIMING
  time_get_Uint(1)=io_time()
#endif
  call get_U_int(nrpts,num_kpts,ndegen,num_wann,xkq_int,irvec,U_int_q,eig_int_q,ham_r)
  call get_U_int(nrpts,num_kpts,ndegen,num_wann,k_int(:),irvec,U_int,eig_int,ham_r)
#ifdef TIMING
  time_get_Uint(2)=time_get_Uint(2)+io_time()-time_get_Uint(1)
#endif

#ifdef TIMING
  time_UgU(1)=io_time()
#endif
  g_int=(0.d0,0.d0)
    if (fdos_only) return    
    g_flag=.false.
    e01=10000d0
    e1=10000d0
    do i=wan_lt,wan_lt
      do j=wan_start,wan_end
       do mu=1,nmodes
        e1 = abs(abs(eig_int(i)-eig_int_q(j))-omega_ph(mu))
        if (e1.le.e01) then
          e01=e1
        end if
       end do
      end do
    end do 
    if (e01.gt.3*sigma_max) g_flag=.true.
     !    write(*,*) g_flag,e01,sigma_max
    if (e01.gt.3*sigma_max) return


  gw_kq=(0.d0,0.d0)

  ! This loop below shoould be replaced by a dgemm.
 if (use_ws_distance_elph) then
  call Ftransf_ws_no_paral_r_R(k_int,xq_int,irvec,irvec_q,ndegen,ndegen_q,nrpts,nrpts_q,nmodes,nq,gw_R,gw_kq)

else

  call zgemv('N',num_wann*num_wann*nmodes,nrpts,cmplx_1,&
    g_int_q(1,1,1,1), num_wann*num_wann*nmodes,Fphase,1,&
    cmplx_0, gw_kq,1)
end if

  deallocate(Fphase,Fphaseq)

#ifdef TIMING
  time_fft_r2k_int(2)=time_fft_r2k_int(2)+io_time()-time_fft_r2k_int(1)
#endif

  if (diel) then
    do i=1,num_wann
      do j=1,nmodes
        !!    gw_kq(i,i,j)=diel_term(j)
        !write(6,*) 'gw_kq=',i,j,gw_kq(i,i,j),diel_term(j)
        gw_kq(i,i,j)=gw_kq(i,i,j)+diel_term(j)
      enddo
    enddo
  endif

  ! change the basis for each k

  do j=1,num_wann
    do i=1,num_wann
      do m=1,num_wann
        do n=1,num_wann
          g_int(i,j,:)=g_int(i,j,:)+gw_kq(m,n,:)* &
            conjg(U_int_q(m,i))*U_int(n,j)
             !(U_int_q(m,i))*conjg(U_int(n,j))
          ! write(6,*)'g_int: ', g_int(i,j,:)
        enddo
      enddo
    enddo
  enddo

#ifdef TIMING
  time_UgU(2)=time_UgU(2)+io_time()-time_UgU(1)
#endif



end subroutine interp_on_k_after_q_imel


!=================================

!=========================================================== 
subroutine interp_chi_on_k(k, k_int, irvec, ndegen, num_wann, &
    xq,ham_r ,nrpts,g_int,gw_R,num_kpts, &
    eig_int,eig_int_q)
  !=====================================================       


  use w90_constants, only : dp,cmplx_0,cmplx_i,twopi,ryd2ev,cmplx_1
  use cpu_timing, only : time_fft_r2k_int, time_get_Uint, time_UgU
  use io_var, only : io_time
  implicit none
  integer :: nrpts,num_wann,k,ir,num_kpts
  integer :: irvec(3,3*num_kpts),ndegen(3*num_kpts),iounit,ialpha,nu
  real(kind=dp) :: kpt_latt(3,3),arg,xkq_int(3),k_int(3),xq(3)


  complex(kind=dp) :: ham_r(num_wann,num_wann,nrpts)
  complex(kind=dp) :: gw_R(num_wann,num_wann,nrpts)

  complex(kind=dp)  :: gw_k(num_wann,num_wann)
  real(kind=dp)     :: eig_int(num_wann),eig_int_q(num_wann)
  complex(kind=dp)  :: U_int(num_wann,num_wann),U_int_q(num_wann,num_wann)
  complex(kind=dp)  :: g_int(num_wann,num_wann)
  complex(kind=dp)  :: fac

  real(kind=dp)     :: rdotk
  integer           :: loop_kpt,i,j,m,loop_rpt,counter,mu,n

  complex(kind=dp),allocatable :: scratch(:)

  allocate(scratch(nrpts))

  time_fft_r2k_int(1)=io_time()

  !
  !VERY IMPORTANT, WRITING THIS LOOP WITH DGEMV
  !ALLOWS SPEED UP OF A FACTOR OF TWO!
  !

  xkq_int(:)=k_int(:)+xq(:)
  gw_k=(0.d0,0.d0)
  DO ir = 1, nrpts
    !     arg = twopi*DOT_PRODUCT( k_int(:), real(irvec(:,ir)) )
    arg = twopi*DOT_PRODUCT( xkq_int(:), real(irvec(:,ir)) )
    scratch(ir)=CMPLX( COS(arg), SIN(arg), dp )/real(ndegen(ir),dp)
  enddo


  call zgemv('N',num_wann*num_wann,nrpts,cmplx_1,gw_R(1,1,1),&
    num_wann*num_wann,scratch,1,cmplx_0, gw_k,1)

  deallocate(scratch)

  time_fft_r2k_int(2)=time_fft_r2k_int(2)+io_time()-time_fft_r2k_int(1)


  ! change the basis for each k

  xkq_int(:)=k_int(:)+xq(:)


  time_get_Uint(1)=io_time()

  call get_U_int(nrpts,num_kpts,ndegen,num_wann,xkq_int,irvec,U_int_q,eig_int_q,ham_r)
  call get_U_int(nrpts,num_kpts,ndegen,num_wann,k_int(:),irvec,U_int,eig_int,ham_r)
  time_get_Uint(2)=time_get_Uint(2)+io_time()-time_get_Uint(1)


  time_UgU(1)=io_time()

  g_int=(0.d0,0.d0)

  do j=1,num_wann
    do i=1,num_wann
      do m=1,num_wann
        do n=1,num_wann
          g_int(i,j)=g_int(i,j)+gw_k(m,n)* &
            U_int_q(n,j)*conjg(U_int(m,i))
        enddo
      enddo
    enddo
  enddo



  time_UgU(2)=time_UgU(2)+io_time()-time_UgU(1)




end subroutine interp_chi_on_k



!=========================================================== 
subroutine interp_g_and_chi_on_k_and_q(k_int, irvec, xq_int, irvec_q, ndegen, ndegen_q, &
    num_wann,nmodes, ham_r ,nrpts, nrpts_q , g_int, g_int_minus, gw_R, chi_int, chi_int_q, chi_int_minusq,&
    chiw_R, num_kpts, nq, eig_int,eig_int_q, eig_int_minusq)
  !=====================================================       


  use w90_constants, only : dp,cmplx_0,cmplx_i,twopi,ryd2ev,cmplx_1
  use cpu_timing, only : time_fft_r2k_int, time_get_Uint, time_UgU, time_exponentials, &
    time_matrix_vector
  use io_var, only : io_time
  implicit none
  integer :: nrpts,nrpts_q,num_wann,nmodes,k,ir,num_kpts,nq
  integer :: irvec(3,3*num_kpts),irvec_q(3,3*nq),ndegen(3*num_kpts),ndegen_q(3*nq)
  integer :: iounit,ialpha,nu
  real(kind=dp) :: kpt_latt(3,3),arg,xkq_int(3),xkmq_int(3),k_int(3),xq_int(3)


  complex(kind=dp) :: ham_r(num_wann,num_wann,nrpts)
  complex(kind=dp) :: gw_R(num_wann,num_wann,nmodes,nrpts,nrpts_q)
  complex(kind=dp) :: chiw_R(num_wann,num_wann,3,nrpts)

  complex(kind=dp)  :: gw_kq(num_wann,num_wann,nmodes),gw_kmq(num_wann,num_wann,nmodes)
  complex(kind=dp)  :: chiw_kq(num_wann,num_wann,3), chiw_kq_new(num_wann,num_wann,3), &
    chiw_kmq_new(num_wann,num_wann,3)

  real(kind=dp)     :: eig_int(num_wann),eig_int_q(num_wann),eig_int_minusq(num_wann)
  complex(kind=dp)  :: U_int(num_wann,num_wann),U_int_q(num_wann,num_wann)
  complex(kind=dp)  :: U_int_mq(num_wann,num_wann)
  complex(kind=dp)  :: g_int(num_wann,num_wann,nmodes),g_int_minus(num_wann,num_wann,nmodes)
  complex(kind=dp) :: chi_int(num_wann,num_wann,3), chi_int_q(num_wann,num_wann,3), &
    chi_int_minusq(num_wann,num_wann,3)
  complex(kind=dp)  :: fac,facq,facall,U_scratch

  real(kind=dp)     :: rdotk
  integer           :: loop_kpt,i,j,m,loop_rpt,counter,mu,n,irq,ipol
  complex(kind=dp),allocatable :: scratch(:),scratchq(:),scratchmq(:),scratchkq(:),scratchkmq(:)
  complex(kind=dp),allocatable :: g_scra(:,:,:,:)

  allocate(scratch(nrpts),scratchq(nrpts_q),scratchmq(nrpts_q),scratchkq(nrpts),scratchkmq(nrpts))

#ifdef TIMING
  time_fft_r2k_int(1)=io_time()
  time_exponentials(1)=io_time()
#endif

  do irq=1,nrpts_q
    arg = twopi*DOT_PRODUCT( xq_int(:), real(irvec_q(:,irq)) )
    scratchq(irq)=CMPLX( COS(arg), SIN(arg), dp )/real(ndegen_q(irq),dp)
  enddo

  DO ir = 1, nrpts
    arg = twopi*DOT_PRODUCT( k_int(:), real(irvec(:,ir)) )
    scratch(ir)=CMPLX( COS(arg), SIN(arg), dp )/real(ndegen(ir),dp)
  enddo

  xkq_int(:)=k_int(:)+xq_int(:)


  DO ir = 1, nrpts
    arg = twopi*DOT_PRODUCT( xkq_int(:), real(irvec(:,ir)) )
    scratchkq(ir)=CMPLX( COS(arg), SIN(arg), dp )/real(ndegen(ir),dp)
  enddo


  xkmq_int(:)=k_int(:)-xq_int(:)

  DO ir = 1, nrpts
    arg = twopi*DOT_PRODUCT( xkmq_int(:), real(irvec(:,ir)) )
    scratchkmq(ir)=CMPLX( COS(arg), SIN(arg), dp )/real(ndegen(ir),dp)
  enddo
  !

#ifdef TIMING
  time_exponentials(2)=time_exponentials(2)+io_time()-time_exponentials(1)
#endif

  gw_kq=(0.d0,0.d0)
  gw_kmq=(0.d0,0.d0)
  chiw_kq=(0.d0,0.d0)
  chiw_kq_new=(0.d0,0.d0)
  chiw_kmq_new=(0.d0,0.d0)


  allocate(g_scra(num_wann,num_wann,nmodes,nrpts))

#ifdef TIMING
  time_matrix_vector(1)=io_time()
#endif

  call zgemv('N',num_wann*num_wann*nmodes*nrpts,nrpts_q,cmplx_1,&
    gw_R(1,1,1,1,1), num_wann*num_wann*nmodes*nrpts,scratchq,1,&
    cmplx_0, g_scra,1)

  call zgemv('N',num_wann*num_wann*nmodes,nrpts,cmplx_1,&
    g_scra(1,1,1,1), num_wann*num_wann*nmodes,scratch,1,&
    cmplx_0, gw_kq,1)


  !
  ! WARNING here we transform scratchq=e^{iqr} in e^{-iqr}
  !       be careful if you use it below
  !

  g_scra=cmplx_0

  scratchmq=conjg(scratchq)



  call zgemv('N',num_wann*num_wann*nmodes*nrpts,nrpts_q,cmplx_1,&
    gw_R(1,1,1,1,1), num_wann*num_wann*nmodes*nrpts,scratchmq,1,&
    cmplx_0, g_scra,1)

  call zgemv('N',num_wann*num_wann*nmodes,nrpts,cmplx_1,&
    g_scra(1,1,1,1), num_wann*num_wann*nmodes,scratch,1,&
    cmplx_0, gw_kmq,1)


  deallocate(g_scra)




  call zgemv('N',num_wann*num_wann*3,nrpts,cmplx_1,&
    chiw_R(1,1,1,1), num_wann*num_wann*3,scratch,1,&
    cmplx_0, chiw_kq,1)


  ! trasformare in zgemv le linee sotto


  call zgemv('N',num_wann*num_wann*3,nrpts,cmplx_1,&
    chiw_R(1,1,1,1), num_wann*num_wann*3,scratchkq,1,&
    cmplx_0, chiw_kq_new,1)


  !  DO ir = 1, nrpts
  !     do i=1,num_wann
  !        do j=1,num_wann
  !           chiw_kq_new(i,j,:)=chiw_kq_new(i,j,:)+scratchkq(ir)*chiw_R(i,j,:,ir)
  !        enddo
  !     enddo
  !  enddo

  call zgemv('N',num_wann*num_wann*3,nrpts,cmplx_1,&
    chiw_R(1,1,1,1), num_wann*num_wann*3,scratchkmq,1,&
    cmplx_0, chiw_kmq_new,1)


  !     DO ir = 1, nrpts
  !        do i=1,num_wann
  !           do j=1,num_wann
  !              chiw_kmq_new(i,j,:)=chiw_kmq_new(i,j,:)+scratchkmq(ir)*chiw_R(i,j,:,ir)
  !           enddo
  !        enddo
  !     enddo

#ifdef TIMING
  time_matrix_vector(2)=time_matrix_vector(2)+io_time()-time_matrix_vector(1)
#endif

  !
  !  do irq=1,nrpts_q
  !     DO ir = 1, nrpts
  !        facall = scratch(ir)*scratchq(irq)
  !        do i=1,num_wann
  !           do j=1,num_wann
  !              gw_kq(i,j,:)=gw_kq(i,j,:)+facall*gw_R(i,j,:,ir,irq)
  !           enddo
  !        enddo
  !     enddo
  !  enddo




  !  do irq=1,nrpts_q
  !     arg = twopi*DOT_PRODUCT( xq_int(:), real(irvec_q(:,irq)) )
  !     facq=CMPLX( COS(arg), SIN(arg), dp )/real(ndegen_q(irq),dp)
  !     DO ir = 1, nrpts
  !        arg = twopi*DOT_PRODUCT( k_int(:), real(irvec(:,ir)) )
  !        fac=CMPLX( COS(arg), SIN(arg), dp )/real(ndegen(ir),dp)
  !        facall = fac*facq
  !        do i=1,num_wann
  !           do j=1,num_wann
  !              gw_kq(i,j,:)=gw_kq(i,j,:)+facall*gw_R(i,j,:,ir,irq)
  !           enddo
  !        enddo
  !     enddo
  !  enddo

#ifdef TIMING
  time_fft_r2k_int(2)=time_fft_r2k_int(2)+io_time()-time_fft_r2k_int(1)
  time_get_Uint(1)=io_time()
#endif

  !!!! PAOLA : Changed get_U_int in order to pass the scratch values and not to recalculate them
  call get_U_int_tab(scratchkq,nrpts,num_kpts,ndegen,num_wann,xkq_int,irvec,U_int_q,eig_int_q,ham_r)
  call get_U_int_tab(scratchkmq,nrpts,num_kpts,ndegen,num_wann,xkmq_int,irvec,U_int_mq,eig_int_minusq,ham_r)
  call get_U_int_tab(scratch,nrpts,num_kpts,ndegen,num_wann,k_int(:),irvec,U_int,eig_int,ham_r)
  !  call get_U_int(nrpts,num_kpts,ndegen,num_wann,xkq_int,irvec,U_int_q,eig_int_q,ham_r)
  !  call get_U_int(nrpts,num_kpts,ndegen,num_wann,xkmq_int,irvec,U_int_mq,eig_int_minusq,ham_r)
  !  call get_U_int(nrpts,num_kpts,ndegen,num_wann,k_int(:),irvec,U_int,eig_int,ham_r)

#ifdef TIMING
  time_get_Uint(2)=time_get_Uint(2)+io_time()-time_get_Uint(1)
#endif


  deallocate(scratch,scratchq,scratchmq,scratchkq,scratchkmq)

#ifdef TIMING  
  time_UgU(1)=io_time()
#endif

  g_int=(0.d0,0.d0)
  do j=1,num_wann
    do i=1,num_wann
      do m=1,num_wann
        do n=1,num_wann
          U_scratch=conjg(U_int_q(m,i))*U_int(n,j)
          do mu=1,nmodes
            g_int(i,j,mu)=g_int(i,j,mu)+gw_kq(m,n,mu)* &
              U_scratch
          enddo
        enddo
      enddo
    enddo
  enddo

  g_int_minus=(0.d0,0.d0)
  do j=1,num_wann
    do i=1,num_wann
      do m=1,num_wann
        do n=1,num_wann
          U_scratch=conjg(U_int_mq(m,i))*U_int(n,j)
          do mu=1,nmodes
            g_int_minus(i,j,mu)=g_int_minus(i,j,mu)+gw_kmq(m,n,mu)* &
              U_scratch
          enddo
        enddo
      enddo
    enddo
  enddo



  !
  ! After interpolating g we do interpolate chi
  ! using THE SAME U.
  !



  chi_int=(0.d0,0.d0)
  do j=1,num_wann
    do i=1,num_wann
      do m=1,num_wann
        do n=1,num_wann
          U_scratch=conjg(U_int(m,i))*U_int(n,j)
          do ipol=1,3
            chi_int(i,j,ipol)=chi_int(i,j,ipol)+chiw_kq(m,n,ipol)* &
              U_scratch
          enddo
        enddo
      enddo
    enddo
  enddo





  chi_int_q=(0.d0,0.d0)
  do j=1,num_wann
    do i=1,num_wann
      do m=1,num_wann
        do n=1,num_wann
          U_scratch=conjg(U_int_q(m,i))*U_int_q(n,j)
          do ipol=1,3
            chi_int_q(i,j,ipol)=chi_int_q(i,j,ipol)+chiw_kq_new(m,n,ipol)* &
              U_scratch
          enddo
        enddo
      enddo
    enddo
  enddo


  chi_int_minusq=(0.d0,0.d0)
  do j=1,num_wann
    do i=1,num_wann
      do m=1,num_wann
        do n=1,num_wann
          U_scratch=conjg(U_int_mq(m,i))*U_int_mq(n,j)
          do ipol=1,3
            chi_int_minusq(i,j,ipol)=chi_int_minusq(i,j,ipol)+chiw_kmq_new(m,n,ipol)* &
              U_scratch
          enddo
        enddo
      enddo
    enddo
  enddo

#ifdef TIMING  
  time_UgU(2)=time_UgU(2)+io_time()-time_UgU(1)  
#endif 

end subroutine interp_g_and_chi_on_k_and_q


!=========================================================== 
subroutine interp_g_and_chi_on_q(xq_int, irvec_q,ndegen_q, &
    num_wann,nmodes, nrpts, nrpts_q , g_int_q, g_int_mq, gw_R, &
    num_kpts, nq, eig_int_q)
  !=====================================================       


  use w90_constants, only : dp,cmplx_0,cmplx_i,twopi,ryd2ev,cmplx_1
  use cpu_timing, only : time_fft_r2k_int, time_get_Uint, time_UgU, time_exponentials, &
    time_matrix_vector
  use io_var, only : io_time
  implicit none
  integer :: nrpts,nrpts_q,num_wann,nmodes,k,ir,num_kpts,nq
  integer :: irvec_q(3,3*nq),ndegen_q(3*nq)
  integer :: iounit,ialpha,nu
  real(kind=dp) :: arg,xq_int(3)


  complex(kind=dp) :: gw_R(num_wann,num_wann,nmodes,nrpts,nrpts_q)


  real(kind=dp)     :: eig_int_q(num_wann)
  complex(kind=dp)  :: g_int_q(num_wann,num_wann,nmodes,nrpts), &
          g_int_mq(num_wann,num_wann,nmodes,nrpts)

  integer           :: irq
  complex(kind=dp),allocatable :: scratchq(:),scratchmq(:)

  allocate(scratchq(nrpts_q),scratchmq(nrpts_q))

#ifdef TIMING
  time_exponentials(1)=io_time()
#endif

  do irq=1,nrpts_q
    arg = twopi*DOT_PRODUCT( xq_int(:), real(irvec_q(:,irq)) )
    scratchq(irq)=CMPLX( COS(arg), SIN(arg), dp )/real(ndegen_q(irq),dp)
  enddo

#ifdef TIMING
  time_exponentials(2)=time_exponentials(2)+io_time()-time_exponentials(1)
#endif

  call zgemv('N',num_wann*num_wann*nmodes*nrpts,nrpts_q,cmplx_1,&
    gw_R(1,1,1,1,1), num_wann*num_wann*nmodes*nrpts,scratchq,1,&
    cmplx_0, g_int_q,1)

  !
  ! WARNING here we transform scratchq=e^{iqr} in e^{-iqr}
  !       be careful if you use it below
  !

  scratchmq=conjg(scratchq)

  call zgemv('N',num_wann*num_wann*nmodes*nrpts,nrpts_q,cmplx_1,&
    gw_R(1,1,1,1,1), num_wann*num_wann*nmodes*nrpts,scratchmq,1,&
    cmplx_0, g_int_mq,1)

  deallocate(scratchq, scratchmq)

end subroutine interp_g_and_chi_on_q





!=========================================================== 
subroutine interp_g_and_chi_on_k_after_q(k_int, irvec, xq_int, irvec_q, ndegen, ndegen_q, &
    num_wann,nmodes, ham_r ,nrpts, nrpts_q , g_int, g_int_minus, g_int_q, g_int_mq, chi_int, chi_int_q, chi_int_minusq,&
    chiw_R, num_kpts, nq, eig_int,eig_int_q, eig_int_minusq)
  !=====================================================       


  use w90_constants, only : dp,cmplx_0,cmplx_i,twopi,ryd2ev,cmplx_1
  use cpu_timing, only : time_fft_r2k_int, time_get_Uint, time_UgU, time_exponentials, &
    time_matrix_vector
  use io_var, only : io_time
  implicit none
  integer :: nrpts,nrpts_q,num_wann,nmodes,k,ir,num_kpts,nq
  integer :: irvec(3,3*num_kpts),irvec_q(3,3*nq),ndegen(3*num_kpts),ndegen_q(3*nq)
  integer :: iounit,ialpha,nu
  real(kind=dp) :: kpt_latt(3,3),arg,xkq_int(3),xkmq_int(3),k_int(3),xq_int(3)


  complex(kind=dp) :: ham_r(num_wann,num_wann,nrpts)
  complex(kind=dp) :: g_int_q(num_wann,num_wann,nmodes,nrpts)
  complex(kind=dp) :: g_int_mq(num_wann,num_wann,nmodes,nrpts)
  complex(kind=dp) :: chiw_R(num_wann,num_wann,3,nrpts)

  complex(kind=dp)  :: gw_kq(num_wann,num_wann,nmodes),gw_kmq(num_wann,num_wann,nmodes)
  complex(kind=dp)  :: chiw_kq(num_wann,num_wann,3), chiw_kq_new(num_wann,num_wann,3), &
    chiw_kmq_new(num_wann,num_wann,3)

  real(kind=dp)     :: eig_int(num_wann),eig_int_q(num_wann),eig_int_minusq(num_wann)
  complex(kind=dp)  :: U_int(num_wann,num_wann),U_int_q(num_wann,num_wann)
  complex(kind=dp)  :: U_int_mq(num_wann,num_wann)
  complex(kind=dp)  :: g_int(num_wann,num_wann,nmodes),g_int_minus(num_wann,num_wann,nmodes)
  complex(kind=dp) :: chi_int(num_wann,num_wann,3), chi_int_q(num_wann,num_wann,3), &
    chi_int_minusq(num_wann,num_wann,3)
  complex(kind=dp)  :: fac,facq,facall,U_scratch

  real(kind=dp)     :: rdotk
  integer           :: loop_kpt,i,j,m,loop_rpt,counter,mu,n,irq,ipol
  complex(kind=dp),allocatable :: scratch(:),scratchq(:),scratchmq(:),scratchkq(:),scratchkmq(:)
  complex(kind=dp),allocatable :: g_scra(:,:,:,:)

  allocate(scratch(nrpts),scratchq(nrpts_q),scratchmq(nrpts_q),scratchkq(nrpts),scratchkmq(nrpts))

#ifdef TIMING
  time_fft_r2k_int(1)=io_time()
  time_exponentials(1)=io_time()
#endif

  DO ir = 1, nrpts
    arg = twopi*DOT_PRODUCT( k_int(:), real(irvec(:,ir)) )
    scratch(ir)=CMPLX( COS(arg), SIN(arg), dp )/real(ndegen(ir),dp)
  enddo

  xkq_int(:)=k_int(:)+xq_int(:)


  DO ir = 1, nrpts
    arg = twopi*DOT_PRODUCT( xkq_int(:), real(irvec(:,ir)) )
    scratchkq(ir)=CMPLX( COS(arg), SIN(arg), dp )/real(ndegen(ir),dp)
  enddo


  xkmq_int(:)=k_int(:)-xq_int(:)

  DO ir = 1, nrpts
    arg = twopi*DOT_PRODUCT( xkmq_int(:), real(irvec(:,ir)) )
    scratchkmq(ir)=CMPLX( COS(arg), SIN(arg), dp )/real(ndegen(ir),dp)
  enddo
  !

#ifdef TIMING
  time_exponentials(2)=time_exponentials(2)+io_time()-time_exponentials(1)
#endif

  gw_kq=(0.d0,0.d0)
  gw_kmq=(0.d0,0.d0)
  chiw_kq=(0.d0,0.d0)
  chiw_kq_new=(0.d0,0.d0)
  chiw_kmq_new=(0.d0,0.d0)


#ifdef TIMING
  time_matrix_vector(1)=io_time()
#endif

  call zgemv('N',num_wann*num_wann*nmodes,nrpts,cmplx_1,&
    g_int_q(1,1,1,1), num_wann*num_wann*nmodes,scratch,1,&
    cmplx_0, gw_kq,1)


  !
  ! WARNING here we transform scratchq=e^{iqr} in e^{-iqr}
  !       be careful if you use it below
  !

  scratchmq=conjg(scratchq)



  call zgemv('N',num_wann*num_wann*nmodes,nrpts,cmplx_1,&
    g_int_mq(1,1,1,1), num_wann*num_wann*nmodes,scratch,1,&
    cmplx_0, gw_kmq,1)



  call zgemv('N',num_wann*num_wann*3,nrpts,cmplx_1,&
    chiw_R(1,1,1,1), num_wann*num_wann*3,scratch,1,&
    cmplx_0, chiw_kq,1)


  ! trasformare in zgemv le linee sotto


  call zgemv('N',num_wann*num_wann*3,nrpts,cmplx_1,&
    chiw_R(1,1,1,1), num_wann*num_wann*3,scratchkq,1,&
    cmplx_0, chiw_kq_new,1)


  !  DO ir = 1, nrpts
  !     do i=1,num_wann
  !        do j=1,num_wann
  !           chiw_kq_new(i,j,:)=chiw_kq_new(i,j,:)+scratchkq(ir)*chiw_R(i,j,:,ir)
  !        enddo
  !     enddo
  !  enddo

  call zgemv('N',num_wann*num_wann*3,nrpts,cmplx_1,&
    chiw_R(1,1,1,1), num_wann*num_wann*3,scratchkmq,1,&
    cmplx_0, chiw_kmq_new,1)


  !     DO ir = 1, nrpts
  !        do i=1,num_wann
  !           do j=1,num_wann
  !              chiw_kmq_new(i,j,:)=chiw_kmq_new(i,j,:)+scratchkmq(ir)*chiw_R(i,j,:,ir)
  !           enddo
  !        enddo
  !     enddo

#ifdef TIMING
  time_matrix_vector(2)=time_matrix_vector(2)+io_time()-time_matrix_vector(1)
#endif

  !
  !  do irq=1,nrpts_q
  !     DO ir = 1, nrpts
  !        facall = scratch(ir)*scratchq(irq)
  !        do i=1,num_wann
  !           do j=1,num_wann
  !              gw_kq(i,j,:)=gw_kq(i,j,:)+facall*gw_R(i,j,:,ir,irq)
  !           enddo
  !        enddo
  !     enddo
  !  enddo




  !  do irq=1,nrpts_q
  !     arg = twopi*DOT_PRODUCT( xq_int(:), real(irvec_q(:,irq)) )
  !     facq=CMPLX( COS(arg), SIN(arg), dp )/real(ndegen_q(irq),dp)
  !     DO ir = 1, nrpts
  !        arg = twopi*DOT_PRODUCT( k_int(:), real(irvec(:,ir)) )
  !        fac=CMPLX( COS(arg), SIN(arg), dp )/real(ndegen(ir),dp)
  !        facall = fac*facq
  !        do i=1,num_wann
  !           do j=1,num_wann
  !              gw_kq(i,j,:)=gw_kq(i,j,:)+facall*gw_R(i,j,:,ir,irq)
  !           enddo
  !        enddo
  !     enddo
  !  enddo

#ifdef TIMING
  time_fft_r2k_int(2)=time_fft_r2k_int(2)+io_time()-time_fft_r2k_int(1)
  time_get_Uint(1)=io_time()
#endif

  !!!! PAOLA : Changed get_U_int in order to pass the scratch values and not to recalculate them
  call get_U_int_tab(scratchkq,nrpts,num_kpts,ndegen,num_wann,xkq_int,irvec,U_int_q,eig_int_q,ham_r)
  call get_U_int_tab(scratchkmq,nrpts,num_kpts,ndegen,num_wann,xkmq_int,irvec,U_int_mq,eig_int_minusq,ham_r)
  call get_U_int_tab(scratch,nrpts,num_kpts,ndegen,num_wann,k_int(:),irvec,U_int,eig_int,ham_r)
  !  call get_U_int(nrpts,num_kpts,ndegen,num_wann,xkq_int,irvec,U_int_q,eig_int_q,ham_r)
  !  call get_U_int(nrpts,num_kpts,ndegen,num_wann,xkmq_int,irvec,U_int_mq,eig_int_minusq,ham_r)
  !  call get_U_int(nrpts,num_kpts,ndegen,num_wann,k_int(:),irvec,U_int,eig_int,ham_r)

#ifdef TIMING
  time_get_Uint(2)=time_get_Uint(2)+io_time()-time_get_Uint(1)
#endif


  deallocate(scratch,scratchq,scratchmq,scratchkq,scratchkmq)

#ifdef TIMING  
  time_UgU(1)=io_time()
#endif

  g_int=(0.d0,0.d0)
  do j=1,num_wann
    do i=1,num_wann
      do m=1,num_wann
        do n=1,num_wann
          U_scratch=conjg(U_int_q(m,i))*U_int(n,j)
          do mu=1,nmodes
            g_int(i,j,mu)=g_int(i,j,mu)+gw_kq(m,n,mu)* &
              U_scratch
          enddo
        enddo
      enddo
    enddo
  enddo

  g_int_minus=(0.d0,0.d0)
  do j=1,num_wann
    do i=1,num_wann
      do m=1,num_wann
        do n=1,num_wann
          U_scratch=conjg(U_int_mq(m,i))*U_int(n,j)
          do mu=1,nmodes
            g_int_minus(i,j,mu)=g_int_minus(i,j,mu)+gw_kmq(m,n,mu)* &
              U_scratch
          enddo
        enddo
      enddo
    enddo
  enddo



  !
  ! After interpolating g we do interpolate chi
  ! using THE SAME U.
  !



  chi_int=(0.d0,0.d0)
  do j=1,num_wann
    do i=1,num_wann
      do m=1,num_wann
        do n=1,num_wann
          U_scratch=conjg(U_int(m,i))*U_int(n,j)
          do ipol=1,3
            chi_int(i,j,ipol)=chi_int(i,j,ipol)+chiw_kq(m,n,ipol)* &
              U_scratch
          enddo
        enddo
      enddo
    enddo
  enddo





  chi_int_q=(0.d0,0.d0)
  do j=1,num_wann
    do i=1,num_wann
      do m=1,num_wann
        do n=1,num_wann
          U_scratch=conjg(U_int_q(m,i))*U_int_q(n,j)
          do ipol=1,3
            chi_int_q(i,j,ipol)=chi_int_q(i,j,ipol)+chiw_kq_new(m,n,ipol)* &
              U_scratch
          enddo
        enddo
      enddo
    enddo
  enddo


  chi_int_minusq=(0.d0,0.d0)
  do j=1,num_wann
    do i=1,num_wann
      do m=1,num_wann
        do n=1,num_wann
          U_scratch=conjg(U_int_mq(m,i))*U_int_mq(n,j)
          do ipol=1,3
            chi_int_minusq(i,j,ipol)=chi_int_minusq(i,j,ipol)+chiw_kmq_new(m,n,ipol)* &
              U_scratch
          enddo
        enddo
      enddo
    enddo
  enddo

#ifdef TIMING  
  time_UgU(2)=time_UgU(2)+io_time()-time_UgU(1)  
#endif 

end subroutine interp_g_and_chi_on_k_after_q





