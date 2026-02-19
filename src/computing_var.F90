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


module computing_var
  use w90_constants, only :dp


  COMPLEX(kind=dp), ALLOCATABLE :: g_op_k(:,:,:,:,:) , g_op_k_local(:,:,:,:,:)       !g_matrix with only relevant bands
  COMPLEX(kind=dp), ALLOCATABLE :: g_op_r(:,:,:,:,:) , g_op_r_local(:,:,:,:,:) 


  CHARACTER (len=75)             :: gwR_filename

!
! Constants
!
  REAL(kind=dp), PARAMETER :: eps = 1.0d-6, ryd2cm1 = 13.6058*8065.5,    rydthz = 13.6058d0 * 241.796d0

!
! Logical variables
!
  LOGICAL ::       icalc_gr,lfound,lcryst,automatic_kmesh,g_flag,k_flag
  
  ! Quantity to calculate

!
! Integer variables

  INTEGER, PARAMETER :: memory_dyn=7392000 ! nmodes*(nmodes+1)*1000*16 slightly more than 7 Mega for nmodes=21
  integer                       :: nk_r,nq_r,nbnd_r, iomega,idelta,ind_band
  integer                       :: nrpts,nrpts_q,iqph,num_accept_k, nlines, numwann4
  integer                       :: iq,iqs,iqs_idx,iqstart,iqend
  integer                       :: nq1_int,nq2_int,nq3_int,nq_int_r
  INTEGER                       :: i,j,k,l,m,n,mu,nu,ialpha,isigma,isigma_na,isigma_a2f,icar,jcar,na,nb,nta,ntb
  INTEGER                       :: iqx,iqy,iqz,iqph_start_buf
  INTEGER                       :: ir,ios,ir_q, counteri,counterj,counter
  INTEGER                       :: iounit,iounit2,idielunit,idynunit,ilambdaunit,ia2funit,ilambdavunit,jsonunit
  INTEGER                       :: elph_nbnd_min,nbnd,ilambdaunit1,taunit,drr_diagr_unit
  INTEGER                       :: nk1,nk2,nk3
  INTEGER                       :: nq_buffer,nsigma_ph
  INTEGER                       :: jbnd, ibnd, knum,  ipol, jpol,  imu, inu
  INTEGER                       :: ntyp_local, nat_local, ibrav_local, ikcnt
  INTEGER                       :: nrest, nq_int_, start_q
  
  INTEGER, ALLOCATABLE          :: iounit_sigma(:),iounit2_sigma(:),iounit3_sigma(:)
  INTEGER, ALLOCATABLE          :: i_NA_dyn_unit_sigma(:,:),i_NA_unit_sigma(:,:),i_NA_modes_unit_sigma(:,:)
  INTEGER, ALLOCATABLE          :: indexk(:),indexkpq(:,:)
  integer, ALLOCATABLE          :: irvec(:,:),irvec_q(:,:),irvec_map(:)
  integer, ALLOCATABLE          :: ndegen(:),ndegen_q(:)  
  INTEGER, ALLOCATABLE          :: imap_irr(:),iltunit(:)
  


!
! Real variables and arrays
!

  REAL(kind=dp)                 :: re_comm, im_comm, theta_eV
  REAL(kind=dp)                 :: arg,unorm,minimum,dummy
  REAL(kind=dp)                 :: efermi_ph,delta
  REAL(kind=dp)                 :: dom,omega,nel,nel_aux
  REAL(kind=dp)                 :: k_int(3), diff(3)
  REAL(kind=dp)                 :: cart(3),reduced(3),xkq_int(3),sh_q(3)
  REAL(kind=dp), ALLOCATABLE    :: vrr(:)        ! R vector length
  REAL(kind=dp)                 :: ef1,gmax,degauss2
  REAL(kind=dp)                 :: wg1,w0g,wgp,deltae,weight, percentage_g_quality
  REAL(KIND=DP), ALLOCATABLE    :: mod_R(:),mod_R_ph(:),efermi_calc(:)
  REAL(kind=dp), ALLOCATABLE    :: eig_int(:),eig_int_q(:),eig_int_minusq(:)
  REAL(kind=dp), ALLOCATABLE    :: kpt_latt(:,:),bands(:,:), bands_guess(:,:), xk_guess(:,:)
  REAL(kind=dp), allocatable    :: eig(:,:)  
  REAL(kind=dp), ALLOCATABLE    :: w_interp(:,:), sigma_(:)
  REAL(KIND=DP)                 :: tim_0, time1
  REAL(KIND=DP)                 ::  dsigma_ph
  REAL(KIND=DP)                 :: xqstar(3,48)
  REAL(KIND=DP)                 :: celldm_local(6), at_local(3,3), bg_local(3,3)
  
!
! Complex variables and arrays
!

 ! COMPLEX(kind=dp), ALLOCATABLE :: gw_k(:,:,:)       !(slow) fourier transform of gw_R
  COMPLEX(kind=dp), ALLOCATABLE :: diel_term(:)
  COMPLEX(kind=dp), ALLOCATABLE :: g_int(:,:,:)      ! interpolated g_matrix 
  COMPLEX(kind=dp), ALLOCATABLE :: g_mu(:,:,:) ! g in the base of the eigenmodes
  COMPLEX(kind=dp), ALLOCATABLE :: zz_interp(:,:,:),dyn_interp(:,:,:), dyn_interp_NA(:,:,:),dynstore(:,:)
  COMPLEX(kind=dp), ALLOCATABLE :: zz(:,:,:)              ! displacements and phonon coordinates
  complex(kind=dp), allocatable :: PPP(:,:,:,:)

  COMPLEX(kind=dp), ALLOCATABLE :: gop_comm(:,:,:,:),comm(:,:,:,:),gw_R_comm(:,:,:,:)
  COMPLEX(kind=dp), ALLOCATABLE :: chi_int(:,:,:), chi_int_q(:,:,:),chi_int_minusq(:,:,:)
!
! Character variables and arrays
!

  CHARACTER(len=20)                  :: postfix,postfix2
  CHARACTER(len=20)                  ::k_string,form_char
  character(len=20)                  :: length_unit
  character(len=256)                 :: kline
  CHARACTER(LEN=9)                   ::  symm_type_local

  real(kind=dp)                      :: rand


  REAL(kind=dp), ALLOCATABLE    :: dosef(:)


!!!! DEBUG VARIABLE DECLARATION FOR DR_RAMAN !!!!!!!!!!!!!!!!!!!!
        
        INTEGER                       :: nq_tot
       REAL(kind=dp) :: F,Ph,Ph0,kmod,kqmod,kminqmod,qmod,bmod
       REAL(kind=dp) :: k_cart(3), q_cart(3), b1(3), b2(3), Kpoint(3) 
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

end module computing_var
