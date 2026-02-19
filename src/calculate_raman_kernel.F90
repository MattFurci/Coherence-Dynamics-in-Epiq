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


subroutine calculate_raman_kernel(nmodes,num_wann,&
    eig_int,eig_int_q,eig_int_minusq,omega_ph,omega_ph_minus, &
    g_mu,g_mu_minus,efermi_calc,nk_int,weight_k,minmodes)
  use w90_constants, only : dp
  use double_resonant_raman, only :  &
    Kmat_xx,Kmat_xy,Kmat_xz,Kmat_yx,Kmat_yy,Kmat_yz,Kmat_zx,Kmat_zy,Kmat_zz,&
    double_resonant_raman_xx, double_resonant_raman_xy, double_resonant_raman_xz, &
    double_resonant_raman_yx, double_resonant_raman_yy, double_resonant_raman_yz, &
    double_resonant_raman_zx, double_resonant_raman_zy, double_resonant_raman_zz, &
    laser_freq_lst,laser_broad_lst
  use computing_var, only: chi_int,chi_int_q,chi_int_minusq
  use input_param, only: factgamma, raman_type
  implicit none
  integer   :: num_wann,nmodes,nk_int
  integer   ::  iterm
  integer   ::  ifermi_k(num_wann),ifermi_q(num_wann),ifermi_minusq(num_wann)
  integer   ::  minmodes
  real(kind=dp)  :: laser_freq_min,laser_freq_max,efermi_calc
  real(kind=dp)  :: eig_int(num_wann),eig_int_q(num_wann),eig_int_minusq(num_wann)
  real(kind=dp)  :: omega_ph(nmodes),omega_ph_minus(nmodes)
  real(kind=dp)  :: weight_k
  ! loops/internal
  integer           :: i,j,l,m,iomega,idelta,imu,inu,ind_band,ipol,jpol
  real(kind=dp)  :: delta,omega

  complex(kind=dp)  :: term(4)
  complex(kind=dp) :: g_mu(num_wann,num_wann,nmodes),g_mu_minus(num_wann,num_wann,nmodes)
  complex(kind=dp) :: chi_chi(num_wann,num_wann,num_wann,num_wann,3,3)
  complex(kind=dp) :: chiq_chi(num_wann,num_wann,num_wann,num_wann,3,3)
  complex(kind=dp) :: chiminusq_chi(num_wann,num_wann,num_wann,num_wann,3,3)

  ifermi_k=0
  ifermi_q=0
  ifermi_minusq=0

  !!!! LORENZO minmodes is the lower mode to be summed
  !!! it is passed from the main program      

  !!!! LORENZO factgamma is the factor that multiplies the inverse lifetime gamma
  !!! it is passed from the main program

  DO i=1,num_wann
    if(eig_int(i).le.efermi_calc) ifermi_k(i)=1
    if(eig_int_q(i).le.efermi_calc) ifermi_q(i)=1
    if(eig_int_minusq(i).le.efermi_calc) ifermi_minusq(i)=1
  enddo

  term(1)=weight_k


  do jpol=1,3
    do ipol=1,3
      DO i=1,num_wann
        DO j=1,num_wann
          DO l=1,num_wann
            DO m=1,num_wann
              chi_chi(i,j,l,m,ipol,jpol)=chi_int(i,j,ipol)*chi_int(l,m,jpol)
              chiq_chi(i,j,l,m,ipol,jpol)=chi_int_q(i,j,ipol)*chi_int(l,m,jpol)
              chiminusq_chi(i,j,l,m,ipol,jpol)=chi_int_minusq(i,j,ipol)*chi_int(l,m,jpol)
            enddo
          enddo
        enddo
      enddo
    enddo
  enddo


  ind_band=0
  DO i=1,num_wann
    DO j=1,num_wann
      DO l=1,num_wann
        DO m=1,num_wann

          ind_band=ind_band+1

          iterm = ifermi_k(m) * (1 - ifermi_k(l)) *  (1 - ifermi_q(j)) * (1 - ifermi_k(i))
          if(iterm.ne.0) then

            DO iomega = 1, size(laser_freq_lst(:))
              DO idelta = 1, size(laser_broad_lst(:))
                if(raman_type.eq."carbon")&
                  laser_broad_lst(idelta) = 0.040916d0 * (laser_freq_lst(iomega)/2.d0 - 0.1645d0) * factgamma

                !!! LORENZO : I perform the calculation for different values of delta between
                !               the value given by Pedro's formula and two times this value.
                !               Notice that in this case we must have laser_nbroad > 1.
                !               I have to do this for all the 8 diagrams below.

                !   laser_broad_lst(idelta) = 0.040916d0 * (laser_freq_lst(iomega)/2.d0 -0.1645d0)  * (2. + (idelta-1) / real(laser_nbroad-1,dp))

                term(2)=term(1)/cmplx(eig_int(l)-eig_int(m)-laser_freq_lst(iomega),-laser_broad_lst(idelta)) 
                do inu=minmodes,nmodes                 

                  term(3)=term(2)/cmplx(eig_int_q(j)-eig_int(m)-laser_freq_lst(iomega)+omega_ph(inu),-laser_broad_lst(idelta))
                  do imu=minmodes,nmodes

                    term(4)=term(3)/cmplx(eig_int(i) - eig_int(m) - laser_freq_lst(iomega) +&
                      omega_ph(inu) + omega_ph_minus(imu), -laser_broad_lst(idelta))


                    Kmat_xx(iomega,idelta,1,ind_band,imu,inu) = Kmat_xx(iomega,idelta,1,ind_band,imu,inu) + &
                      chi_chi(m,i,l,m,1,1) *  conjg(g_mu(j,i,imu)) * g_mu(j,l,inu) * term(4)
                    !! chi_int(m,i,1) *  conjg(g_mu(j,i,imu)) * g_mu(j,l,inu) * chi_int(l,m,1)  * term(4) 

                    Kmat_xy(iomega,idelta,1,ind_band,imu,inu) = Kmat_xy(iomega,idelta,1,ind_band,imu,inu) + &
                      chi_chi(m,i,l,m,2,1) *  conjg(g_mu(j,i,imu)) * g_mu(j,l,inu) *  term(4)
                    ! chi_int(m,i,2) *  conjg(g_mu(j,i,imu)) * g_mu(j,l,inu) * chi_int(l,m,1)  * term(4)

                    Kmat_xz(iomega,idelta,1,ind_band,imu,inu) = Kmat_xz(iomega,idelta,1,ind_band,imu,inu) + &
                      chi_chi(m,i,l,m,3,1) *  conjg(g_mu(j,i,imu)) * g_mu(j,l,inu) *  term(4)
                    ! chi_int(m,i,3) *  conjg(g_mu(j,i,imu)) * g_mu(j,l,inu) * chi_int(l,m,1)  * term(4)

                    Kmat_yx(iomega,idelta,1,ind_band,imu,inu) = Kmat_yx(iomega,idelta,1,ind_band,imu,inu) + &
                      chi_chi(m,i,l,m,1,2) *  conjg(g_mu(j,i,imu)) * g_mu(j,l,inu) *  term(4)                                
                    ! chi_int(m,i,1) *  conjg(g_mu(j,i,imu)) * g_mu(j,l,inu) * chi_int(l,m,2)  * term(4)

                    Kmat_yy(iomega,idelta,1,ind_band,imu,inu) = Kmat_yy(iomega,idelta,1,ind_band,imu,inu) + &
                      chi_chi(m,i,l,m,2,2) *  conjg(g_mu(j,i,imu)) * g_mu(j,l,inu) *  term(4)
                    ! chi_int(m,i,2) *  conjg(g_mu(j,i,imu)) * g_mu(j,l,inu) * chi_int(l,m,2)  * term(4)

                    Kmat_yz(iomega,idelta,1,ind_band,imu,inu) = Kmat_yz(iomega,idelta,1,ind_band,imu,inu) + &
                      chi_chi(m,i,l,m,3,2) *  conjg(g_mu(j,i,imu)) * g_mu(j,l,inu) *  term(4)
                    ! chi_int(m,i,3) *  conjg(g_mu(j,i,imu)) * g_mu(j,l,inu) * chi_int(l,m,2)  * term(4)

                    Kmat_zx(iomega,idelta,1,ind_band,imu,inu) = Kmat_zx(iomega,idelta,1,ind_band,imu,inu) + &
                      chi_chi(m,i,l,m,1,3) *  conjg(g_mu(j,i,imu)) * g_mu(j,l,inu) *  term(4)
                    ! chi_int(m,i,1) *  conjg(g_mu(j,i,imu)) * g_mu(j,l,inu) * chi_int(l,m,3)  * term(4)

                    Kmat_zy(iomega,idelta,1,ind_band,imu,inu) = Kmat_zy(iomega,idelta,1,ind_band,imu,inu) + &
                      chi_chi(m,i,l,m,2,3) *  conjg(g_mu(j,i,imu)) * g_mu(j,l,inu) *  term(4)
                    ! chi_int(m,i,2) *  conjg(g_mu(j,i,imu)) * g_mu(j,l,inu) * chi_int(l,m,3)  * term(4)

                    Kmat_zz(iomega,idelta,1,ind_band,imu,inu) = Kmat_zz(iomega,idelta,1,ind_band,imu,inu) + &
                      chi_chi(m,i,l,m,3,3) *  conjg(g_mu(j,i,imu)) * g_mu(j,l,inu) *  term(4)
                    ! chi_int(m,i,3) *  conjg(g_mu(j,i,imu)) * g_mu(j,l,inu) * chi_int(l,m,3)  * term(4)
                  enddo
                enddo
              enddo
            enddo


          endif

          iterm=ifermi_k(m) * (1 - ifermi_k(l)) *  (1 - ifermi_minusq(j)) * (1 - ifermi_k(i))
          if(iterm.ne.0) then

            DO iomega = 1, size(laser_freq_lst(:))
              DO idelta = 1, size(laser_broad_lst(:))

                if(raman_type.eq."carbon")&
                  laser_broad_lst(idelta) = 0.040916d0 * (laser_freq_lst(iomega)/2.d0 - 0.1645d0) * factgamma
                !      laser_broad_lst(idelta) = 0.040916d0 * (laser_freq_lst(iomega)/2.d0 -0.1645d0)  * (2. + (idelta-1) / real(laser_nbroad-1,dp))

                term(2)=term(1)/cmplx((eig_int(l)-eig_int(m)-laser_freq_lst(iomega)),-laser_broad_lst(idelta))
                do imu=minmodes,nmodes
                  term(3)=term(2)/cmplx((eig_int_minusq(j) - eig_int(m) - laser_freq_lst(iomega) +&
                    omega_ph_minus(imu)), - laser_broad_lst(idelta))
                  do inu=minmodes,nmodes
                    term(4)=term(3)/cmplx(eig_int(i) - eig_int(m) - laser_freq_lst(iomega) +&
                      omega_ph(inu) + omega_ph_minus(imu), -laser_broad_lst(idelta))



                    Kmat_xx(iomega,idelta,2,ind_band,imu,inu) = Kmat_xx(iomega,idelta,2,ind_band,imu,inu) + &
                      chi_chi(m,i,l,m,1,1)*conjg(g_mu_minus(j,i,inu)) * g_mu_minus(j,l,imu)* term(4)
                    ! chi_int(m,i,1) * conjg(g_mu_minus(j,i,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,1)  * term(4)

                    Kmat_xy(iomega,idelta,2,ind_band,imu,inu) = Kmat_xy(iomega,idelta,2,ind_band,imu,inu) + &
                      chi_chi(m,i,l,m,2,1)*conjg(g_mu_minus(j,i,inu)) * g_mu_minus(j,l,imu)* term(4)
                    ! chi_int(m,i,2) * conjg(g_mu_minus(j,i,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,1)  * term(4)

                    Kmat_xz(iomega,idelta,2,ind_band,imu,inu) = Kmat_xz(iomega,idelta,2,ind_band,imu,inu) + &
                      chi_chi(m,i,l,m,3,1)*conjg(g_mu_minus(j,i,inu)) * g_mu_minus(j,l,imu)* term(4)
                    ! chi_int(m,i,3) * conjg(g_mu_minus(j,i,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,1)  * term(4)

                    Kmat_yx(iomega,idelta,2,ind_band,imu,inu) = Kmat_yx(iomega,idelta,2,ind_band,imu,inu) + &
                      chi_chi(m,i,l,m,1,2)*conjg(g_mu_minus(j,i,inu)) * g_mu_minus(j,l,imu)* term(4)
                    ! chi_int(m,i,1) * conjg(g_mu_minus(j,i,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,2)  * term(4)

                    Kmat_yy(iomega,idelta,2,ind_band,imu,inu) = Kmat_yy(iomega,idelta,2,ind_band,imu,inu) + &
                      chi_chi(m,i,l,m,2,2)*conjg(g_mu_minus(j,i,inu)) * g_mu_minus(j,l,imu)* term(4)
                    ! chi_int(m,i,2) * conjg(g_mu_minus(j,i,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,2)  * term(4)

                    Kmat_yz(iomega,idelta,2,ind_band,imu,inu) = Kmat_yz(iomega,idelta,2,ind_band,imu,inu) + &
                      chi_chi(m,i,l,m,3,2)*conjg(g_mu_minus(j,i,inu)) * g_mu_minus(j,l,imu)* term(4)
                    ! chi_int(m,i,3) * conjg(g_mu_minus(j,i,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,2)  * term(4)

                    Kmat_zx(iomega,idelta,2,ind_band,imu,inu) = Kmat_zx(iomega,idelta,2,ind_band,imu,inu) + &
                      chi_chi(m,i,l,m,1,3)*conjg(g_mu_minus(j,i,inu)) * g_mu_minus(j,l,imu)* term(4)
                    ! chi_int(m,i,1) * conjg(g_mu_minus(j,i,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,3)  * term(4)

                    Kmat_zy(iomega,idelta,2,ind_band,imu,inu) = Kmat_zy(iomega,idelta,2,ind_band,imu,inu) + &
                      chi_chi(m,i,l,m,2,3)*conjg(g_mu_minus(j,i,inu)) * g_mu_minus(j,l,imu)* term(4)
                    ! chi_int(m,i,2) * conjg(g_mu_minus(j,i,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,3)  * term(4)

                    Kmat_zz(iomega,idelta,2,ind_band,imu,inu) = Kmat_zz(iomega,idelta,2,ind_band,imu,inu) + &
                      chi_chi(m,i,l,m,3,3)*conjg(g_mu_minus(j,i,inu)) * g_mu_minus(j,l,imu)* term(4)
                    ! chi_int(m,i,3) * conjg(g_mu_minus(j,i,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,3)  * term(4)

                  enddo
                enddo
              enddo
            enddo
          endif

          iterm =ifermi_k(m) *  (1 - ifermi_k(l)) * ifermi_q(j) *  ifermi_k(i)
          if(iterm.ne.0) then

            DO iomega = 1, size(laser_freq_lst(:))
              DO idelta = 1, size(laser_broad_lst(:))
                if(raman_type.eq."carbon")&
                  laser_broad_lst(idelta) = 0.040916d0 * (laser_freq_lst(iomega)/2.d0 - 0.1645d0) * factgamma
                !      laser_broad_lst(idelta) = 0.040916d0 * (laser_freq_lst(iomega)/2.d0 -0.1645d0)  * (2. + (idelta-1) / real(laser_nbroad-1,dp))

                term(2)=term(1)/cmplx(eig_int(l)-eig_int(m)-laser_freq_lst(iomega),- laser_broad_lst(idelta)) 
                do imu=minmodes,nmodes
                  term(3)=term(2)/cmplx(eig_int(l) - eig_int_q(j) - laser_freq_lst(iomega) + omega_ph_minus(imu), -laser_broad_lst(idelta))
                  do inu=minmodes,nmodes
                    term(4)=term(3)/ cmplx(eig_int(l) - eig_int(i) - laser_freq_lst(iomega) +&
                      omega_ph_minus(imu) + omega_ph(inu), -laser_broad_lst(idelta))



                    Kmat_xx(iomega,idelta,3,ind_band,imu,inu) = Kmat_xx(iomega,idelta,3,ind_band,imu,inu) + &
                      chi_chi(i,l,l,m,1,1)* g_mu(j,i,inu) *  conjg(g_mu(j,m,imu)) * term(4)
                    ! chi_int(i,l,1) * g_mu(j,i,inu) *  conjg(g_mu(j,m,imu)) * chi_int(l,m,1)  * term(4)

                    Kmat_xy(iomega,idelta,3,ind_band,imu,inu) = Kmat_xy(iomega,idelta,3,ind_band,imu,inu) + &
                      chi_chi(i,l,l,m,2,1)* g_mu(j,i,inu) *  conjg(g_mu(j,m,imu)) * term(4)
                    ! chi_int(i,l,2) * g_mu(j,i,inu) *  conjg(g_mu(j,m,imu)) * chi_int(l,m,1)  * term(4)

                    Kmat_xz(iomega,idelta,3,ind_band,imu,inu) = Kmat_xz(iomega,idelta,3,ind_band,imu,inu) + &
                      chi_chi(i,l,l,m,3,1)* g_mu(j,i,inu) *  conjg(g_mu(j,m,imu)) * term(4)
                    ! chi_int(i,l,3) * g_mu(j,i,inu) *  conjg(g_mu(j,m,imu)) * chi_int(l,m,1)  * term(4)

                    Kmat_yx(iomega,idelta,3,ind_band,imu,inu) = Kmat_yx(iomega,idelta,3,ind_band,imu,inu) + &
                      chi_chi(i,l,l,m,1,2)* g_mu(j,i,inu) *  conjg(g_mu(j,m,imu)) * term(4)
                    ! chi_int(i,l,1) * g_mu(j,i,inu) *  conjg(g_mu(j,m,imu)) * chi_int(l,m,2)  * term(4)

                    Kmat_yy(iomega,idelta,3,ind_band,imu,inu) = Kmat_yy(iomega,idelta,3,ind_band,imu,inu) + & 
                      chi_chi(i,l,l,m,2,2)* g_mu(j,i,inu) *  conjg(g_mu(j,m,imu)) * term(4)
                    ! chi_int(i,l,2) * g_mu(j,i,inu) *  conjg(g_mu(j,m,imu)) * chi_int(l,m,2)  * term(4)

                    Kmat_yz(iomega,idelta,3,ind_band,imu,inu) = Kmat_yz(iomega,idelta,3,ind_band,imu,inu) + &
                      chi_chi(i,l,l,m,3,2)* g_mu(j,i,inu) *  conjg(g_mu(j,m,imu)) * term(4)
                    ! chi_int(i,l,3) * g_mu(j,i,inu) *  conjg(g_mu(j,m,imu)) * chi_int(l,m,2)  * term(4)

                    Kmat_zx(iomega,idelta,3,ind_band,imu,inu) = Kmat_zx(iomega,idelta,3,ind_band,imu,inu) + &
                      chi_chi(i,l,l,m,1,3)* g_mu(j,i,inu) *  conjg(g_mu(j,m,imu)) * term(4)
                    ! chi_int(i,l,1) * g_mu(j,i,inu) *  conjg(g_mu(j,m,imu)) * chi_int(l,m,3)  * term(4)

                    Kmat_zy(iomega,idelta,3,ind_band,imu,inu) = Kmat_zy(iomega,idelta,3,ind_band,imu,inu) + &
                      chi_chi(i,l,l,m,2,3)* g_mu(j,i,inu) *  conjg(g_mu(j,m,imu)) * term(4)
                    ! chi_int(i,l,2) * g_mu(j,i,inu) *  conjg(g_mu(j,m,imu)) * chi_int(l,m,3)  * term(4)

                    Kmat_zz(iomega,idelta,3,ind_band,imu,inu) = Kmat_zz(iomega,idelta,3,ind_band,imu,inu) + &
                      chi_chi(i,l,l,m,3,3)* g_mu(j,i,inu) *  conjg(g_mu(j,m,imu)) * term(4)
                    ! chi_int(i,l,3) * g_mu(j,i,inu) *  conjg(g_mu(j,m,imu)) * chi_int(l,m,3)  * term(4)

                  enddo
                enddo
              enddo
            enddo
          endif

          iterm =ifermi_k(m) *  (1 - ifermi_k(l)) * ifermi_minusq(j) *  ifermi_k(i)
          if(iterm.ne.0) then
            DO iomega = 1, size(laser_freq_lst(:))
              DO idelta = 1, size(laser_broad_lst(:))
                if(raman_type.eq."carbon")&
                  laser_broad_lst(idelta) = 0.040916d0 * (laser_freq_lst(iomega)/2.d0 - 0.1645d0) * factgamma


                term(2)=term(1)/cmplx(eig_int(l)-eig_int(m)-laser_freq_lst(iomega),- laser_broad_lst(idelta))
                do inu=minmodes,nmodes
                  term(3)=term(2)/cmplx(eig_int(l) - eig_int_minusq(j) - laser_freq_lst(iomega) + omega_ph(inu), -laser_broad_lst(idelta))
                  do imu=minmodes,nmodes
                    term(4)=term(3)/cmplx(eig_int(l) - eig_int(i) - laser_freq_lst(iomega) +&
                      omega_ph_minus(imu) + omega_ph(inu), -laser_broad_lst(idelta))



                    Kmat_xx(iomega,idelta,4,ind_band,imu,inu) = Kmat_xx(iomega,idelta,4,ind_band,imu,inu) + &
                      chi_chi(i,l,l,m,1,1)* g_mu_minus(j,i,imu) *  conjg(g_mu_minus(j,m,inu)) * term(4)
                    ! chi_int(i,l,1) * g_mu_minus(j,i,imu) *  conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,1)  * term(4)

                    Kmat_xy(iomega,idelta,4,ind_band,imu,inu) = Kmat_xy(iomega,idelta,4,ind_band,imu,inu) + &
                      chi_chi(i,l,l,m,2,1)* g_mu_minus(j,i,imu) *  conjg(g_mu_minus(j,m,inu)) * term(4)
                    ! chi_int(i,l,2) * g_mu_minus(j,i,imu) *  conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,1)  * term(4)

                    Kmat_xz(iomega,idelta,4,ind_band,imu,inu) = Kmat_xz(iomega,idelta,4,ind_band,imu,inu) + &
                      chi_chi(i,l,l,m,3,1)* g_mu_minus(j,i,imu) *  conjg(g_mu_minus(j,m,inu)) * term(4)
                    ! chi_int(i,l,3) * g_mu_minus(j,i,imu) *  conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,1)  * term(4)

                    Kmat_yx(iomega,idelta,4,ind_band,imu,inu) = Kmat_yx(iomega,idelta,4,ind_band,imu,inu) + &
                      chi_chi(i,l,l,m,1,2)* g_mu_minus(j,i,imu) *  conjg(g_mu_minus(j,m,inu)) * term(4)
                    ! chi_int(i,l,1) * g_mu_minus(j,i,imu) *  conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,2)  * term(4)

                    Kmat_yy(iomega,idelta,4,ind_band,imu,inu) = Kmat_yy(iomega,idelta,4,ind_band,imu,inu) + &
                      chi_chi(i,l,l,m,2,2)* g_mu_minus(j,i,imu) *  conjg(g_mu_minus(j,m,inu)) * term(4)
                    ! chi_int(i,l,2) * g_mu_minus(j,i,imu) *  conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,2)  * term(4)

                    Kmat_yz(iomega,idelta,4,ind_band,imu,inu) = Kmat_yz(iomega,idelta,4,ind_band,imu,inu) + &
                      chi_chi(i,l,l,m,3,2)* g_mu_minus(j,i,imu) *  conjg(g_mu_minus(j,m,inu)) * term(4)
                    ! chi_int(i,l,3) * g_mu_minus(j,i,imu) *  conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,2)  * term(4)

                    Kmat_zx(iomega,idelta,4,ind_band,imu,inu) = Kmat_zx(iomega,idelta,4,ind_band,imu,inu) + &
                      chi_chi(i,l,l,m,1,3)* g_mu_minus(j,i,imu) *  conjg(g_mu_minus(j,m,inu)) * term(4)
                    ! chi_int(i,l,1) * g_mu_minus(j,i,imu) *  conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,3)  * term(4)

                    Kmat_zy(iomega,idelta,4,ind_band,imu,inu) = Kmat_zy(iomega,idelta,4,ind_band,imu,inu) + &
                      chi_chi(i,l,l,m,2,3)* g_mu_minus(j,i,imu) *  conjg(g_mu_minus(j,m,inu)) * term(4)
                    ! chi_int(i,l,2) * g_mu_minus(j,i,imu) *  conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,3)  * term(4)

                    Kmat_zz(iomega,idelta,4,ind_band,imu,inu) = Kmat_zz(iomega,idelta,4,ind_band,imu,inu) + &
                      chi_chi(i,l,l,m,3,3)* g_mu_minus(j,i,imu) *  conjg(g_mu_minus(j,m,inu)) * term(4)
                    ! chi_int(i,l,3) * g_mu_minus(j,i,imu) *  conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,3)  * term(4)

                  enddo
                enddo
              enddo
            enddo
          endif

          iterm = ifermi_k(m) *  (1 - ifermi_k(l)) * (1 -ifermi_q(j)) * ifermi_q(i)
          if(iterm.ne.0) then


            DO iomega = 1, size(laser_freq_lst(:))
              DO idelta = 1, size(laser_broad_lst(:))
                if(raman_type.eq."carbon")&
                  laser_broad_lst(idelta) = 0.040916d0 * (laser_freq_lst(iomega)/2.d0 - 0.1645d0) * factgamma
                ! laser_broad_lst(idelta) = 0.040916d0 * (laser_freq_lst(iomega)/2.d0 -0.1645d0)  * (2. + (idelta-1) / real(laser_nbroad-1,dp))


                term(2)=term(1)/cmplx(eig_int(l)-eig_int(m)-laser_freq_lst(iomega),- laser_broad_lst(idelta))
                do inu=minmodes,nmodes
                  term(3)=term(2)/cmplx(eig_int_q(j) - eig_int(m) - laser_freq_lst(iomega) + omega_ph(inu), -laser_broad_lst(idelta))
                  do imu=minmodes,nmodes
                    term(4)=term(3)/cmplx(eig_int_q(j) - eig_int_q(i) - laser_freq_lst(iomega) +&
                      omega_ph_minus(imu) + omega_ph(inu), -laser_broad_lst(idelta))



                    Kmat_xx(iomega,idelta,5,ind_band,imu,inu) = Kmat_xx(iomega,idelta,5,ind_band,imu,inu) - &
                      chiq_chi(i,j,l,m,1,1) * conjg(g_mu(i,m,imu)) * g_mu(j,l,inu) * term(4)
                    ! chi_int_q(i,j,1)  * conjg(g_mu(i,m,imu)) * g_mu(j,l,inu) * chi_int(l,m,1)  * term(4)

                    Kmat_xy(iomega,idelta,5,ind_band,imu,inu) = Kmat_xy(iomega,idelta,5,ind_band,imu,inu) - &
                      chiq_chi(i,j,l,m,2,1) * conjg(g_mu(i,m,imu)) * g_mu(j,l,inu) * term(4)
                    ! chi_int_q(i,j,2)  * conjg(g_mu(i,m,imu)) * g_mu(j,l,inu) * chi_int(l,m,1)  * term(4)

                    Kmat_xz(iomega,idelta,5,ind_band,imu,inu) = Kmat_xz(iomega,idelta,5,ind_band,imu,inu) - &
                      chiq_chi(i,j,l,m,3,1) * conjg(g_mu(i,m,imu)) * g_mu(j,l,inu) * term(4)
                    ! chi_int_q(i,j,3)  * conjg(g_mu(i,m,imu)) * g_mu(j,l,inu) * chi_int(l,m,1)  * term(4)

                    Kmat_yx(iomega,idelta,5,ind_band,imu,inu) = Kmat_yx(iomega,idelta,5,ind_band,imu,inu) - &
                      chiq_chi(i,j,l,m,1,2) * conjg(g_mu(i,m,imu)) * g_mu(j,l,inu) * term(4)
                    ! chi_int_q(i,j,1)  * conjg(g_mu(i,m,imu)) * g_mu(j,l,inu) * chi_int(l,m,2)  * term(4)

                    Kmat_yy(iomega,idelta,5,ind_band,imu,inu) = Kmat_yy(iomega,idelta,5,ind_band,imu,inu) - &
                      chiq_chi(i,j,l,m,2,2) * conjg(g_mu(i,m,imu)) * g_mu(j,l,inu) * term(4)
                    ! chi_int_q(i,j,2)  * conjg(g_mu(i,m,imu)) * g_mu(j,l,inu) * chi_int(l,m,2)  * term(4)

                    Kmat_yz(iomega,idelta,5,ind_band,imu,inu) = Kmat_yz(iomega,idelta,5,ind_band,imu,inu) - & 
                      chiq_chi(i,j,l,m,3,2) * conjg(g_mu(i,m,imu)) * g_mu(j,l,inu) * term(4)
                    ! chi_int_q(i,j,3)  * conjg(g_mu(i,m,imu)) * g_mu(j,l,inu) * chi_int(l,m,2)  * term(4)

                    Kmat_zx(iomega,idelta,5,ind_band,imu,inu) = Kmat_zx(iomega,idelta,5,ind_band,imu,inu) - &
                      chiq_chi(i,j,l,m,1,3) * conjg(g_mu(i,m,imu)) * g_mu(j,l,inu) * term(4)
                    ! chi_int_q(i,j,1)  * conjg(g_mu(i,m,imu)) * g_mu(j,l,inu) * chi_int(l,m,3)  * term(4)

                    Kmat_zy(iomega,idelta,5,ind_band,imu,inu) = Kmat_zy(iomega,idelta,5,ind_band,imu,inu) - &
                      chiq_chi(i,j,l,m,2,3) * conjg(g_mu(i,m,imu)) * g_mu(j,l,inu) * term(4)
                    ! chi_int_q(i,j,2)  * conjg(g_mu(i,m,imu)) * g_mu(j,l,inu) * chi_int(l,m,3)  * term(4)

                    Kmat_zz(iomega,idelta,5,ind_band,imu,inu) = Kmat_zz(iomega,idelta,5,ind_band,imu,inu) - &
                      chiq_chi(i,j,l,m,3,3) * conjg(g_mu(i,m,imu)) * g_mu(j,l,inu) * term(4)
                    ! chi_int_q(i,j,3)  * conjg(g_mu(i,m,imu)) * g_mu(j,l,inu) * chi_int(l,m,3)  * term(4)

                  enddo
                enddo
              enddo
            enddo
          endif
          !----
          iterm =ifermi_k(m) *  (1 - ifermi_k(l)) * (1 -ifermi_minusq(j)) * ifermi_minusq(i)
          if(iterm.ne.0) then

            DO iomega = 1, size(laser_freq_lst(:))
              DO idelta = 1, size(laser_broad_lst(:))

                if(raman_type.eq."carbon")&
                  laser_broad_lst(idelta) = 0.040916d0 * (laser_freq_lst(iomega)/2.d0 - 0.1645d0) * factgamma
                !     laser_broad_lst(idelta) = 0.040916d0 * (laser_freq_lst(iomega)/2.d0 -0.1645d0)  * (2. + (idelta-1) / real(laser_nbroad-1,dp))


                term(2)=term(1)/cmplx(eig_int(l)-eig_int(m)-laser_freq_lst(iomega),- laser_broad_lst(idelta))
                do imu=minmodes,nmodes
                  term(3)=term(2)/cmplx(eig_int_minusq(j) - eig_int(m) - laser_freq_lst(iomega) + omega_ph_minus(imu), -laser_broad_lst(idelta))
                  do inu=minmodes,nmodes
                    term(4)=term(3)/cmplx(eig_int_minusq(j) - eig_int_minusq(i) - laser_freq_lst(iomega) +&
                      omega_ph_minus(imu) + omega_ph(inu), -laser_broad_lst(idelta))




                    Kmat_xx(iomega,idelta,6,ind_band,imu,inu) = Kmat_xx(iomega,idelta,6,ind_band,imu,inu) - &
                      chiminusq_chi(i,j,l,m,1,1) * conjg(g_mu_minus(i,m,inu)) * g_mu_minus(j,l,imu) * term(4)
                    ! chi_int_minusq(i,j,1)  * conjg(g_mu_minus(i,m,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,1)  * term(4)

                    Kmat_xy(iomega,idelta,6,ind_band,imu,inu) = Kmat_xy(iomega,idelta,6,ind_band,imu,inu) - &
                      chiminusq_chi(i,j,l,m,2,1) * conjg(g_mu_minus(i,m,inu)) * g_mu_minus(j,l,imu) * term(4)
                    ! chi_int_minusq(i,j,2)  * conjg(g_mu_minus(i,m,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,1)  * term(4)

                    Kmat_xz(iomega,idelta,6,ind_band,imu,inu) = Kmat_xz(iomega,idelta,6,ind_band,imu,inu) - &
                      chiminusq_chi(i,j,l,m,3,1) * conjg(g_mu_minus(i,m,inu)) * g_mu_minus(j,l,imu) * term(4)
                    ! chi_int_minusq(i,j,3)  * conjg(g_mu_minus(i,m,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,1)  * term(4)

                    Kmat_yx(iomega,idelta,6,ind_band,imu,inu) = Kmat_yx(iomega,idelta,6,ind_band,imu,inu) - &
                      chiminusq_chi(i,j,l,m,1,2) * conjg(g_mu_minus(i,m,inu)) * g_mu_minus(j,l,imu) * term(4)
                    ! chi_int_minusq(i,j,1)  * conjg(g_mu_minus(i,m,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,2)  * term(4)

                    Kmat_yy(iomega,idelta,6,ind_band,imu,inu) = Kmat_yy(iomega,idelta,6,ind_band,imu,inu) - &
                      chiminusq_chi(i,j,l,m,2,2) * conjg(g_mu_minus(i,m,inu)) * g_mu_minus(j,l,imu) * term(4)
                    ! chi_int_minusq(i,j,2)  * conjg(g_mu_minus(i,m,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,2)  * term(4)

                    Kmat_yz(iomega,idelta,6,ind_band,imu,inu) = Kmat_yz(iomega,idelta,6,ind_band,imu,inu) - &
                      chiminusq_chi(i,j,l,m,3,2) * conjg(g_mu_minus(i,m,inu)) * g_mu_minus(j,l,imu) * term(4)
                    ! chi_int_minusq(i,j,3)  * conjg(g_mu_minus(i,m,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,2)  * term(4)

                    Kmat_zx(iomega,idelta,6,ind_band,imu,inu) = Kmat_zx(iomega,idelta,6,ind_band,imu,inu) - &
                      chiminusq_chi(i,j,l,m,1,3) * conjg(g_mu_minus(i,m,inu)) * g_mu_minus(j,l,imu) * term(4)
                    ! chi_int_minusq(i,j,1)  * conjg(g_mu_minus(i,m,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,3)  * term(4)

                    Kmat_zy(iomega,idelta,6,ind_band,imu,inu) = Kmat_zy(iomega,idelta,6,ind_band,imu,inu) - &
                      chiminusq_chi(i,j,l,m,2,3) * conjg(g_mu_minus(i,m,inu)) * g_mu_minus(j,l,imu) * term(4)
                    ! chi_int_minusq(i,j,2)  * conjg(g_mu_minus(i,m,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,3)  * term(4)

                    Kmat_zz(iomega,idelta,6,ind_band,imu,inu) = Kmat_zz(iomega,idelta,6,ind_band,imu,inu) - &
                      chiminusq_chi(i,j,l,m,3,3) * conjg(g_mu_minus(i,m,inu)) * g_mu_minus(j,l,imu) * term(4)
                    ! chi_int_minusq(i,j,3)  * conjg(g_mu_minus(i,m,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,3)  * term(4)

                  enddo
                enddo
              enddo
            enddo

          endif


          iterm = ifermi_k(m) *  (1 - ifermi_k(l)) * ifermi_q(j) * (1 -ifermi_q(i))
          if(iterm.ne.0) then

            DO iomega = 1, size(laser_freq_lst(:))
              DO idelta = 1, size(laser_broad_lst(:))
                laser_broad_lst(idelta) = 0.040916d0 * (laser_freq_lst(iomega)/2.d0 - 0.1645d0) * factgamma
                !  laser_broad_lst(idelta) = 0.040916d0 * (laser_freq_lst(iomega)/2.d0 -0.1645d0)  * (2. + (idelta-1) / real(laser_nbroad-1,dp))



                term(2)=term(1)/cmplx((eig_int(l)-eig_int(m)-laser_freq_lst(iomega)),- laser_broad_lst(idelta))
                do imu=minmodes,nmodes
                  term(3)=term(2)/cmplx(eig_int(l) - eig_int_q(j) - laser_freq_lst(iomega) + omega_ph_minus(imu), -laser_broad_lst(idelta))
                  do inu=minmodes,nmodes
                    term(4)=term(3)/cmplx(eig_int_q(i) - eig_int_q(j) - laser_freq_lst(iomega) +&
                      omega_ph_minus(imu) + omega_ph(inu), -laser_broad_lst(idelta))



                    Kmat_xx(iomega,idelta,7,ind_band,imu,inu) = Kmat_xx(iomega,idelta,7,ind_band,imu,inu) - &
                      chiq_chi(j,i,l,m,1,1) * g_mu(i,l,inu) * conjg(g_mu(j,m,imu))  * term(4)
                    ! chi_int_q(j,i,1) * g_mu(i,l,inu) * conjg(g_mu(j,m,imu)) * chi_int(l,m,1)  * term(4)

                    Kmat_xy(iomega,idelta,7,ind_band,imu,inu) = Kmat_xy(iomega,idelta,7,ind_band,imu,inu) - &
                      chiq_chi(j,i,l,m,2,1) * g_mu(i,l,inu) * conjg(g_mu(j,m,imu))  * term(4)
                    ! chi_int_q(j,i,2) * g_mu(i,l,inu) * conjg(g_mu(j,m,imu)) * chi_int(l,m,1)  * term(4)

                    Kmat_xz(iomega,idelta,7,ind_band,imu,inu) = Kmat_xz(iomega,idelta,7,ind_band,imu,inu) - &
                      chiq_chi(j,i,l,m,3,1) * g_mu(i,l,inu) * conjg(g_mu(j,m,imu))  * term(4)
                    ! chi_int_q(j,i,3) * g_mu(i,l,inu) * conjg(g_mu(j,m,imu)) * chi_int(l,m,1)  * term(4)

                    Kmat_yx(iomega,idelta,7,ind_band,imu,inu) = Kmat_yx(iomega,idelta,7,ind_band,imu,inu) - &
                      chiq_chi(j,i,l,m,1,2) * g_mu(i,l,inu) * conjg(g_mu(j,m,imu))  * term(4)
                    ! chi_int_q(j,i,1) * g_mu(i,l,inu) * conjg(g_mu(j,m,imu)) * chi_int(l,m,2)  * term(4)

                    Kmat_yy(iomega,idelta,7,ind_band,imu,inu) = Kmat_yy(iomega,idelta,7,ind_band,imu,inu) - &
                      chiq_chi(j,i,l,m,2,2) * g_mu(i,l,inu) * conjg(g_mu(j,m,imu))  * term(4)
                    ! chi_int_q(j,i,2) * g_mu(i,l,inu) * conjg(g_mu(j,m,imu)) * chi_int(l,m,2)  * term(4)

                    Kmat_yz(iomega,idelta,7,ind_band,imu,inu) = Kmat_yz(iomega,idelta,7,ind_band,imu,inu) - &
                      chiq_chi(j,i,l,m,3,2) * g_mu(i,l,inu) * conjg(g_mu(j,m,imu))  * term(4)
                    ! chi_int_q(j,i,3) * g_mu(i,l,inu) * conjg(g_mu(j,m,imu)) * chi_int(l,m,2)  * term(4)

                    Kmat_zx(iomega,idelta,7,ind_band,imu,inu) = Kmat_zx(iomega,idelta,7,ind_band,imu,inu) - &
                      chiq_chi(j,i,l,m,1,3) * g_mu(i,l,inu) * conjg(g_mu(j,m,imu))  * term(4)
                    ! chi_int_q(j,i,1) * g_mu(i,l,inu) * conjg(g_mu(j,m,imu)) * chi_int(l,m,3)  * term(4)

                    Kmat_zy(iomega,idelta,7,ind_band,imu,inu) = Kmat_zy(iomega,idelta,7,ind_band,imu,inu) - &
                      chiq_chi(j,i,l,m,2,3) * g_mu(i,l,inu) * conjg(g_mu(j,m,imu))  * term(4)
                    ! chi_int_q(j,i,2) * g_mu(i,l,inu) * conjg(g_mu(j,m,imu)) * chi_int(l,m,3)  * term(4)

                    Kmat_zz(iomega,idelta,7,ind_band,imu,inu) = Kmat_zz(iomega,idelta,7,ind_band,imu,inu) - &
                      chiq_chi(j,i,l,m,3,3) * g_mu(i,l,inu) * conjg(g_mu(j,m,imu))  * term(4)
                    ! chi_int_q(j,i,3) * g_mu(i,l,inu) * conjg(g_mu(j,m,imu)) * chi_int(l,m,3)  * term(4)

                  enddo
                enddo
              enddo
            enddo


          endif

          iterm = ifermi_k(m) *  (1 - ifermi_k(l)) * ifermi_minusq(j) * (1 -ifermi_minusq(i))
          if(iterm.ne.0) then

            DO iomega = 1, size(laser_freq_lst(:))
              DO idelta = 1, size(laser_broad_lst(:))
                laser_broad_lst(idelta) = 0.040916d0 * (laser_freq_lst(iomega)/2.d0 - 0.1645d0) * factgamma
                !  laser_broad_lst(idelta) = 0.040916d0 * (laser_freq_lst(iomega)/2.d0 -0.1645d0)  * (2. + (idelta-1) / real(laser_nbroad-1,dp))



                term(2)=term(1)/cmplx(eig_int(l)-eig_int(m)-laser_freq_lst(iomega),- laser_broad_lst(idelta))
                do inu=minmodes,nmodes
                  term(3)=term(2)/cmplx(eig_int(l) - eig_int_minusq(j) - laser_freq_lst(iomega) + omega_ph(inu), -laser_broad_lst(idelta))
                  do imu=minmodes,nmodes
                    term(4)=term(3)/cmplx(eig_int_minusq(i) - eig_int_minusq(j) - laser_freq_lst(iomega) +&
                      omega_ph_minus(imu) + omega_ph(inu), -laser_broad_lst(idelta))



                    Kmat_xx(iomega,idelta,8,ind_band,imu,inu) = Kmat_xx(iomega,idelta,8,ind_band,imu,inu) - &
                      chi_int_minusq(j,i,1) * g_mu_minus(i,l,imu) * conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,1)  * term(4)
                    ! chiminusq_chi(j,i,l,m,1,1) * g_mu_minus(i,l,imu) * conjg(g_mu_minus(j,m,inu)) * term(4)

                    Kmat_xy(iomega,idelta,8,ind_band,imu,inu) = Kmat_xy(iomega,idelta,8,ind_band,imu,inu) - &
                      chiminusq_chi(j,i,l,m,2,1) * g_mu_minus(i,l,imu) * conjg(g_mu_minus(j,m,inu)) * term(4)
                    ! chi_int_minusq(j,i,2) * g_mu_minus(i,l,imu) * conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,1)  * term(4)

                    Kmat_xz(iomega,idelta,8,ind_band,imu,inu) = Kmat_xz(iomega,idelta,8,ind_band,imu,inu) - &
                      chiminusq_chi(j,i,l,m,3,1) * g_mu_minus(i,l,imu) * conjg(g_mu_minus(j,m,inu)) * term(4)
                    ! chi_int_minusq(j,i,3) * g_mu_minus(i,l,imu) * conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,1)  * term(4)

                    Kmat_yx(iomega,idelta,8,ind_band,imu,inu) = Kmat_yx(iomega,idelta,8,ind_band,imu,inu) - &
                      chiminusq_chi(j,i,l,m,1,2) * g_mu_minus(i,l,imu) * conjg(g_mu_minus(j,m,inu)) * term(4)
                    ! chi_int_minusq(j,i,1) * g_mu_minus(i,l,imu) * conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,2)  * term(4)

                    Kmat_yy(iomega,idelta,8,ind_band,imu,inu) = Kmat_yy(iomega,idelta,8,ind_band,imu,inu) - &
                      chiminusq_chi(j,i,l,m,2,2) * g_mu_minus(i,l,imu) * conjg(g_mu_minus(j,m,inu)) * term(4)
                    ! chi_int_minusq(j,i,2) * g_mu_minus(i,l,imu) * conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,2)  * term(4)

                    Kmat_yz(iomega,idelta,8,ind_band,imu,inu) = Kmat_yz(iomega,idelta,8,ind_band,imu,inu) - &
                      chiminusq_chi(j,i,l,m,3,2) * g_mu_minus(i,l,imu) * conjg(g_mu_minus(j,m,inu)) * term(4)
                    ! chi_int_minusq(j,i,3) * g_mu_minus(i,l,imu) * conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,2)  * term(4)

                    Kmat_zx(iomega,idelta,8,ind_band,imu,inu) = Kmat_zx(iomega,idelta,8,ind_band,imu,inu) - &
                      chiminusq_chi(j,i,l,m,1,3) * g_mu_minus(i,l,imu) * conjg(g_mu_minus(j,m,inu)) * term(4)
                    ! chi_int_minusq(j,i,1) * g_mu_minus(i,l,imu) * conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,3)  * term(4)

                    Kmat_zy(iomega,idelta,8,ind_band,imu,inu) = Kmat_zy(iomega,idelta,8,ind_band,imu,inu) - &
                      chiminusq_chi(j,i,l,m,2,3) * g_mu_minus(i,l,imu) * conjg(g_mu_minus(j,m,inu)) * term(4)
                    ! chi_int_minusq(j,i,2) * g_mu_minus(i,l,imu) * conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,3)  * term(4)

                    Kmat_zz(iomega,idelta,8,ind_band,imu,inu) = Kmat_zz(iomega,idelta,8,ind_band,imu,inu) - &
                      chiminusq_chi(j,i,l,m,3,3) * g_mu_minus(i,l,imu) * conjg(g_mu_minus(j,m,inu)) * term(4)
                    ! chi_int_minusq(j,i,3) * g_mu_minus(i,l,imu) * conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,3)  * term(4)

                  enddo
                enddo
              enddo
            enddo


          endif
        ENDDO               ! m
      ENDDO                  ! l
    ENDDO                     ! j
  ENDDO                     ! i

  return
end subroutine calculate_raman_kernel



! un-used   subroutine calculate_raman_kernel_paola(nmodes,num_wann,nomega,laser_freq_min,laser_freq_max,&
! un-used       laser_nbroad,laser_broad_min,laser_broad_max,eig_int,eig_int_q,eig_int_minusq,omega_ph,omega_ph_minus, &
! un-used       g_mu,g_mu_minus,efermi_calc,nk_int)
! un-used     use w90_constants, only : dp
! un-used     use double_resonant_raman, only :  &
! un-used       Kmat_xx,Kmat_xy,Kmat_xz,Kmat_yx,Kmat_yy,Kmat_yz,Kmat_zx,Kmat_zy,Kmat_zz,&
! un-used       double_resonant_raman_xx, double_resonant_raman_xy, double_resonant_raman_xz, &
! un-used       double_resonant_raman_yx, double_resonant_raman_yy, double_resonant_raman_yz, &
! un-used       double_resonant_raman_zx, double_resonant_raman_zy, double_resonant_raman_zz, &
! un-used       chi_int,chi_int_q,chi_int_minusq
! un-used     implicit none
! un-used     integer   ::  nomega,laser_nbroad,num_wann,nmodes,nk_int
! un-used     integer   ::  iterm
! un-used     integer   ::  ifermi_k(num_wann),ifermi_q(num_wann),ifermi_minusq(num_wann)
! un-used     real(kind=dp)  :: fermi_k(num_wann),fermi_q(num_wann),fermi_minusq(num_wann)
! un-used     real(kind=dp)  :: laser_freq_min,laser_freq_max,laser_freq_lst,laser_broad_min,laser_broad_max,efermi_calc
! un-used     real(kind=dp)  :: eig_int(num_wann),eig_int_q(num_wann),eig_int_minusq(num_wann)
! un-used     real(kind=dp)  :: omega_ph(nmodes),omega_ph_minus(nmodes)
! un-used     ! loops/internal
! un-used     integer           :: i,j,l,m,iomega,idelta,imu,inu,ind_band
! un-used     real(kind=dp)  :: delta,omega
! un-used   
! un-used     complex(kind=dp)  :: term
! un-used     complex(kind=dp) :: g_mu(num_wann,num_wann,nmodes),g_mu_minus(num_wann,num_wann,nmodes)
! un-used   
! un-used   
! un-used   
! un-used     fermi_k=0.d0
! un-used     fermi_q=0.d0
! un-used     fermi_minusq=0.d0
! un-used   
! un-used     DO i=1,num_wann
! un-used       if(eig_int(i).le.efermi_calc) fermi_k(i)=1.d0
! un-used       if(eig_int_q(i).le.efermi_calc) fermi_q(i)=1.d0
! un-used       if(eig_int_minusq(i).le.efermi_calc) fermi_minusq(i)=1.d0
! un-used     enddo
! un-used   
! un-used   
! un-used     ifermi_k=0
! un-used     ifermi_q=0
! un-used     ifermi_minusq=0
! un-used   
! un-used     DO i=1,num_wann
! un-used       if(eig_int(i).le.efermi_calc) ifermi_k(i)=1
! un-used       if(eig_int_q(i).le.efermi_calc) ifermi_q(i)=1
! un-used       if(eig_int_minusq(i).le.efermi_calc) ifermi_minusq(i)=1
! un-used     enddo
! un-used   
! un-used   
! un-used   
! un-used     DO iomega = 1, nomega 
! un-used       omega = laser_freq_min + (laser_freq_max - laser_freq_min) * dfloat(iomega -1) / dfloat(nomega) 
! un-used       laser_freq_lst =  omega
! un-used   
! un-used       DO idelta = 1, laser_nbroad
! un-used         delta = laser_broad_min + (laser_broad_max - laser_broad_min) * dfloat(idelta -1) / dfloat(laser_nbroad) 
! un-used   
! un-used         do imu=1,nmodes
! un-used           do inu=1,nmodes
! un-used   
! un-used             ind_band=0
! un-used             DO i=1,num_wann
! un-used   
! un-used               DO j=1,num_wann
! un-used   
! un-used                 DO l=1,num_wann
! un-used   
! un-used                   DO m=1,num_wann
! un-used   
! un-used                     ind_band=ind_band+1
! un-used   
! un-used   
! un-used                     if(fermi_k(m) * (1 - fermi_k(l)) *  (1 - fermi_q(j)) * (1 - fermi_k(i)).ne.0) then
! un-used                       !    if(ifermi_k(m) * (1 - ifermi_k(l)) *  (1 - ifermi_q(j)) * (1 - ifermi_k(i)).ne.0) then
! un-used   
! un-used                       term = fermi_k(m) * (1.d0 - fermi_k(l)) *  (1.d0 - fermi_q(j)) * (1.d0 - fermi_k(i))  / &
! un-used                         (cmplx((eig_int(l)-eig_int(m)-laser_freq_lst),-delta) * &
! un-used                         cmplx((eig_int_q(j)-eig_int(m)-laser_freq_lst+omega_ph(inu)),-delta) * &
! un-used                         cmplx((eig_int(i) - eig_int(m) - laser_freq_lst + omega_ph(inu) + omega_ph_minus(imu)), -delta))  
! un-used   
! un-used   
! un-used                       Kmat_xx(iomega,idelta,1,ind_band,imu,inu) = Kmat_xx(iomega,idelta,1,ind_band,imu,inu) + &
! un-used                         chi_int(m,i,1) *  conjg(g_mu(j,i,imu)) * g_mu(j,l,inu) * chi_int(l,m,1) / nk_int * term 
! un-used   
! un-used                       Kmat_xy(iomega,idelta,1,ind_band,imu,inu) = Kmat_xy(iomega,idelta,1,ind_band,imu,inu) + &
! un-used                         chi_int(m,i,2) *  conjg(g_mu(j,i,imu)) * g_mu(j,l,inu) * chi_int(l,m,1) / nk_int * term
! un-used   
! un-used                       Kmat_xz(iomega,idelta,1,ind_band,imu,inu) = Kmat_xz(iomega,idelta,1,ind_band,imu,inu) + &
! un-used                         chi_int(m,i,3) *  conjg(g_mu(j,i,imu)) * g_mu(j,l,inu) * chi_int(l,m,1) / nk_int * term
! un-used   
! un-used                       Kmat_yx(iomega,idelta,1,ind_band,imu,inu) = Kmat_yx(iomega,idelta,1,ind_band,imu,inu) + &
! un-used                         chi_int(m,i,1) *  conjg(g_mu(j,i,imu)) * g_mu(j,l,inu) * chi_int(l,m,2) / nk_int * term
! un-used   
! un-used                       Kmat_yy(iomega,idelta,1,ind_band,imu,inu) = Kmat_yy(iomega,idelta,1,ind_band,imu,inu) + &
! un-used                         chi_int(m,i,2) *  conjg(g_mu(j,i,imu)) * g_mu(j,l,inu) * chi_int(l,m,2) / nk_int * term
! un-used   
! un-used                       Kmat_yz(iomega,idelta,1,ind_band,imu,inu) = Kmat_yz(iomega,idelta,1,ind_band,imu,inu) + &
! un-used                         chi_int(m,i,3) *  conjg(g_mu(j,i,imu)) * g_mu(j,l,inu) * chi_int(l,m,2) / nk_int * term
! un-used   
! un-used                       Kmat_zx(iomega,idelta,1,ind_band,imu,inu) = Kmat_zx(iomega,idelta,1,ind_band,imu,inu) + &
! un-used                         chi_int(m,i,1) *  conjg(g_mu(j,i,imu)) * g_mu(j,l,inu) * chi_int(l,m,3) / nk_int * term
! un-used   
! un-used                       Kmat_zy(iomega,idelta,1,ind_band,imu,inu) = Kmat_zy(iomega,idelta,1,ind_band,imu,inu) + &
! un-used                         chi_int(m,i,2) *  conjg(g_mu(j,i,imu)) * g_mu(j,l,inu) * chi_int(l,m,3) / nk_int * term
! un-used   
! un-used                       Kmat_zz(iomega,idelta,1,ind_band,imu,inu) = Kmat_zz(iomega,idelta,1,ind_band,imu,inu) + &
! un-used                         chi_int(m,i,3) *  conjg(g_mu(j,i,imu)) * g_mu(j,l,inu) * chi_int(l,m,3) / nk_int * term
! un-used   
! un-used   
! un-used                     endif
! un-used   
! un-used                     !   goto 1111
! un-used   
! un-used                     if(fermi_k(m) * (1 - fermi_k(l)) *  (1 - fermi_minusq(j)) * (1 - fermi_k(i)).ne.0) then
! un-used                       !  if(ifermi_k(m) * (1 - ifermi_k(l)) *  (1 - ifermi_minusq(j)) * (1 - ifermi_k(i)).ne.0) then
! un-used   
! un-used                       term = fermi_k(m) * (1 - fermi_k(l)) *  (1 - fermi_minusq(j)) * (1 - fermi_k(i))  / &
! un-used                         (cmplx((eig_int(l)-eig_int(m)-laser_freq_lst),-delta) * &
! un-used                         cmplx((eig_int_minusq(j) - eig_int(m) - laser_freq_lst + omega_ph_minus(imu)), - delta) * &
! un-used                         cmplx((eig_int(i) - eig_int(m) - laser_freq_lst + omega_ph(inu) + omega_ph_minus(imu)), -delta)) ! + & 
! un-used                       !      term = 1.d0  / &
! un-used                       ! (cmplx((eig_int(l)-eig_int(m)-laser_freq_lst),-delta) *  &
! un-used                       !cmplx((eig_int_minusq(j) - eig_int(m) - laser_freq_lst + omega_ph_minus(imu)), - delta) * &
! un-used                       ! cmplx((eig_int(i) - eig_int(m) - laser_freq_lst + omega_ph(inu) + omega_ph_minus(imu)), -delta)) ! + & 
! un-used   
! un-used   
! un-used   
! un-used                       Kmat_xx(iomega,idelta,2,ind_band,imu,inu) = Kmat_xx(iomega,idelta,2,ind_band,imu,inu) + &
! un-used                         chi_int(m,i,1) * conjg(g_mu_minus(j,i,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,1) / nk_int * term
! un-used   
! un-used                       Kmat_xy(iomega,idelta,2,ind_band,imu,inu) = Kmat_xy(iomega,idelta,2,ind_band,imu,inu) + &
! un-used                         chi_int(m,i,2) * conjg(g_mu_minus(j,i,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,1) / nk_int * term
! un-used   
! un-used                       Kmat_xz(iomega,idelta,2,ind_band,imu,inu) = Kmat_xz(iomega,idelta,2,ind_band,imu,inu) + &
! un-used                         chi_int(m,i,3) * conjg(g_mu_minus(j,i,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,1) / nk_int * term
! un-used   
! un-used                       Kmat_yx(iomega,idelta,2,ind_band,imu,inu) = Kmat_yx(iomega,idelta,2,ind_band,imu,inu) + &
! un-used                         chi_int(m,i,1) * conjg(g_mu_minus(j,i,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,2) / nk_int * term
! un-used   
! un-used                       Kmat_yy(iomega,idelta,2,ind_band,imu,inu) = Kmat_yy(iomega,idelta,2,ind_band,imu,inu) + &
! un-used                         chi_int(m,i,2) * conjg(g_mu_minus(j,i,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,2) / nk_int * term
! un-used   
! un-used                       Kmat_yz(iomega,idelta,2,ind_band,imu,inu) = Kmat_yz(iomega,idelta,2,ind_band,imu,inu) + &
! un-used                         chi_int(m,i,3) * conjg(g_mu_minus(j,i,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,2) / nk_int * term
! un-used   
! un-used                       Kmat_zx(iomega,idelta,2,ind_band,imu,inu) = Kmat_zx(iomega,idelta,2,ind_band,imu,inu) + &
! un-used                         chi_int(m,i,1) * conjg(g_mu_minus(j,i,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,3) / nk_int * term
! un-used   
! un-used                       Kmat_zy(iomega,idelta,2,ind_band,imu,inu) = Kmat_zy(iomega,idelta,2,ind_band,imu,inu) + &
! un-used                         chi_int(m,i,2) * conjg(g_mu_minus(j,i,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,3) / nk_int * term
! un-used   
! un-used                       Kmat_zz(iomega,idelta,2,ind_band,imu,inu) = Kmat_zz(iomega,idelta,2,ind_band,imu,inu) + &
! un-used                         chi_int(m,i,3) * conjg(g_mu_minus(j,i,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,3) / nk_int * term
! un-used   
! un-used   
! un-used                     endif
! un-used   
! un-used   
! un-used                     if(fermi_k(m) *  (1 - fermi_k(l)) * fermi_q(j) *  fermi_k(i).ne.0) then
! un-used                       !   if(ifermi_k(m) *  (1 - ifermi_k(l)) * ifermi_q(j) *  ifermi_k(i).ne.0) then
! un-used   
! un-used   
! un-used                       term =  fermi_k(m) *  (1 - fermi_k(l)) * fermi_q(j) *  fermi_k(i)  / &
! un-used                         (cmplx((eig_int(l)-eig_int(m)-laser_freq_lst),- delta) * &
! un-used                         cmplx((eig_int(l) - eig_int_q(j) - laser_freq_lst + omega_ph_minus(imu)), -delta) * &
! un-used                         cmplx((eig_int(l) - eig_int(i) - laser_freq_lst + omega_ph_minus(imu) + omega_ph(inu)), -delta)) ! + &
! un-used                       !      term =  1.d0  / &
! un-used                       ! (cmplx((eig_int(l)-eig_int(m)-laser_freq_lst),- delta) * &
! un-used                      ! cmplx((eig_int(l) - eig_int_q(j) - laser_freq_lst + omega_ph_minus(imu)), -delta) * &
! un-used                       ! cmplx((eig_int(l) - eig_int(i) - laser_freq_lst + omega_ph_minus(imu) + omega_ph(inu)), -delta)) ! + &
! un-used   
! un-used   
! un-used   
! un-used                       Kmat_xx(iomega,idelta,3,ind_band,imu,inu) = Kmat_xx(iomega,idelta,3,ind_band,imu,inu) + &
! un-used                         chi_int(i,l,1) * g_mu(j,i,inu) *  conjg(g_mu(j,m,imu)) * chi_int(l,m,1) / nk_int * term
! un-used   
! un-used                       Kmat_xy(iomega,idelta,3,ind_band,imu,inu) = Kmat_xy(iomega,idelta,3,ind_band,imu,inu) + &
! un-used                         chi_int(i,l,2) * g_mu(j,i,inu) *  conjg(g_mu(j,m,imu)) * chi_int(l,m,1) / nk_int * term
! un-used   
! un-used                       Kmat_xz(iomega,idelta,3,ind_band,imu,inu) = Kmat_xz(iomega,idelta,3,ind_band,imu,inu) + &
! un-used                         chi_int(i,l,3) * g_mu(j,i,inu) *  conjg(g_mu(j,m,imu)) * chi_int(l,m,1) / nk_int * term
! un-used   
! un-used                       Kmat_yx(iomega,idelta,3,ind_band,imu,inu) = Kmat_yx(iomega,idelta,3,ind_band,imu,inu) + &
! un-used                         chi_int(i,l,1) * g_mu(j,i,inu) *  conjg(g_mu(j,m,imu)) * chi_int(l,m,2) / nk_int * term
! un-used   
! un-used                       Kmat_yy(iomega,idelta,3,ind_band,imu,inu) = Kmat_yy(iomega,idelta,3,ind_band,imu,inu) + & 
! un-used                         chi_int(i,l,2) * g_mu(j,i,inu) *  conjg(g_mu(j,m,imu)) * chi_int(l,m,2) / nk_int * term
! un-used   
! un-used                       Kmat_yz(iomega,idelta,3,ind_band,imu,inu) = Kmat_yz(iomega,idelta,3,ind_band,imu,inu) + &
! un-used                         chi_int(i,l,3) * g_mu(j,i,inu) *  conjg(g_mu(j,m,imu)) * chi_int(l,m,2) / nk_int * term
! un-used   
! un-used                       Kmat_zx(iomega,idelta,3,ind_band,imu,inu) = Kmat_zx(iomega,idelta,3,ind_band,imu,inu) + &
! un-used                         chi_int(i,l,1) * g_mu(j,i,inu) *  conjg(g_mu(j,m,imu)) * chi_int(l,m,3) / nk_int * term
! un-used   
! un-used                       Kmat_zy(iomega,idelta,3,ind_band,imu,inu) = Kmat_zy(iomega,idelta,3,ind_band,imu,inu) + &
! un-used                         chi_int(i,l,2) * g_mu(j,i,inu) *  conjg(g_mu(j,m,imu)) * chi_int(l,m,3) / nk_int * term
! un-used   
! un-used                       Kmat_zz(iomega,idelta,3,ind_band,imu,inu) = Kmat_zz(iomega,idelta,3,ind_band,imu,inu) + &
! un-used                         chi_int(i,l,3) * g_mu(j,i,inu) *  conjg(g_mu(j,m,imu)) * chi_int(l,m,3) / nk_int * term
! un-used   
! un-used   
! un-used   
! un-used   
! un-used                     endif
! un-used   
! un-used   
! un-used                     if(fermi_k(m) *  (1 - fermi_k(l)) * fermi_minusq(j) *  fermi_k(i).ne.0) then        
! un-used                       !   if(ifermi_k(m) *  (1 - ifermi_k(l)) * ifermi_minusq(j) *  ifermi_k(i).ne.0) then        
! un-used   
! un-used                       term = fermi_k(m) *  (1 - fermi_k(l)) * fermi_minusq(j) *  fermi_k(i)  / &
! un-used                         (cmplx((eig_int(l)-eig_int(m)-laser_freq_lst),- delta) * &
! un-used                         cmplx((eig_int(l) - eig_int_minusq(j) - laser_freq_lst + omega_ph(inu)), -delta) * &
! un-used                         cmplx((eig_int(l) - eig_int(i) - laser_freq_lst + omega_ph_minus(imu) + omega_ph(inu)), -delta)) ! + &
! un-used   
! un-used   
! un-used                       Kmat_xx(iomega,idelta,4,ind_band,imu,inu) = Kmat_xx(iomega,idelta,4,ind_band,imu,inu) + &
! un-used                         chi_int(i,l,1) * g_mu_minus(j,i,imu) *  conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,1) &
! un-used                         / nk_int * term
! un-used   
! un-used                       Kmat_xy(iomega,idelta,4,ind_band,imu,inu) = Kmat_xy(iomega,idelta,4,ind_band,imu,inu) + &
! un-used                         chi_int(i,l,2) * g_mu_minus(j,i,imu) *  conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,1)&
! un-used                         / nk_int * term
! un-used   
! un-used                       Kmat_xz(iomega,idelta,4,ind_band,imu,inu) = Kmat_xz(iomega,idelta,4,ind_band,imu,inu) + &
! un-used                         chi_int(i,l,3) * g_mu_minus(j,i,imu) *  conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,1) &
! un-used                         / nk_int * term
! un-used   
! un-used                       Kmat_yx(iomega,idelta,4,ind_band,imu,inu) = Kmat_yx(iomega,idelta,4,ind_band,imu,inu) + &
! un-used                         chi_int(i,l,1) * g_mu_minus(j,i,imu) *  conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,2) &
! un-used                         / nk_int * term
! un-used   
! un-used                       Kmat_yy(iomega,idelta,4,ind_band,imu,inu) = Kmat_yy(iomega,idelta,4,ind_band,imu,inu) + &
! un-used                         chi_int(i,l,2) * g_mu_minus(j,i,imu) *  conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,2) &
! un-used                         / nk_int * term
! un-used   
! un-used                       Kmat_yz(iomega,idelta,4,ind_band,imu,inu) = Kmat_yz(iomega,idelta,4,ind_band,imu,inu) + &
! un-used                         chi_int(i,l,3) * g_mu_minus(j,i,imu) *  conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,2)&
! un-used                         / nk_int * term
! un-used   
! un-used                       Kmat_zx(iomega,idelta,4,ind_band,imu,inu) = Kmat_zx(iomega,idelta,4,ind_band,imu,inu) + &
! un-used                         chi_int(i,l,1) * g_mu_minus(j,i,imu) *  conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,3) &
! un-used                         / nk_int * term
! un-used   
! un-used                       Kmat_zy(iomega,idelta,4,ind_band,imu,inu) = Kmat_zy(iomega,idelta,4,ind_band,imu,inu) + &
! un-used                         chi_int(i,l,2) * g_mu_minus(j,i,imu) *  conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,3)&
! un-used                         / nk_int * term
! un-used   
! un-used                       Kmat_zz(iomega,idelta,4,ind_band,imu,inu) = Kmat_zz(iomega,idelta,4,ind_band,imu,inu) + &
! un-used                         chi_int(i,l,3) * g_mu_minus(j,i,imu) *  conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,3) &
! un-used                         / nk_int * term
! un-used   
! un-used   
! un-used                     endif
! un-used   
! un-used   
! un-used                     if(fermi_k(m) *  (1 - fermi_k(l)) * (1 -fermi_q(j)) * fermi_q(i).ne.0) then
! un-used                       !   if(ifermi_k(m) *  (1 - ifermi_k(l)) * (1 -ifermi_q(j)) * ifermi_q(i).ne.0) then
! un-used   
! un-used                       term = fermi_k(m) *  (1 - fermi_k(l)) * (1 -fermi_q(j)) * fermi_q(i) / &
! un-used                         (cmplx((eig_int(l)-eig_int(m)-laser_freq_lst),- delta) * &
! un-used                         cmplx((eig_int_q(j) - eig_int(m) - laser_freq_lst + omega_ph(inu)), -delta) * &
! un-used                         cmplx((eig_int_q(j) - eig_int_q(i) - laser_freq_lst + omega_ph_minus(imu) + omega_ph(inu)), -delta)) ! - &
! un-used   
! un-used   
! un-used                       Kmat_xx(iomega,idelta,5,ind_band,imu,inu) = Kmat_xx(iomega,idelta,5,ind_band,imu,inu) - &
! un-used                         chi_int_q(i,j,1)  * conjg(g_mu(i,m,imu)) * g_mu(j,l,inu) * chi_int(l,m,1) / nk_int * term
! un-used   
! un-used                       Kmat_xy(iomega,idelta,5,ind_band,imu,inu) = Kmat_xy(iomega,idelta,5,ind_band,imu,inu) - &
! un-used                         chi_int_q(i,j,2)  * conjg(g_mu(i,m,imu)) * g_mu(j,l,inu) * chi_int(l,m,1) / nk_int * term
! un-used   
! un-used                       Kmat_xz(iomega,idelta,5,ind_band,imu,inu) = Kmat_xz(iomega,idelta,5,ind_band,imu,inu) - &
! un-used                         chi_int_q(i,j,3)  * conjg(g_mu(i,m,imu)) * g_mu(j,l,inu) * chi_int(l,m,1) / nk_int * term
! un-used   
! un-used                       Kmat_yx(iomega,idelta,5,ind_band,imu,inu) = Kmat_yx(iomega,idelta,5,ind_band,imu,inu) - &
! un-used                         chi_int_q(i,j,1)  * conjg(g_mu(i,m,imu)) * g_mu(j,l,inu) * chi_int(l,m,2) / nk_int * term
! un-used   
! un-used                       Kmat_yy(iomega,idelta,5,ind_band,imu,inu) = Kmat_yy(iomega,idelta,5,ind_band,imu,inu) - &
! un-used                         chi_int_q(i,j,2)  * conjg(g_mu(i,m,imu)) * g_mu(j,l,inu) * chi_int(l,m,2) / nk_int * term
! un-used   
! un-used                       Kmat_yz(iomega,idelta,5,ind_band,imu,inu) = Kmat_yz(iomega,idelta,5,ind_band,imu,inu) - & 
! un-used                         chi_int_q(i,j,3)  * conjg(g_mu(i,m,imu)) * g_mu(j,l,inu) * chi_int(l,m,2) / nk_int * term
! un-used   
! un-used                       Kmat_zx(iomega,idelta,5,ind_band,imu,inu) = Kmat_zx(iomega,idelta,5,ind_band,imu,inu) - &
! un-used                         chi_int_q(i,j,1)  * conjg(g_mu(i,m,imu)) * g_mu(j,l,inu) * chi_int(l,m,3) / nk_int * term
! un-used   
! un-used                       Kmat_zy(iomega,idelta,5,ind_band,imu,inu) = Kmat_zy(iomega,idelta,5,ind_band,imu,inu) - &
! un-used                         chi_int_q(i,j,2)  * conjg(g_mu(i,m,imu)) * g_mu(j,l,inu) * chi_int(l,m,3) / nk_int * term
! un-used   
! un-used                       Kmat_zz(iomega,idelta,5,ind_band,imu,inu) = Kmat_zz(iomega,idelta,5,ind_band,imu,inu) - &
! un-used                         chi_int_q(i,j,3)  * conjg(g_mu(i,m,imu)) * g_mu(j,l,inu) * chi_int(l,m,3) / nk_int * term
! un-used   
! un-used   
! un-used   
! un-used                     endif
! un-used   
! un-used                     !-----
! un-used                     if(fermi_k(m) *  (1 - fermi_k(l)) * (1 -fermi_minusq(j)) * fermi_minusq(i).ne.0) then
! un-used                       !   if(ifermi_k(m) *  (1 - ifermi_k(l)) * (1 -ifermi_minusq(j)) * ifermi_minusq(i).ne.0) then
! un-used   
! un-used                       term = fermi_k(m) *  (1 - fermi_k(l)) * (1 -fermi_minusq(j)) * fermi_minusq(i) / &
! un-used                         (cmplx((eig_int(l)-eig_int(m)-laser_freq_lst),- delta) * &
! un-used                         cmplx((eig_int_minusq(j) - eig_int(m) - laser_freq_lst + omega_ph_minus(imu)), -delta) * &
! un-used                         cmplx((eig_int_minusq(j) - eig_int_minusq(i) - laser_freq_lst + &
! un-used                         omega_ph_minus(imu) + omega_ph(inu)), -delta)) ! - &
! un-used   
! un-used   
! un-used                       Kmat_xx(iomega,idelta,6,ind_band,imu,inu) = Kmat_xx(iomega,idelta,6,ind_band,imu,inu) - &
! un-used                         chi_int_minusq(i,j,1)  * conjg(g_mu_minus(i,m,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,1)&
! un-used                         / nk_int * term
! un-used   
! un-used                       Kmat_xy(iomega,idelta,6,ind_band,imu,inu) = Kmat_xy(iomega,idelta,6,ind_band,imu,inu) - &
! un-used                         chi_int_minusq(i,j,2)  * conjg(g_mu_minus(i,m,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,1)&
! un-used                         / nk_int * term
! un-used   
! un-used                       Kmat_xz(iomega,idelta,6,ind_band,imu,inu) = Kmat_xz(iomega,idelta,6,ind_band,imu,inu) - &
! un-used                         chi_int_minusq(i,j,3)  * conjg(g_mu_minus(i,m,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,1)&
! un-used                         / nk_int * term
! un-used   
! un-used                       Kmat_yx(iomega,idelta,6,ind_band,imu,inu) = Kmat_yx(iomega,idelta,6,ind_band,imu,inu) - &
! un-used                         chi_int_minusq(i,j,1)  * conjg(g_mu_minus(i,m,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,2)&
! un-used                         / nk_int * term
! un-used   
! un-used                       Kmat_yy(iomega,idelta,6,ind_band,imu,inu) = Kmat_yy(iomega,idelta,6,ind_band,imu,inu) - &
! un-used                         chi_int_minusq(i,j,2)  * conjg(g_mu_minus(i,m,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,2)&
! un-used                         / nk_int * term
! un-used   
! un-used                       Kmat_yz(iomega,idelta,6,ind_band,imu,inu) = Kmat_yz(iomega,idelta,6,ind_band,imu,inu) - &
! un-used                         chi_int_minusq(i,j,3)  * conjg(g_mu_minus(i,m,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,2)&
! un-used                         / nk_int * term
! un-used   
! un-used                       Kmat_zx(iomega,idelta,6,ind_band,imu,inu) = Kmat_zx(iomega,idelta,6,ind_band,imu,inu) - &
! un-used                         chi_int_minusq(i,j,1)  * conjg(g_mu_minus(i,m,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,3)&
! un-used                         / nk_int * term
! un-used   
! un-used                       Kmat_zy(iomega,idelta,6,ind_band,imu,inu) = Kmat_zy(iomega,idelta,6,ind_band,imu,inu) - &
! un-used                         chi_int_minusq(i,j,2)  * conjg(g_mu_minus(i,m,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,3)&
! un-used                         / nk_int * term
! un-used   
! un-used                       Kmat_zz(iomega,idelta,6,ind_band,imu,inu) = Kmat_zz(iomega,idelta,6,ind_band,imu,inu) - &
! un-used                         chi_int_minusq(i,j,3)  * conjg(g_mu_minus(i,m,inu)) * g_mu_minus(j,l,imu) * chi_int(l,m,3)&
! un-used                         / nk_int * term
! un-used   
! un-used   
! un-used   
! un-used                     endif
! un-used   
! un-used   
! un-used                     if( fermi_k(m) *  (1 - fermi_k(l)) * fermi_q(j) * (1 -fermi_q(i)).ne.0) then 
! un-used                       !   if( ifermi_k(m) *  (1 - ifermi_k(l)) * ifermi_q(j) * (1 -ifermi_q(i)).ne.0) then 
! un-used   
! un-used                       term = fermi_k(m) *  (1 - fermi_k(l)) * fermi_q(j) * (1 -fermi_q(i))  / &
! un-used                         (cmplx((eig_int(l)-eig_int(m)-laser_freq_lst),- delta) * &
! un-used                         cmplx((eig_int(l) - eig_int_q(j) - laser_freq_lst + omega_ph_minus(imu)), -delta) * &
! un-used                         cmplx((eig_int_q(i) - eig_int_q(j) - laser_freq_lst + &
! un-used                         omega_ph_minus(imu) + omega_ph(inu)), -delta)) ! - &
! un-used   
! un-used   
! un-used                       Kmat_xx(iomega,idelta,7,ind_band,imu,inu) = Kmat_xx(iomega,idelta,7,ind_band,imu,inu) - &
! un-used                         chi_int_q(j,i,1) * g_mu(i,l,inu) * conjg(g_mu(j,m,imu)) * chi_int(l,m,1) / nk_int * term
! un-used   
! un-used                       Kmat_xy(iomega,idelta,7,ind_band,imu,inu) = Kmat_xy(iomega,idelta,7,ind_band,imu,inu) - &
! un-used                         chi_int_q(j,i,2) * g_mu(i,l,inu) * conjg(g_mu(j,m,imu)) * chi_int(l,m,1) / nk_int * term
! un-used   
! un-used                       Kmat_xz(iomega,idelta,7,ind_band,imu,inu) = Kmat_xz(iomega,idelta,7,ind_band,imu,inu) - &
! un-used                         chi_int_q(j,i,3) * g_mu(i,l,inu) * conjg(g_mu(j,m,imu)) * chi_int(l,m,1) / nk_int * term
! un-used   
! un-used                       Kmat_yx(iomega,idelta,7,ind_band,imu,inu) = Kmat_yx(iomega,idelta,7,ind_band,imu,inu) - &
! un-used                         chi_int_q(j,i,1) * g_mu(i,l,inu) * conjg(g_mu(j,m,imu)) * chi_int(l,m,2) / nk_int * term
! un-used   
! un-used                       Kmat_yy(iomega,idelta,7,ind_band,imu,inu) = Kmat_yy(iomega,idelta,7,ind_band,imu,inu) - &
! un-used                         chi_int_q(j,i,2) * g_mu(i,l,inu) * conjg(g_mu(j,m,imu)) * chi_int(l,m,2) / nk_int * term
! un-used   
! un-used                       Kmat_yz(iomega,idelta,7,ind_band,imu,inu) = Kmat_yz(iomega,idelta,7,ind_band,imu,inu) - &
! un-used                         chi_int_q(j,i,3) * g_mu(i,l,inu) * conjg(g_mu(j,m,imu)) * chi_int(l,m,2) / nk_int * term
! un-used   
! un-used                       Kmat_zx(iomega,idelta,7,ind_band,imu,inu) = Kmat_zx(iomega,idelta,7,ind_band,imu,inu) - &
! un-used                         chi_int_q(j,i,1) * g_mu(i,l,inu) * conjg(g_mu(j,m,imu)) * chi_int(l,m,3) / nk_int * term
! un-used   
! un-used                       Kmat_zy(iomega,idelta,7,ind_band,imu,inu) = Kmat_zy(iomega,idelta,7,ind_band,imu,inu) - &
! un-used                         chi_int_q(j,i,2) * g_mu(i,l,inu) * conjg(g_mu(j,m,imu)) * chi_int(l,m,3) / nk_int * term
! un-used   
! un-used                       Kmat_zz(iomega,idelta,7,ind_band,imu,inu) = Kmat_zz(iomega,idelta,7,ind_band,imu,inu) - &
! un-used                         chi_int_q(j,i,3) * g_mu(i,l,inu) * conjg(g_mu(j,m,imu)) * chi_int(l,m,3) / nk_int * term
! un-used   
! un-used   
! un-used   
! un-used   
! un-used                     endif
! un-used   
! un-used   
! un-used                     if(fermi_k(m) *  (1 - fermi_k(l)) * fermi_minusq(j) * (1 -fermi_minusq(i)).ne.0) then
! un-used                       !   if(ifermi_k(m) *  (1 - ifermi_k(l)) * ifermi_minusq(j) * (1 -ifermi_minusq(i)).ne.0) then
! un-used   
! un-used                       term = fermi_k(m) *  (1 - fermi_k(l)) * fermi_minusq(j) * (1 -fermi_minusq(i))  / &
! un-used                         (cmplx((eig_int(l)-eig_int(m)-laser_freq_lst),- delta) * &
! un-used                         cmplx((eig_int(l) - eig_int_minusq(j) - laser_freq_lst + omega_ph(inu)), -delta) * &
! un-used                         cmplx((eig_int_minusq(i) - eig_int_minusq(j) - laser_freq_lst +&
! un-used                         omega_ph_minus(imu) + omega_ph(inu)), -delta))  ! - &
! un-used   
! un-used   
! un-used                       Kmat_xx(iomega,idelta,8,ind_band,imu,inu) = Kmat_xx(iomega,idelta,8,ind_band,imu,inu) - &
! un-used                         chi_int_minusq(j,i,1) * g_mu_minus(i,l,imu) * conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,1)&
! un-used                         / nk_int * term
! un-used   
! un-used                       Kmat_xy(iomega,idelta,8,ind_band,imu,inu) = Kmat_xy(iomega,idelta,8,ind_band,imu,inu) - &
! un-used                         chi_int_minusq(j,i,2) * g_mu_minus(i,l,imu) * conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,1)&
! un-used                         / nk_int * term
! un-used   
! un-used                       Kmat_xz(iomega,idelta,8,ind_band,imu,inu) = Kmat_xz(iomega,idelta,8,ind_band,imu,inu) - &
! un-used                         chi_int_minusq(j,i,3) * g_mu_minus(i,l,imu) * conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,1)&
! un-used                         / nk_int * term
! un-used   
! un-used                       Kmat_yx(iomega,idelta,8,ind_band,imu,inu) = Kmat_yx(iomega,idelta,8,ind_band,imu,inu) - &
! un-used                         chi_int_minusq(j,i,1) * g_mu_minus(i,l,imu) * conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,2) &
! un-used                         / nk_int * term
! un-used   
! un-used                       Kmat_yy(iomega,idelta,8,ind_band,imu,inu) = Kmat_yy(iomega,idelta,8,ind_band,imu,inu) - &
! un-used                         chi_int_minusq(j,i,2) * g_mu_minus(i,l,imu) * conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,2)&
! un-used                         / nk_int * term
! un-used   
! un-used                       Kmat_yz(iomega,idelta,8,ind_band,imu,inu) = Kmat_yz(iomega,idelta,8,ind_band,imu,inu) - &
! un-used                         chi_int_minusq(j,i,3) * g_mu_minus(i,l,imu) * conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,2)&
! un-used                         / nk_int * term
! un-used   
! un-used                       Kmat_zx(iomega,idelta,8,ind_band,imu,inu) = Kmat_zx(iomega,idelta,8,ind_band,imu,inu) - &
! un-used                         chi_int_minusq(j,i,1) * g_mu_minus(i,l,imu) * conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,3)&
! un-used                         / nk_int * term
! un-used   
! un-used                       Kmat_zy(iomega,idelta,8,ind_band,imu,inu) = Kmat_zy(iomega,idelta,8,ind_band,imu,inu) - &
! un-used                         chi_int_minusq(j,i,2) * g_mu_minus(i,l,imu) * conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,3)&
! un-used                         / nk_int * term
! un-used   
! un-used                       Kmat_zz(iomega,idelta,8,ind_band,imu,inu) = Kmat_zz(iomega,idelta,8,ind_band,imu,inu) - &
! un-used                         chi_int_minusq(j,i,3) * g_mu_minus(i,l,imu) * conjg(g_mu_minus(j,m,inu)) * chi_int(l,m,3)&
! un-used                         / nk_int * term
! un-used   
! un-used   
! un-used   
! un-used                     endif
! un-used   
! un-used                     !    1111                      continue
! un-used   
! un-used                   ENDDO ! m
! un-used                 ENDDO ! l
! un-used               ENDDO ! j
! un-used             ENDDO ! i
! un-used   
! un-used           ENDDO !imu
! un-used         ENDDO !inu
! un-used   
! un-used       ENDDO ! delta
! un-used     ENDDO ! omega
! un-used   
! un-used   
! un-used   
! un-used   
! un-used   
! un-used   
! un-used   
! un-used   end subroutine calculate_raman_kernel_paola
