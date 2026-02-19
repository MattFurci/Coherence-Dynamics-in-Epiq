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

!this is the main driver for the calculation of the phonon linewidth

subroutine calculate_linewidths(sigma_min,nsigma,dsigma,ngauss,num_wann,nmodes,nk_int,&
     beta,eig_int,eig_int_q,omega_ph,g_mu,efermi,lspin,wk)
  use w90_constants, only : dp,pi,ryd2eV
  use input_param,   only : wan_start,wan_end
  use linewidth
  implicit none
  logical        :: lspin                                                  ! soc or not
  integer        :: nsigma,ngauss,num_wann,nmodes                          ! maximum values for cycles
  integer        :: nk_int                                                 ! number of interpolated k-points for normalization
  real(kind=dp)  :: dsigma,sigma_min,beta                                  ! smearing variables, while beta is the inverse T
  real(kind=dp)  :: eig_int(num_wann),eig_int_q(num_wann),omega_ph(nmodes) ! electronic eigenvalues and phonon frequencies
  real(kind=dp)  :: efermi(nsigma)                                         ! smearing-resolved Fermi level
  integer        :: isigma,i,j,mu                                          ! loop indices
  real(kind=dp)  :: degauss,w0g1,w0g2,w0g3,arg,g2                          ! some internal variables
  complex(kind=dp) :: g_mu(num_wann,num_wann,nmodes)                       ! electron-phonon matrix elements in the phonon mode basis
  real(kind=dp)  :: wgauss,w0gauss,dos_ef                                  ! smearing functions and density of states
  real(kind=dp)  :: wk                                                     ! k-point weights

  ! assign weights depending on the presence of soc 
  if(lspin) then
    ! normalized to 1 with soc
    arg=wk
  !  
  else
    ! normalized to 2 without soc
    arg=2.d0*wk
  !
  endif
  ! loop on smearing values
  do isigma=1,nsigma   
     ! calculate smearing value
     degauss=sigma_min+dsigma*(isigma-1)
     !assign Fermi-Dirac occupations
     do i=1,num_wann
        !kpt point
        fermi_k(i)=1.d0/(exp(beta*(eig_int(i)-efermi(isigma)))+1.d0)
        !kpq point
        fermi_q(i)=1.d0/(exp(beta*(eig_int_q(i)-efermi(isigma)))+1.d0)
        !
     enddo
     ! loop on Wannier functions in the calculation (initial state)
     do i=wan_start,wan_end
        w0g1 = w0gauss ( (efermi(isigma) - eig_int(i) ) / degauss, ngauss) &
             / degauss
     ! loop on Wannier functions in the calculation (final state)
     do j=wan_start,wan_end
           !approximate delta (ekpq-efermi)
           w0g2 = w0gauss ( (efermi(isigma) - eig_int_q(j) ) / degauss, ngauss) &
                / degauss
             ! loop on phonon modes
             do mu=1,nmodes
              ! approximated delta (ekpq-ek-omega_ph)
              w0g3 = w0gauss ( (eig_int_q(j)-eig_int(i)-omega_ph(mu))/degauss,ngauss)&                        
                   /degauss
              !g**2 times normalization (also valid for T.R. sym break, g(i,j)*conjg(g(i,j)) only valid with TR present
              g2=arg*g_mu(j,i,mu)*conjg(g_mu(j,i,mu))
              !calculate Allen phonon linewidth
              gamma_allen(isigma,mu)=gamma_allen(isigma,mu)+w0g1*w0g2*g2
              !alternative approximations for linewidth
              gamma_se(isigma,mu)=gamma_se(isigma,mu)+w0g1*w0g3*g2
              !alternative approximations for linewidth
              gamma_fermi(isigma,mu)=gamma_fermi(isigma,mu)+ &
                   w0g3*g2*(fermi_k(i)-fermi_q(j))/omega_ph(mu)
              
              
             !loop on modes
             enddo
           !calculate double delta
           double_delta(isigma)=double_delta(isigma)+arg*w0g1*w0g2 
        !loop on electron state at kpq
        enddo
     !loop on electrons tate at k
     enddo
  !loop on smearing
  enddo 

end subroutine calculate_linewidths
