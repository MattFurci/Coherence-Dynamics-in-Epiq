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

!this is the main driver for the calculation of the imaginary part of the self-energy

subroutine calculate_el_relaxation(ikcnt,sigma_min,nsigma,dsigma,ngauss,num_wann,nmodes,nq,&
    beta,eig_int,eig_int_q,omega_ph,g_mu,efermi,q_coff)

  use w90_constants, only : dp,pi,ryd2eV
  use io_var,        only :  stdout
  use computing_var, only : k_flag
  use input_param,   only: wan_start,wan_end,wan_lt,holes
  use relaxation

  implicit none
  real(kind=dp)  :: eig_int(num_wann),eig_int_q(num_wann),omega_ph(nmodes) ! eigs and freqs
  real(kind=dp)  :: dsigma,sigma_min                                       ! smearing parameter
  real(kind=dp)  :: beta                                                   ! inverse temperature
  real(kind=dp)  :: efermi(nsigma)                                         ! Fermi level
  real(kind=dp)  :: degauss,w0g3,w0g4,arg,g2,g3                            ! auxiliary calculation variables
  real(kind=dp)  :: se_term,se_term2,c_s,q_coff,delta_term                 ! auxiliary calculation variables
  real(kind=dp)  :: w0gauss,dos_ef                                         ! approximated delta function and DOS 
  integer        :: isigma,i,j,mu,ikcnt                                    ! indices
  integer        :: nsigma,ngauss,num_wann,nmodes                          ! max values for loops
  integer        :: nq                                                     ! number of q-points (Nqlt)
  complex(kind=dp) :: g_mu(num_wann,num_wann,nmodes)

  ! q-point weight
  arg=1.d0/real(nq)

  ! loop on electron smearing values
  do isigma=1,nsigma
    !calculate smearing value
    degauss=sigma_min+dsigma*(isigma-1)
    !assign Fermi-Dirac occupations
    do i=1,num_wann
      fermi_q(i)=1.d0/(exp(beta*(eig_int_q(i)-efermi(isigma)))+1.d0)
      !assign Fermi-Dirac occupations to holes, when necessary
      if (holes) fermi_q(i)=1.d0-fermi_q(i) 
    !
    enddo
    !assign initial state
    i=wan_lt
    !cycle on the final states
    do j=wan_start,wan_end
      !cycle on phonon modes
      do mu=1,nmodes
        !approximated Dirac delta (ei-ij-wq)
        w0g3 = w0gauss ( (eig_int(i)-eig_int_q(j)-omega_ph(mu))/degauss,ngauss)&                        
            /degauss
        !approximated Dirac delta (ei-ij+wq)
        w0g4 = w0gauss ( (eig_int(i)-eig_int_q(j)+omega_ph(mu))/degauss,ngauss)&                        
            /degauss
        !cutoff small frequencies (0.5 meV)
        if (omega_ph(mu).le.5.0e-4) cycle
        !cycle in the absence of energy conservation
        if  (abs(abs(eig_int(i)-eig_int_q(j))-omega_ph(mu)) >3*degauss) cycle
        !assign 
        bose_q(mu)=1.d0/(exp(beta*omega_ph(mu))-1.d0)
        !calculate g**2 (times normalization). g**, 1/omega_ph and deltas are all in eV, so conversion factors to Ryd cancel out. 
        g2=arg*g_mu(j,i,mu)*conjg(g_mu(j,i,mu))
        !self energy term, to divide by 2omega because of the definitions in Q.E.
        se_term=g2*(w0g4*(fermi_q(j)+bose_q(mu))+w0g3*((1-fermi_q(j))+bose_q(mu)))
        !Imaginary self energy term resolved in kpt, electron smaering, at initial state i=wan_lt
        Imel_se(ikcnt,isigma,i)= Imel_se(ikcnt,isigma,i)+se_term/(2.*omega_ph(mu)) 
        !Now we calculate the delta factor putting g**2=1
        g2=arg
        !Delta term
        delta_term=g2*(w0g4*(fermi_q(j)+bose_q(mu))+w0g3*((1-fermi_q(j))+bose_q(mu)))
        !add delta term to delta resolved in kpt, electron smearing at initial state i=wan_lt
        delta_se(ikcnt,isigma,i)= delta_se(ikcnt,isigma,i)+delta_term
       !end of phonon modes cycle
       enddo 
      !end of final state cycle
      enddo
     !end of electron smearing cycle
    enddo

end subroutine calculate_el_relaxation

