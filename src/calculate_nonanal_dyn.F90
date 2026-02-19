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

subroutine calculate_nonanal_dyn_1_smearing(sigma,ngauss,num_wann,nmodes,nk_int, &
     eig_int,eig_int_q,efermi,g_int,nonanal_dyn,wk_)
  use w90_constants, only : dp,pi,ryd2eV
  use espresso_dynamical_matrix, only : noncolin
  implicit none
  integer        :: ngauss,num_wann,nmodes,nk_int
  real(kind=dp)  :: sigma,efermi
  real(kind=dp)  :: eig_int(num_wann),eig_int_q(num_wann)
  complex(kind=dp) :: g_int(num_wann,num_wann,nmodes)
  complex(kind=dp) :: nonanal_dyn(nmodes,nmodes)
  ! internal
  integer        :: isigma,i,j,ipert,jpert
  real(kind=dp)  :: degauss,wg1,w0g,wgp,deltae,wk_,wk,weight
  ! functions
  real(kind=dp)  :: wgauss,w0gauss


  wk=2.d0*wk_
  if(noncolin) wk=wk_


  degauss=sigma

  do i=1,num_wann
     wg1 = wgauss ((efermi - eig_int(i)) / degauss, ngauss)
     w0g = w0gauss ((efermi - eig_int(i)) / degauss, ngauss) &
          / degauss
     do j=1,num_wann
        wgp = wgauss ((efermi - eig_int_q(j)) / degauss, ngauss)
        deltae = eig_int_q(j) - eig_int(i)
        if(abs(deltae) > 1.0d-5) then
           weight = wk*(wgp - wg1) / deltae
        else
           !
           !  if the two energies are too close takes the limit
           !  of the 0/0 ratio
           !
           weight = - wk*w0g
        endif
        
        DO jpert = 1, nmodes
           DO ipert = 1, nmodes
              nonanal_dyn(ipert,jpert)=nonanal_dyn(ipert,jpert)+ weight*    &
                   CONJG( g_int(j,i,ipert) ) *  g_int(j,i,jpert)
              
           enddo
        enddo
     enddo
  enddo


!  degauss=degauss*13.605
!  eig_int=eig_int*13.605
!  eig_int_q=eig_int_q*13.605
!  efermi=efermi*13.605
!  g_int=g_int*13.605


end subroutine calculate_nonanal_dyn_1_smearing



subroutine calculate_nonanal_dyn(sigma_min,nsigma,dsigma,ngauss,num_wann,nmodes,nk_int, &
     eig_int,eig_int_q,efermi,g_int,nonanal_dyn,wk_)
  use w90_constants, only : dp,pi,ryd2eV
  use espresso_dynamical_matrix, only : noncolin
  implicit none
  integer        :: ngauss,num_wann,nmodes,nk_int,nsigma
  real(kind=dp)  :: sigma_min, dsigma
  real(kind=dp)  :: sigma,efermi(nsigma)
  real(kind=dp)  :: eig_int(num_wann),eig_int_q(num_wann)
  complex(kind=dp) :: g_int(num_wann,num_wann,nmodes)
  complex(kind=dp) :: nonanal_dyn(nmodes,nmodes,nsigma)
  ! internal
  integer        :: isigma,i,j,ipert,jpert
  real(kind=dp)  :: degauss,wg1,w0g,wgp,deltae,wk_,wk,weight
  ! functions
  real(kind=dp)  :: wgauss,w0gauss

  !if(noncolin) then
  !wk=1.d0/real(nk_int)
  !else
  !wk=2.d0/real(nk_int)  !weights are normalized to 2.0 (see pwscf)
  !endif

  wk=2.d0*wk_
  if(noncolin) wk=wk_

  do isigma=1,nsigma
     degauss=sigma_min+(isigma-1)*dsigma

     do i=1,num_wann
        wg1 = wgauss ((efermi(isigma) - eig_int(i)) / degauss, ngauss)
        w0g = w0gauss ((efermi(isigma) - eig_int(i)) / degauss, ngauss) &
             / degauss
        do j=1,num_wann
           wgp = wgauss ((efermi(isigma) - eig_int_q(j)) / degauss, ngauss)
           deltae = eig_int_q(j) - eig_int(i)
           if(abs(deltae) > 1.0d-5) then
              weight = wk*(wgp - wg1) / deltae
           else
              !
              !  if the two energies are too close takes the limit
              !  of the 0/0 ratio
              !
              weight = - wk*w0g
           endif

           DO jpert = 1, nmodes
              DO ipert = 1, nmodes
                 nonanal_dyn(ipert,jpert,isigma)=nonanal_dyn(ipert,jpert,isigma)+ weight*    &
                   CONJG( g_int(j,i,ipert) ) *  g_int(j,i,jpert)

             enddo
          enddo
       enddo
    enddo
  enddo


!  degauss=degauss*13.605
!  eig_int=eig_int*13.605
!  eig_int_q=eig_int_q*13.605
!  efermi=efermi*13.605
!  g_int=g_int*13.605


end subroutine calculate_nonanal_dyn


subroutine calculate_NA_nonanal_dyn(sigma_min,nsigma,dsigma,ngauss,num_wann,nmodes,nk_int, &
     eig_int,eig_int_q,efermi,g_int,broad_lst,nbroad,freq_lst,nfreq,nonanal_dyn,defects,wk_)
  use w90_constants, only : dp,pi,ryd2eV
  use espresso_dynamical_matrix, only : noncolin
  implicit none
  logical        :: defects
  integer        :: ngauss,num_wann,nmodes,nk_int,nsigma,nfreq,nbroad
  real(kind=dp)  :: sigma,efermi(nsigma),dsigma,sigma_min
  real(kind=dp)  :: eig_int(num_wann),eig_int_q(num_wann)
  real(kind=dp)  :: freq_lst(nfreq), broad_lst(nbroad)
  complex(kind=dp) :: g_int(num_wann,num_wann,nmodes)
  complex(kind=dp) :: nonanal_dyn(nmodes,nmodes,nsigma,nbroad)
  ! internal
  integer        :: isigma,i,j,ipert,jpert,ibeta
  real(kind=dp)  :: degauss,wg1,wgp,wk,wk_,beta
!  real(kind=dp)  :: w0g
  complex(kind=dp) :: weight,deltae, degc
  ! functions
  real(kind=dp)  :: wgauss
!  real(kind=dp)  :: w0gauss

  !if(noncolin) then
  !wk=1.d0/real(nk_int)
  !else
  !wk=2.d0/real(nk_int)  !weights are normalized to 2.0 (see pwscf)
  !endif

  wk=2.d0*wk_
  if(noncolin) wk=wk_

  if(defects) then

     do isigma=1,nsigma
        beta=sigma_min+(isigma-1)*dsigma
        do ibeta=1,size(broad_lst)
           degauss=broad_lst(ibeta)
           degc=CMPLX(0.0,degauss)
           do i=1,num_wann
              wg1 = wgauss ((efermi(isigma) - eig_int(i)) / beta, ngauss)          !<----  here we should actually have beta
              !     w0g = w0gauss ((efermi - eig_int(i)) / degauss, ngauss) &
              !          / degauss
              do j=1,num_wann
                 wgp = wgauss ((efermi(isigma) - eig_int_q(j)) / beta, ngauss)     !<----  here we should actually have beta
                 deltae = CMPLX(eig_int_q(j) - eig_int(i)+freq_lst(1),degauss)
                 weight = wk*(wgp - wg1 - degc) / deltae
                 DO jpert = 1, nmodes
                    DO ipert = 1, nmodes
                       nonanal_dyn(ipert,jpert,isigma,ibeta)=nonanal_dyn(ipert,jpert,isigma,ibeta)+ weight*    &
                            CONJG( g_int(j,i,ipert) ) *  g_int(j,i,jpert)
                       
                    enddo
                 enddo
              enddo
           enddo
        enddo
     enddo

  else

     do isigma=1,nsigma
        beta=sigma_min+(isigma-1)*dsigma
        do ibeta=1,size(broad_lst(:))
           degauss=broad_lst(ibeta)
           do i=1,num_wann
              wg1 = wgauss ((efermi(isigma) - eig_int(i)) / beta, ngauss)          !<----  here we should actually have beta
              !     w0g = w0gauss ((efermi - eig_int(i)) / degauss, ngauss) &
              !          / degauss
              do j=1,num_wann
                 wgp = wgauss ((efermi(isigma) - eig_int_q(j)) / beta, ngauss)     !<----  here we should actually have beta
                 deltae = CMPLX(eig_int_q(j) - eig_int(i)+freq_lst(1),degauss)
                 weight = wk*(wgp - wg1) / deltae
                 DO jpert = 1, nmodes
                    DO ipert = 1, nmodes
                       nonanal_dyn(ipert,jpert,isigma,ibeta)=nonanal_dyn(ipert,jpert,isigma,ibeta)+ weight*    &
                            CONJG( g_int(j,i,ipert) ) *  g_int(j,i,jpert)
                       
                    enddo
                 enddo
              enddo
           enddo
        enddo
     enddo     


  endif
     
end subroutine calculate_NA_nonanal_dyn
