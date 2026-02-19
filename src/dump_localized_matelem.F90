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


subroutine dump_localized_matelem( nrpts, nrpts_q, irvec, irvec_q, real_lattice, &
     pe_id, nd_nmbr, stdout)
  use w90_constants, only : dp
  use input_param, only: prefix, calculation
  use wannier_window, only : num_kpts, num_wann, ham_R!, gw_R
  use io_var, only : io_file_unit
  use espresso_dynamical_matrix, only : nmodes
  use kq_points, only : nq
  use utility, only :  define_band_string

  use control_flags, only :do_commutator
  use computing_var, only:  g_op_r,gw_R_comm
  implicit none
  integer :: nrpts, nrpts_q, pe_id, stdout
  integer :: irvec(3,3*num_kpts), irvec_q(3,3*nq)
  real(kind=dp) :: real_lattice(3,3)
  CHARACTER (LEN=*)   ::  nd_nmbr
  !
  logical :: lfound
  integer :: ir, i, j, iounit, mu, lstr_j, ir_q, iqph
  real(kind=dp) :: reduced, minimum
  real(kind=dp) :: cart(3)
  REAL(KIND=DP), ALLOCATABLE    :: mod_R(:),mod_R_ph(:), sum_mod(:)
  CHARACTER(len=3)                   :: band_j


  !--------------------------------------------------
  !        Output hamiltonian in real space          |
  !--------------------------------------------------  
  
  !
  !    Calculate |r| (k mesh) and |r-R|
  !
  

     
  allocate(mod_R(nrpts),mod_R_ph(nrpts_q))
  
  do ir=1,nrpts
     do i=1,3
        cart(i)=real_lattice(1,i)*irvec(1,ir) + real_lattice(2,i)*irvec(2,ir) + real_lattice(3,i)*irvec(3,ir) 
     end do
     mod_R(ir)=sqrt(cart(1)**2+cart(2)**2+cart(3)**2)
  enddo
  
     
  do ir_q=1,nrpts_q
     do i=1,3
        cart(i)=real_lattice(1,i)*irvec_q(1,ir_q) + real_lattice(2,i)*irvec_q(2,ir_q) + real_lattice(3,i)*irvec_q(3,ir_q) 
     enddo
     mod_R_ph(ir_q)=sqrt(cart(1)**2+cart(2)**2+cart(3)**2)
     
  enddo
     
     
     
  iounit=io_file_unit()
  
  if(pe_id.eq.1) then
     open(unit=iounit,file=trim(prefix)//'_h_R.dat',status='unknown',form='formatted')
  else           
     open(unit=iounit,file='/dev/null', status='unknown',form='formatted') 
  endif
     
  write(iounit,*) '#|R|    Sum_ij |H_ij(R)|^2 '
  do ir=1,nrpts
     reduced=0.d0
     do i=1,num_wann
        do j=1,num_wann
           reduced=reduced+ &
                sqrt(real(ham_r(i,j,ir)*conjg(ham_r(i,j,ir))))
           
        enddo
     enddo
     write(iounit,*) mod_R(ir), reduced
     
  enddo

     
  close(iounit)
     
     
  if(calculation.ne.'phonon_frequency_grid') then
     !--------------------------------------------------
     !        Output g_{ij} (r,R)                        |
     !--------------------------------------------------  
     
     allocate(sum_mod(nmodes))
     
     minimum=minval(mod_R)
     
     lfound=.false.
     ir=0
     do while (.not.lfound)
        if(mod_R(ir+1).eq.minimum) then
           i=ir+1
           lfound=.true.
        endif
        ir=ir+1
     enddo
     ir=i
         
         
     do mu=1,nmodes
        call define_band_string(mu,band_j,lstr_j)
        
        iounit=io_file_unit() 
        
        if(pe_id.eq.1) then      
           open(unit=iounit,file=trim(prefix)//'_gw_R_ph.'//'mu'//band_j(1:lstr_j)//'.dat',&
                status='unknown',form='formatted')
        else
           iounit=stdout
        endif
        
        do ir_q=1,nrpts_q
           sum_mod(mu)=0.d0        
           do i=1,num_wann
              do j=1,num_wann
                 !                   if(sqrt(real(gw_R(i,j,mu,ir,ir_q)*conjg(gw_R(i,j,mu,ir,ir_q)))).gt.sum_mod(mu)) then
                 !                      sum_mod(mu)=sqrt(real(gw_R(i,j,mu,ir,ir_q)*conjg(gw_R(i,j,mu,ir,ir_q))))
                 !                   endif
                 sum_mod(mu)=sum_mod(mu)+sqrt(real(g_op_r(i,j,mu,ir,ir_q)*conjg(g_op_r(i,j,mu,ir,ir_q))))
                 !                       write(99,'(5i4,2f14.8)')i,j,mu,ir,ir_q, real( gw_R(i,j,mu,ir,ir_q)*conjg(gw_R(i,j,mu,ir,ir_q)))
              enddo
           enddo
           
           write(iounit,*) mod_R_ph(ir_q), sum_mod(mu)
           
        enddo
        
        if(pe_id.eq.1)  close(iounit)
        
     enddo
     
     lfound=.false.
     ir_q=1
     minimum=minval(mod_R_ph)
     do while (.not.lfound)
        if(mod_R_ph(ir_q).eq.minimum) then
           i=ir_q
           lfound=.true.
        endif
        ir_q=ir_q+1
     enddo
     
     ir_q=i
     !  write(stdout,*) 'mod_R_ph(ir_q)=',mod_R_ph(ir_q),' minval=',minimum
     
     
     do mu=1,nmodes
        call define_band_string(mu,band_j,lstr_j)
        iounit=io_file_unit()
        
        if(pe_id.eq.1) then
           open(unit=iounit,file=trim(prefix)//'_gw_R_el.'//'mu'//band_j(1:lstr_j)//'.dat',&
                status='unknown',form='formatted')
        else
           iounit=stdout
        endif
        
        
        do ir=1,nrpts
           sum_mod(mu)=0.d0        
           do i=1,num_wann
              do j=1,num_wann
                 !                   if(sqrt(real(gw_R(i,j,mu,ir,ir_q)*conjg(gw_R(i,j,mu,ir,ir_q)))).gt.sum_mod(mu)) then
                 !                      sum_mod(mu)=sqrt(real(gw_R(i,j,mu,ir,ir_q)*conjg(gw_R(i,j,mu,ir,ir_q))))
                 !                   endif
                 sum_mod(mu)=sum_mod(mu)+sqrt(real(g_op_r(i,j,mu,ir,ir_q)*conjg(g_op_r(i,j,mu,ir,ir_q))))
                 
              enddo
           enddo
           write(iounit,*) mod_R(ir), sum_mod(mu)
           
        enddo
        if(pe_id.eq.1) close(iounit)
     enddo
     DEALLOCATE (sum_mod)
     
  elseif(calculation.eq.'phonon_frequency_grid') then
     allocate(sum_mod(nmodes))
     
     
     do iqph=1,nq
        call define_band_string(iqph,band_j,lstr_j)  
        
        iounit=io_file_unit()
        open(unit=iounit,file=trim(prefix)//'_gw_R.'//'q_'//trim(adjustl(band_j(1:lstr_j)))//'.dat',&
             status='unknown',form='formatted')          
        
        do mu=1,nmodes
           do ir=1,nrpts        
              sum_mod(mu)=0.d0        
              do i=1,num_wann
                 do j=1,num_wann
                    sum_mod(mu)=sum_mod(mu)+sqrt(real(g_op_r(i,j,mu,ir,iqph)*conjg(g_op_r(i,j,mu,ir,iqph))))
                    
                 enddo
              enddo
              write(iounit,*) mod_R(ir), sum_mod(mu)
              write(iounit,*)
           enddo
           
        enddo
        close(iounit)            
     enddo
     DEALLOCATE (sum_mod)     
  endif
  
  !----------------------------------------------------
  !        Output dipole matrix element in real space |
  !----------------------------------------------------
  
  
  if(do_commutator) then
     
     allocate(sum_mod(3))
     
     iounit=io_file_unit()
     
     if(pe_id.eq.1) then
        open(unit=iounit,file=trim(prefix)//'_comm_R.dat',status='unknown',form='formatted')
     else
        iounit=stdout
     endif
     
     do mu=1,3
        do ir=1,nrpts
           sum_mod(mu)= 0.d0
           do i=1,num_wann
              do j=1,num_wann
                 sum_mod(mu)=sum_mod(mu)+    &
                      sqrt(real(gw_R_comm(i,j,mu,ir)*conjg(gw_R_comm(i,j,mu,ir))))
              enddo
           enddo
           write(iounit,*) mod_R(ir), sum_mod(mu)
           
        enddo
        write(iounit,*)
     enddo
     
     close(iounit)
     
     DEALLOCATE (sum_mod)
  endif !!! if resonant raman
  
  DEALLOCATE (mod_R,mod_R_ph)
  
  
  !$$$$$$$$$$$$$$$$$$$$
  ! Contour plot (to be done)
  !$$$$$$$$$$$$$$$$$$$$
  


end subroutine dump_localized_matelem
