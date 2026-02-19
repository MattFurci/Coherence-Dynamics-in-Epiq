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

subroutine file_count_line(iunit,nline)
  implicit none
  integer        ::  iunit,nline
  !
  character(256) ::  line
  integer        ::  ios
  

  nline=0

  !
  !  Count the lines.
  !
  do

     read ( iunit, '(a)', iostat = ios ) line

     if ( ios /= 0 ) then
        exit
     end if
     
     
     nline = nline + 1
     
  end do



end subroutine file_count_line

subroutine find_q_in_lambda_file(xq2find,sigma_,nsigma,nmodes,lw,lwom,lwf,lambda,nesting,dos,ef,omega_ph,&
     nlines,ilambdaunit,lfound,lsuccessive,stdout)
  use w90_constants, only : dp
  implicit none
  integer           :: stdout
  logical           :: lfound, lsuccessive
  integer           :: nsigma,nmodes,ilambdaunit,nlines
  real(kind=dp)     :: lambda(nsigma,nmodes),xq2find(3),sigma_(nsigma)
  real(kind=dp)     :: lw(nsigma,nmodes),lwom(nsigma,nmodes),lwf(nsigma,nmodes)
  real(kind=dp)     :: dos(nsigma),ef(nsigma),nesting(nsigma),omega_ph(nmodes)
!
  integer           :: iq,ilstart,iqline,j,imodes
  real(kind=dp)     :: xq_r(3),sigma
  character(LEN=256)  :: qline

  if(.not.lsuccessive) rewind(ilambdaunit)

  lfound=.false.
  do iqline=1,nlines
     read(ilambdaunit,'(a)') qline
     if(qline(1:12)==' #       q=[') then
        read(qline(13:),'(3f12.8)') (xq_r(j),j=1,3)
        if(dabs(xq_r(1)-xq2find(1)).lt.1.d-6.and. &        
             dabs(xq_r(2)-xq2find(2)).lt.1.d-6.and. &        
             dabs(xq_r(3)-xq2find(3)).lt.1.d-6) then
           lfound=.true.
           exit
        endif
     endif
  end do
  
  if(lfound) then
     
     do imodes=1,nmodes
        read(ilambdaunit,'(a)') qline
        read(qline(37:),*) omega_ph(imodes)
        do iqline=1,nsigma  
           read(ilambdaunit,*) sigma_(iqline),lw(iqline,imodes),lwom(iqline, imodes),&
                lwf(iqline, imodes),lambda(iqline, imodes),nesting(iqline),dos(iqline),ef(iqline)
          ! write(stdout,*) sigma_(iqline),lw(iqline,imodes),lwom(iqline, imodes),&
          !      lwf(iqline, imodes),lambda(iqline, imodes),nesting(iqline),dos(iqline),ef(iqline)
        enddo
     enddo
     
  endif
  

end  subroutine find_q_in_lambda_file

subroutine find_q_in_lambda_res_file(xq2find,sigma_,nsigma,nmodes,gamma_allen_res,lambda_res,&
dos,ef,omega_ph,num_wann,wan_start,wan_end,nlines,ilambdaunit,lfound,lsuccessive,stdout)
  use w90_constants, only : dp
  implicit none
  integer           :: stdout,num_wann
  logical           :: lfound, lsuccessive
  integer           :: nsigma,nmodes,ilambdaunit,nlines,wan_start,wan_end
  real(kind=dp)     :: gamma_allen_res(nsigma,nmodes,num_wann,num_wann),xq2find(3),sigma_(nsigma)
  real(kind=dp)     :: dos(nsigma),ef(nsigma),omega_ph(nmodes),lambda_res(nsigma,nmodes,num_wann,num_wann)
!
  integer           :: iq,ilstart,iqline,imodes,id,jd,i,j
  real(kind=dp)     :: xq_r(3),sigma
  character(LEN=256)  :: qline

  if(.not.lsuccessive) rewind(ilambdaunit)

  lfound=.false.
  do iqline=1,nlines
     read(ilambdaunit,'(a)') qline
     write(stdout,*) 'read line n.', qline
     if(qline(1:12)==' #       q=[') then
        read(qline(13:),'(3f12.8)') (xq_r(j),j=1,3)
        if(dabs(xq_r(1)-xq2find(1)).lt.1.d-6.and. &        
             dabs(xq_r(2)-xq2find(2)).lt.1.d-6.and. &        
             dabs(xq_r(3)-xq2find(3)).lt.1.d-6) then
           lfound=.true.
           exit
        endif
     endif
  end do
  
  if(lfound) then
     
     do imodes=1,nmodes
        read(ilambdaunit,'(a)') qline
        read(qline(37:),*) omega_ph(imodes)
        do iqline=1,nsigma  
           read(ilambdaunit,*) sigma_(iqline),dos(iqline),ef(iqline)
        do i=wan_start,wan_end
        do j=wan_start,wan_end
           read(ilambdaunit,*) id,jd,gamma_allen_res(iqline,imodes,i,j),lambda_res(iqline,imodes,i,j)
           !write(stdout,*) id,jd,gamma_allen_res(iqline,imodes,i,j),lambda_res(iqline,imodes,i,j)
        end do
        end do
        enddo
     enddo
     
  endif
  

end  subroutine find_q_in_lambda_res_file


