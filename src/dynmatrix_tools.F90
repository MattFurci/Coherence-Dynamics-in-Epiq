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

!This module contains routines adpted from PWSCF group
subroutine read_header_dyn_matrix(ntyp,nat,ibrav,celldm,at,symm_type,i_dyn_unit)
  !
  use w90_constants, only : dp
  IMPLICIT NONE
  INTEGER, INTENT(out)    :: ntyp, nat, ibrav
  CHARACTER(LEN=9), INTENT(out) :: symm_type  
  REAL(kind=DP), INTENT(out) :: celldm(6), at(3,3)
  INTEGER, INTENT(IN) :: i_dyn_unit
  !
  !
  !INTERNAL
  !
  CHARACTER(LEN=175) :: line
  INTEGER :: nt,i,j


  READ(i_dyn_unit,'(a)') line

  IF (line(1:9).NE.'Dynamical') THEN
     write(6,*) 'Warning the Dynamical matrix file is incorrect'
     write(6,*) line(1:9)
     stop
  endif
 
  READ(i_dyn_unit,'(a)') line

  READ(i_dyn_unit,*) ntyp,nat,ibrav,(celldm(i),i=1,6)
  if (ibrav==0) then
     read (i_dyn_unit,'(a)') symm_type
     read (i_dyn_unit,*) ((at(i,j),i=1,3),j=1,3)
  end if
  IF (ntyp.GT.nat) then
     write(6,*)'Impossible, ntyp.gt.nat!!',ntyp
     stop
  endif
  


end subroutine read_header_dyn_matrix

!
!
!-----------------------------------------------------------------------
subroutine dyndia (xq, nmodes, nat, ntyp, ityp, amass, iudyn, dyn, w2)
  !-----------------------------------------------------------------------
  !
  !   This routine diagonalizes the dynamical matrix and returns
  !   displacement patterns in "dyn". The frequencies are written
  !   on output from this routine.
  !
  !
  use w90_constants, only :dp
  implicit none
  !
  !   first the dummy variables
  !
  integer :: nmodes, nat, ntyp, ityp (nat), iudyn
  ! input: the total number of modes
  ! input: the number of atoms
  ! input: the number of types
  ! input: the types of atoms
  ! input: the unit with the dynamical matrix

  real(DP) :: xq (3), amass (ntyp), w2 (3 * nat)
  ! input: q vector
  ! input: the masses
  ! output: the frequencies squared
  complex(DP) :: dyn (3 * nat, nmodes)
  ! input: the dynamical matrix
  !
  !   here the local variables
  !
  integer :: nta, ntb, nu_i, nu_j, mu, na, nb, i
  ! counters

  real(DP) :: rydthz, rydcm1, w1, unorm
  ! conversion from a.u. to terahertz
  ! conversion from a.u. to cm^-1
  ! the frequency
  ! norm of u

  complex(DP) :: z (3 * nat, 3 * nat)
  ! the eigenvectors

  !
  ! fill the second half of the matrix (imposing hermiticity !)
  !
  do nu_i = 1, nmodes
     do nu_j = 1, nu_i
        dyn (nu_i, nu_j) = 0.5d0 * (dyn (nu_i, nu_j) + &
                             CONJG(dyn (nu_j, nu_i) ) )
        dyn (nu_j, nu_i) = CONJG(dyn (nu_i, nu_j) )
     enddo
  enddo
  !
  ! divide the dynamical matrix by the masses
  !
  do nu_i = 1, nmodes
     na = (nu_i - 1) / 3 + 1
     nta = ityp (na)
     do nu_j = 1, nmodes
        nb = (nu_j - 1) / 3 + 1
        ntb = ityp (nb)
        dyn (nu_i, nu_j) = dyn (nu_i, nu_j)  / sqrt (amass (nta) * amass (ntb) )
     enddo
  enddo
  !
  ! solve the eigenvalue problem
  !
!  call cdiagh (nmodes, dyn, 3 * nat, w2, z)
  call cdiagh2(nmodes,dyn,3*nat,w2,z)

  !
  !     conversion factors  ryd=>thz e ryd=>1/cm
  !
  rydthz = 13.6058d0 * 241.796d0
  rydcm1 = 13.6058d0 * 8065.5d0
  !
  !    Writes on output the displacements and the normalized frequencies.
  !
! WRITE( 6, 9000) (xq (i), i = 1, 3)
  if (iudyn /= 0) write (iudyn, 9000) (xq (i), i = 1, 3)

9000 format(/,5x,'Diagonalizing the dynamical matrix', &
       &       //,5x,'q = ( ',3f14.9,' ) ',//,1x,74('*'))
  dyn (:,:) = (0.d0, 0.d0)
  do nu_i = 1, nmodes
     w1 = sqrt (abs (w2 (nu_i) ) )
     if (w2 (nu_i) < 0.d0) w1 = - w1
!    WRITE( 6, 9010) nu_i, w1 * rydthz, w1 * rydcm1
     if (iudyn /= 0) write (iudyn, 9010) nu_i, w1 * rydthz, w1 * rydcm1
9010 format   (5x,'omega(',i2,') =',f15.6,' [THz] =',f15.6,' [cm-1]')
     !
     ! write displacements onto matrix dyn
     !
     unorm = 0.d0
     do mu = 1, 3 * nat
        na = (mu - 1) / 3 + 1
        dyn (mu, nu_i) = z (mu, nu_i) / sqrt (amass (ityp (na) ) )
        unorm = unorm + dyn (mu, nu_i) * CONJG(dyn (mu, nu_i) )
     enddo
     if (iudyn /= 0) write (iudyn, '(" (",6f10.6," ) ")') &
          (dyn (mu, nu_i) / sqrt (unorm) , mu = 1, 3 * nat)
  enddo
! WRITE( 6, '(1x,74("*"))')
  if (iudyn /= 0) write (iudyn, '(1x,74("*"))')
  return

end subroutine dyndia


!------------------------------------------------------------------------
subroutine dyndia2modes (nat,nmodes,ntyp,ityp,amass,zz_dyndiag,zz_modes,w)
  !-----------------------------------------------------------------------
  !
  !   The eigenvector/eigenvalue obtained with dyndia are made
  !   consistent with those of the modes file.
  !
  use w90_constants, only :dp, ryd2ev
  implicit none
  integer nat, ntyp, ityp(nat),nmodes
  real(DP) amass(ntyp)
  real(DP) w(3*nat)
  complex(DP) zz_dyndiag(3*nat,3*nat),zz_modes(3*nat,3*nat)
  !
  !internal
  !
  integer i,j,na,l,nu
  real(DP) dummy


  zz_modes=zz_dyndiag

  do i=1,nmodes
     dummy = 0.0
     do j=1,nmodes
        dummy=dummy+abs(zz_modes(j,i))**2
     end do
     dummy = sqrt(dummy)
     do na = 1,nat
        do l=1,3
           zz_dyndiag((na-1)*3+l,i)=zz_modes((na-1)*3+l,i)/dummy
        enddo
     end do
  enddo

  do i=1,nmodes
     do j=1,nmodes
        na = (j - 1) / 3 + 1
        zz_modes(j,i)=zz_dyndiag(j,i)/sqrt(amass(ityp(na)))
     enddo
  enddo

  do nu = 1, nmodes
     if(w(nu) < 0.d0) then
        w(nu)= -sqrt(abs(w(nu)))* ryd2ev
     else
        w(nu)= sqrt(abs(w(nu)))* ryd2ev
     endif
  enddo


end subroutine dyndia2modes

!-----------------------------------------------------------------------
subroutine dyndiag (nat,ntyp,amass,ityp,dyn,w2,z)
  !-----------------------------------------------------------------------
  !
  !   diagonalise the dynamical matrix
  !   On output: w2 = energies, z = displacements
  !
  use w90_constants, only :dp
  implicit none
  ! input
  integer nat, ntyp, ityp(nat)
  complex(DP) dyn(3,3,nat,nat)
  real(DP) amass(ntyp)
  ! output
  real(DP) w2(3*nat)
  complex(DP) z(3*nat,3*nat)
  ! local
  real(DP) diff, dif1, difrel
  integer nat3, na, nta, ntb, nb, ipol, jpol, i, j
  complex(DP), allocatable :: dyn2(:,:)
  !
  !  fill the two-indices dynamical matrix
  !
  nat3 = 3*nat
  allocate(dyn2 (nat3, nat3))
  !
  do na = 1,nat
     do nb = 1,nat
        do ipol = 1,3
           do jpol = 1,3
              dyn2((na-1)*3+ipol, (nb-1)*3+jpol) = dyn(ipol,jpol,na,nb)
           end do
        end do
     end do
  end do
  !
  !  impose hermiticity
  !
  diff = 0.d0
  difrel=0.d0
  do i = 1,nat3
     dyn2(i,i) = cmplx( DBLE(dyn2(i,i)),0.d0,kind=DP)
     do j = 1,i - 1
        dif1 = abs(dyn2(i,j)-CONJG(dyn2(j,i)))
        if ( dif1 > diff .and. &
             max ( abs(dyn2(i,j)), abs(dyn2(j,i))) > 1.0d-6) then
           diff = dif1
           difrel=diff / min ( abs(dyn2(i,j)), abs(dyn2(j,i)))
        end if
        dyn2(i,j) = 0.5* (dyn2(i,j)+CONJG(dyn2(j,i)))
        dyn2(j,i) = CONJG(dyn2(i,j))
     end do
  end do
  if ( diff > 1.d-6 ) write (6,'(5x,"Max |d(i,j)-d*(j,i)| = ",f9.6,/,5x, &
       & "Max |d(i,j)-d*(j,i)|/|d(i,j)|: ",f8.4,"%")') diff, difrel*100
  !
  !  divide by the square root of masses
  !
  do na = 1,nat
     nta = ityp(na)
     do nb = 1,nat
        ntb = ityp(nb)
        do ipol = 1,3
           do jpol = 1,3
             dyn2((na-1)*3+ipol, (nb-1)*3+jpol) = &
                  dyn2((na-1)*3+ipol, (nb-1)*3+jpol) / &
                  sqrt(amass(nta)*amass(ntb))
          end do
       end do
    end do
 end do
 !
 !  diagonalisation
 !
 call cdiagh2(nat3,dyn2,nat3,w2,z)
 !
 deallocate(dyn2)
 !
 !  displacements are eigenvectors divided by sqrt(amass)
 !
 do i = 1,nat3
    do na = 1,nat
       nta = ityp(na)
       do ipol = 1,3
          z((na-1)*3+ipol,i) = z((na-1)*3+ipol,i)/ sqrt(amass(nta))
       end do
    end do
 end do
 !
 return
end subroutine dyndiag

!-----------------------------------------------------------------------
subroutine cdiagh2 (n,h,ldh,e,v)
  !-----------------------------------------------------------------------
  !
  !   calculates all the eigenvalues and eigenvectors of a complex
  !   hermitean matrix H . On output, the matrix is unchanged
  !
  use w90_constants, only: dp
  implicit none
  !
  ! on INPUT
  integer          n,       &! dimension of the matrix to be diagonalized
       &           ldh       ! leading dimension of h, as declared
  ! in the calling pgm unit
  complex(DP)  h(ldh,n)  ! matrix to be diagonalized
  !
  ! on OUTPUT
  real(DP)     e(n)      ! eigenvalues
  complex(DP)  v(ldh,n)  ! eigenvectors (column-wise)
  !
  ! LOCAL variables (LAPACK version)
  !
  integer          lwork,   &! aux. var.
       &           ILAENV,  &! function which gives block size
       &           nb,      &! block size
       &           info      ! flag saying if the exec. of libr. routines was ok
  !
  real(DP), allocatable::   rwork(:)
  complex(DP), allocatable:: work(:)
  !
  !     check for the block size
  !
  nb = ILAENV( 1, 'ZHETRD', 'U', n, -1, -1, -1 )
  if (nb.lt.1) nb=max(1,n)
  if (nb.eq.1.or.nb.ge.n) then
     lwork=2*n-1
  else
     lwork = (nb+1)*n
  endif
  !
  ! allocate workspace
  !
  call ZCOPY(n*ldh,h,1,v,1)
  allocate(work (lwork))
  allocate(rwork (3*n-2))
  call ZHEEV('V','U',n,v,ldh,e,work,lwork,rwork,info)
  if(info.ne.0) then
     write(6,*) 'cdiagh2:info =/= 0, info=',abs(info)
     stop
  endif
  ! deallocate workspace
  deallocate(rwork)
  deallocate(work)
  !
  return
end subroutine cdiagh2


subroutine write_dyn_on_file (xq, phi, nat, iudyn)
  !-----------------------------------------------------------------------
  USE w90_constants, only : DP
  implicit none
  ! input variables
  integer :: iudyn, nat
  ! unit number
  ! number of atom in the unit cell
  complex(DP) :: phi (3, 3, nat, nat)
  !  the dynamical matrix
  real(DP) :: xq (3)
  ! the q vector
  ! local variables

  integer :: na, nb, icar, jcar
  ! counters on atoms
  ! cartesian coordinate counters
  write (iudyn, 9000) (xq (icar), icar = 1, 3)
  do na = 1, nat
     do nb = 1, nat
        write (iudyn, '(2i3)') na, nb
        do icar = 1, 3
!           write (iudyn, '(3e24.12)') (phi(icar,jcar,na,nb), jcar=1,3)
           write (iudyn, '(3(2f12.8,2x))') (phi(icar,jcar,na,nb), jcar=1,3)
        enddo
     enddo
  enddo

  return
9000 format(/,5x,'Dynamical  Matrix in cartesian axes', &
       &       //,5x,'q = ( ',3f14.9,' ) ',/)
end subroutine write_dyn_on_file

!
!Routine taken from Quantum ESPRESSO
!-----------------------------------------------------------------------

subroutine write_longheader_dyn_matrix(i_dyn_unit,ntyp,nat,ibrav, &
     symm_type,celldm,at,ityp,atm,amass,tau)
  IMPLICIT NONE
  integer, parameter         :: DP = selected_real_kind(15,300)
  !
  INTEGER :: i_dyn_unit
  INTEGER :: ntyp,nat,ibrav
  INTEGER :: ityp(nat)
  REAL(DP) ::  celldm(6), at(3,3),amass(ntyp),tau(3,nat)
  CHARACTER(LEN=3)  :: atm(ntyp)
  CHARACTER(LEN=9)  ::  symm_type
  CHARACTER(LEN=75) :: line
  CHARACTER(LEN=75) title
  ! internal
  INTEGER :: nt,na,i,j

  !
  !                                     
  ! write on file information on the system
  !               

  write (i_dyn_unit, '("Dynamical matrix file")')
  write (i_dyn_unit, '(a)') 'Produced by epiq.x '
  
  write (i_dyn_unit, '(i3,i5,i3,6f11.7)') ntyp, nat, ibrav, celldm
  
  if (ibrav==0) then
     write (i_dyn_unit,'(a)') symm_type
     write (i_dyn_unit,'(2x,3f15.9)') ((at(i,j),i=1,3),j=1,3)
  end if
  do nt = 1, ntyp
     write (i_dyn_unit, * ) nt, ' '' ', atm (nt) , ' '' ', amass (nt)
  enddo
  do na = 1, nat
     write (i_dyn_unit, '(2i5,3f15.7)') na, ityp (na) , (tau (j, na) , j = 1, 3)
  enddo
  
  
end subroutine write_longheader_dyn_matrix

!
! This routine is similar to read_file in q2r, but somewhat simpler
!
! warning here nat needs to have the correct dimension before entering
! the subroutine. This is wrong and should be changed.
! phi_q is defined nat. So one should introduce nat with a use
! and nat_local passed to the subroutine.
!
!----------------------------------------------------------------------------
SUBROUTINE read_dyn_star( iudyn, nqs, xq,  ityp, &
                      ntyp, nat, ibrav, symm_type, celldm, at, atm, amass, tau, phiq )
  !----------------------------------------------------------------------------
  !
!  USE kinds, ONLY : DP
  use w90_constants, only :dp
  !
  IMPLICIT NONE
  !
  REAL(DP), PARAMETER :: eps8=1.D-8
  ! I/O variables
  LOGICAL :: lrigid
  INTEGER :: nqs, ntyp, nat, ibrav, iudyn,ityp(nat)
  REAL(DP) :: epsil(3,3),tau(3,nat)
  complex(dp) :: zeu(3,3)
  REAL(DP) :: xq(3,48), celldm(6), at(3,3), amass(ntyp)
  CHARACTER(LEN=3) atm(ntyp)
  CHARACTER(LEN=9) symm_type
  ! local variables
  INTEGER :: ntyp1,nat1,ibrav1,ityp1
  INTEGER :: i, j, na, nb, nt
  REAL(DP) :: tau1(3), amass1, at1(3,3), celldm1(6), q2
  REAL(DP) :: phir(3),phii(3)
  complex(dp) :: phiq(3,3,nat,nat,48)
  CHARACTER(LEN=75) :: line
  CHARACTER(LEN=3)  :: atm1
  CHARACTER(LEN=9) symm_type1
  LOGICAL, SAVE :: first =.TRUE.
  !
  READ(iudyn,*) 
  READ(iudyn,*) 
  IF (first) THEN
     !
     ! read cell information from file
     !
     READ(iudyn,*) ntyp,nat,ibrav,(celldm(i),i=1,6)
     if (ibrav==0) then
        read (iudyn,'(a)') symm_type
        read (iudyn,*) ((at(i,j),i=1,3),j=1,3)
     end if

     IF (ntyp.GT.nat) then
        write(6,*) 'read_f : ntyp.gt.nat!!',ntyp,nat
        stop
     endif
     DO nt = 1,ntyp
        READ(iudyn,*) i,atm(nt),amass(nt)
        IF (i.NE.nt) then
           write(6,*) 'read_f : wrong nt data read ',nt
           stop
        endif
     END DO

     DO na=1,nat
        READ(iudyn,*) i,ityp(na),(tau(j,na),j=1,3)
        IF (i.NE.na) then
           write(6,*) 'read_f : wrong na data read ',na
           stop
        endif
     END DO

     !
     !
     first=.FALSE.
     lrigid=.FALSE.
     !
  ELSE
     !
     ! check cell information with previous one
     !
     READ(iudyn,*) ntyp1,nat1,ibrav1,(celldm1(i),i=1,6)
     IF (ntyp1.NE.ntyp) then
        write(6,*) 'read_f : wrong ntyp',ntyp1,ntyp
        stop
     end IF
     IF (nat1.NE.nat)   then
        write(6,*) 'read_f : wrong nat',nat1,nat
        stop
     endif
     IF (ibrav1.NE.ibrav) then
        write(6,*) 'read_f : wrong ibrav',ibrav1,ibrav
        stop
     endif
     DO i=1,6
        IF( abs (celldm1(i)-celldm(i)) > eps8 ) then
           write(6,*) 'read_f : wrong celldm'
           stop
        endif
        
     END DO
     if (ibrav==0) then
         read (iudyn,'(a)') symm_type1
         if (symm_type1 /= symm_type) then
            write(6,*) 'read_f : wrong symm_type for ibrav=0',symm_type1
            stop
         endif
         read (iudyn,*) ((at1(i,j),i=1,3),j=1,3)
         do i=1,3
            do j=1,3
               if( abs (at1(i,j)-at(i,j)) > eps8) then
                  write(6,*) 'read_f : wrong at(i,j)',i+3*(j-1)
                  stop
               end if
            end do
         end do
     end if
     DO nt = 1,ntyp
        READ(iudyn,*) i,atm1,amass1
        IF (i.NE.nt) then
           write(6,*)'read_f : wrong nt data read',nt
           stop
        endif
        IF (atm1.NE.atm(nt)) then
           write(6,*) 'read_f : wrong atm for nt=',nt
           stop
        endif
        IF (abs(amass1-amass(nt)) > eps8 ) then
           write(6,*) 'read_f : wrong amass for nt=',nt
           stop
        end IF
     END DO
     DO na=1,nat
        READ(iudyn,*) i,ityp1,(tau1(j),j=1,3)
        IF (i.NE.na) then
           write(6,*) 'read_f : wrong na data read',na
           stop
        end IF
        IF (ityp1.NE.ityp(na)) then
           write(6,*) 'read_f : wrong ityp',na
           stop
        end IF
        IF ( abs (tau1(1)-tau(1,na)) > eps8 .OR. &
             abs (tau1(2)-tau(2,na)) > eps8 .OR. &
             abs (tau1(3)-tau(3,na)) > eps8 ) then
           write(6,*)'read_f : wrong tau',na
        end IF
     END DO
  END IF
  !
  !
  nqs = 0
100 CONTINUE
  READ(iudyn,*)
  READ(iudyn,'(a)') line

  IF (line(6:14).NE.'Dynamical') THEN
     IF (nqs.EQ.0) then
        write(6,*)'read :  stop with nqs=0 !!'
        stop
     endif
     q2 = xq(1,nqs)**2 + xq(2,nqs)**2 + xq(3,nqs)**2
     IF (q2.NE.0.d0) RETURN
     DO WHILE (line(6:15).NE.'Dielectric') 
        READ(iudyn,'(a)',err=200, END=200) line
     END DO
     lrigid=.TRUE.
     READ(iudyn,*) ((epsil(i,j),j=1,3),i=1,3)
     READ(iudyn,*)
     READ(iudyn,*)
     READ(iudyn,*)
     WRITE (*,*) 'macroscopic fields =',lrigid
     WRITE (*,'(3f10.5)') ((epsil(i,j),j=1,3),i=1,3)
     DO na=1,nat
        READ(iudyn,*)
!        READ(iudyn,*) ((zeu(i,j,na),j=1,3),i=1,3)
        READ(iudyn,*) ((zeu(i,j),j=1,3),i=1,3)
!        WRITE (*,*) ' na= ', na
!        WRITE (*,'(3f10.5)') ((zeu(i,j,na),j=1,3),i=1,3)
     END DO
     RETURN
!200  WRITE (*,*) ' Dielectric Tensor not found'
 200 continue
     lrigid=.FALSE.     
     RETURN
  END IF
  !

  nqs = nqs + 1
  READ(iudyn,*) 
  READ(iudyn,'(a)') line
  READ(line(11:75),*) (xq(i,nqs),i=1,3)
  READ(iudyn,*) 

  !
  DO na=1,nat
     DO nb=1,nat
        READ(iudyn,*) i,j
        IF (i.NE.na) then
           write(6,*)'read_f','wrong na read',na
           stop
        endif
        IF (j.NE.nb) then
           write(6,*) 'read_f : wrong nb read',nb
           stop
        end IF
        
        DO i=1,3
           READ (iudyn,*) (phir(j),phii(j),j=1,3)
           DO j = 1,3
              phiq (i,j,na,nb,nqs) = CMPLX (phir(j),phii(j))
           END DO
        END DO
     END DO
  END DO
  !
  go to 100
  !
end subroutine read_dyn_star



subroutine openfile_interp_modes(idynunit,interp_mode_file)
  use io_var, only :  stdout,io_file_unit,error
  use input_param, only: ordered_dyn_file
  use kq_points, only : nq_int
  use espresso_dynamical_matrix, only : nat
  use parallel_var, only:nd_nmbr, ionode,idx_q_pp,nproc,nd_fmt
  use w90_comms, only : comms_array_split,comms_barrier
  implicit none
  integer          :: idynunit
  integer          :: idynunit_out,int_tmp,pp
  integer          :: iq,iq_ph,dynmatrix_lgth,linenumber,n
  integer, dimension(nproc) :: counts,displs
  character (len=9):: nd_nmbr_loc 
  character (len=*):: interp_mode_file 
  character(LEN=256) :: kline

  if((ordered_dyn_file).and.(nq_int.gt.4).and.(nproc.gt.4))then
    if(ionode)then 

      idynunit=io_file_unit()
      open(unit=idynunit,file=trim(adjustl(interp_mode_file)),&
        status='unknown',form='formatted')
      rewind(idynunit)

      !call parallelize_index_array(nq_int,idx_q_pp)

      call comms_array_split(nq_int, counts, displs)


      dynmatrix_lgth = 3*nat*(1+nat)+5
      do pp =1,nproc
        linenumber =  (counts(pp))*dynmatrix_lgth

        WRITE( nd_nmbr_loc, nd_fmt ) pp


        idynunit_out = io_file_unit()
        open(unit=idynunit_out,file=trim(adjustl(interp_mode_file))//trim(nd_nmbr_loc)//'.tmp',&
          status='unknown',form='formatted')


        !print*,linenumber,dynmatrix_lgth
        do n =1,linenumber
          read(idynunit,'(a)') kline        
          write(idynunit_out,'(a)') kline        
        end do

        close(idynunit_out)
      end do

      close(idynunit)
    end if
    call comms_barrier()

    idynunit=io_file_unit()
    open(unit=idynunit,file=trim(adjustl(interp_mode_file))//nd_nmbr//'.tmp',&
      status='unknown',form='formatted')
  else
    idynunit=io_file_unit()
    open(unit=idynunit,file=trim(adjustl(interp_mode_file)),&
      status='unknown',form='formatted')
  end if
  rewind(idynunit)



end subroutine openfile_interp_modes


subroutine read_interp_modes(iqph,nq_buffer,nq_int,nat,w_interp,&
    zz_interp,xq,amass,celldm,ntyp,ityp,real_lattice,idynunit)
  USE w90_constants, only : dp,ryd2ev,bohr,twopi
  use utility, only : utility_cart_to_frac
  use parallel_var, only :  ionode, loop_percentage,pe_id,nproc
  use io_var, only :  error,err_str
  use input_param, only: ordered_dyn_file
  implicit none

  integer, intent(IN) :: nq_buffer,iqph,nq_int,idynunit,nat,ntyp
  integer, intent(IN) :: ityp(nat)
  real(kind=dp), intent(IN) :: amass(ntyp),real_lattice(3,3)
  real(kind=dp), intent(in)    :: xq(3,nq_int), celldm(6)
  real(kind=DP) :: w_interp(3*nat,nq_buffer)
  complex(kind=DP) :: zz_interp(3*nat,3*nat,nq_buffer)
  ! internal
  logical          :: lfound
  integer          :: iq,na,j,nu_i,nta,nu_j,nb,ntb,mu,jj,&
    dynmatrix_lgth,linenumber,n
  real(kind=dp)    :: xq_r(3),xq_s(3)
  real(kind=DP),allocatable :: z_dummy(:)
  character(LEN=256) :: kline

  zz_interp=CMPLX(0.d0,0.d0)
  w_interp=CMPLX(0.d0,0.d0)
  iq=0
  allocate(z_dummy(6*nat))

  rewind(idynunit)
  do 
    if(ordered_dyn_file)then
      if((nq_int.gt.4).and.(nproc.gt.4))then
      else
        dynmatrix_lgth = 3*nat*(1+nat)+5
        linenumber =  (iqph+iq-1)*dynmatrix_lgth
        !print*,linenumber,dynmatrix_lgth
        do n =1,linenumber
          read(idynunit,'()') 
        end do
      end if
    end if

    read(idynunit,'(a)') kline
    if(kline(6:13).eq.'Diagonal'.or.kline(6:13).eq.'diagonal') then
      read(idynunit,*)
      read(idynunit,'(a)') kline        
      !        read(kline(5:LEN(kline)),'(3f14.9)') xq_r(1),xq_r(2),xq_r(3)
      read(kline(11:LEN(kline)-1),*) xq_r(1),xq_r(2),xq_r(3)
      xq_r=xq_r*twopi/celldm(1)/bohr
      call utility_cart_to_frac(xq_r,xq_s,real_lattice)
        !print*,xq_s,' - ',xq(:,iqph+iq)
      lfound=.false.
      if(abs(xq_s(1)-xq(1,iqph+iq)).lt.1.d-4.and. &
        abs(xq_s(2)-xq(2,iqph+iq)).lt.1.d-4.and. &
        abs(xq_s(3)-xq(3,iqph+iq)).lt.1.d-4) then
        iq=iq+1           
        lfound=.true.
        if(ionode)&
          call loop_percentage('read_interp_modes',iq,nq_buffer,3)
      else if(ordered_dyn_file) then
        write(err_str,*)'not the expected q pts order.. try  ordered_dyn_file=.false.!',new_line('a'),'for q: ',&
          iqph+iq,trim(kline),"==",xq_s(:),new_line('a')," instead of",xq(:,iqph+iq),new_line('a'),'delta=',norm2(xq_s(:)-xq(:,iqph+iq)),real_lattice
        call error('read_interp_modes',err_str ,1)
      endif

      read(idynunit,*)

      do na=1,3*nat
        read(idynunit,'(a)') kline
        if(lfound) then
          !              read(kline(22:LEN(kline)),'(1f15.6)') w_interp(na,iq)
          read(kline(22:LEN(kline)),*) w_interp(na,iq)
        endif
        do j=1,nat
          read(idynunit,'(a)') kline
          read(kline(3:LEN(kline)-1),*) (z_dummy(jj),jj=1,6)
          if(lfound) then
            do jj=1,3
              zz_interp((j-1)*3+jj,na,iq)=CMPLX(z_dummy(2*(jj-1)+1),z_dummy(2*(jj-1)+2))
            enddo
          endif
        enddo
      enddo

      read(idynunit,'(a)') kline
      if(lfound) then
        !print*,'found: ',pe_id,iqph
        do nu_i = 1, 3*nat
          do mu = 1, 3 * nat
            na = (mu - 1) / 3 + 1
            zz_interp (mu, nu_i, iq) = zz_interp (mu, nu_i, iq)/sqrt(amass(ityp(na)))
          enddo
        enddo
        if((ordered_dyn_file).and.(nq_int.gt.4).and.(nproc.gt.4))then
          ! do nothing
        else
          rewind(idynunit)
        endif
      endif
    else
      write(6,*) kline(6:13)
      write(6,*) 'This is not an eigenstate (.modes) file'
      stop
    endif

    if(iq.eq.nq_buffer) exit
    if((iqph+iq-1).eq.nq_int) exit
  enddo

  w_interp=w_interp/3289.82801  !conversion ThZ to Rydberg
  w_interp=w_interp*ryd2eV

  !      9000 format(/,5x,'Diagonalizing the dynamical matrix', &
  !       &       //,5x,'q = ( ',3f14.9,' ) ',//,1x,74('*'))

  deallocate(z_dummy)
  return
end subroutine read_interp_modes


subroutine closefile_interp_modes(interp_mode_file)
  use io_var, only :  stdout,io_file_unit,error
  use input_param, only: ordered_dyn_file
  use parallel_var, only: ionode,nd_str,nproc,nd_fmt
  use kq_points, only : nq_int
  use w90_comms, only :comms_barrier
  use io_var, only :  delete_file
  implicit none
  integer          :: iproc
  character (len=*):: interp_mode_file 
  character (len=256) :: FNAME_out

  if((ordered_dyn_file).and.(nq_int.gt.4).and.(nproc.gt.4))then
    call comms_barrier()
    if(ionode)then 
      if(ordered_dyn_file)then
        do iproc=1,nproc
          WRITE( nd_str, nd_fmt ) iproc
          FNAME_out=trim(adjustl(interp_mode_file))//trim(nd_str)//'.tmp'
          call delete_file(FNAME_out)
        end do
      end if
    end if
  end if
end subroutine closefile_interp_modes


subroutine read_interp_dyn(iqph,nq_buffer,nq_int,nat,&
     dyn_interp,xq,real_lattice,celldm,idynunit)
  USE w90_constants, only : dp,ryd2ev,bohr,twopi
  use utility, only : utility_cart_to_frac
  use io_var, only : stdout,error,err_str

  implicit none

  integer, intent(IN) :: nq_buffer,iqph,nq_int,idynunit,nat
  real(kind=dp), intent(in)    :: xq(3,nq_int),real_lattice(3,3)
  real(kind=dp), intent(in)    :: celldm(6)
  complex(kind=DP) :: dyn_interp(3*nat,3*nat,nq_buffer)
! internal
  logical          :: lfound
  integer          :: iq,na,j,nu_i,nta,nu_j,nb,ntb,mu,jj,i,icar,jcar,naa,nbb,ios
  real(kind=dp)    :: xq_r(3),xq_s(3)
  real(kind=DP)    :: dynr(2,3,nat,3,nat)
  COMPLEX(kind=dp), allocatable :: phi(:,:,:,:)
  character(LEN=200) :: kline



  dyn_interp=CMPLX(0.d0,0.d0)
  rewind(idynunit)
  iq=0
  read(idynunit,*)
  do 
    !write(stdout,*),iq,nq_buffer,(iqph+iq-1),nq_int
     read(idynunit,'(a)',err=200,iostat=ios) kline
     if(kline(6:14).eq.'Dynamical'.or.kline(6:14).eq.'dynamical') then
       read(idynunit,*,err=200,iostat=ios)
       200 continue
       if(ios.ne.0) then 
         write(err_str,*) "reading error for q ",iqph+iq,': ',xq(:,iqph+iq)
         call error('read_interp_dyn',err_str,1)
       endif
        read(idynunit,'(a)') kline
!        read(kline(11:LEN(kline)),'(3f14.9)') xq_r(1),xq_r(2),xq_r(3)
        read(kline(11:LEN(kline)-1),*) xq_r(1),xq_r(2),xq_r(3)
        xq_r=xq_r*twopi/celldm(1)/bohr
        lfound=.false.
        call utility_cart_to_frac(xq_r,xq_s,real_lattice)
           !print*,xq_s,' - ',xq(:,iqph+iq)
        if(dabs(xq_s(1)-xq(1,iqph+iq)).lt.1.d-6.and.    &
             dabs(xq_s(2)-xq(2,iqph+iq)).lt.1.d-6.and.    &
             dabs(xq_s(3)-xq(3,iqph+iq)).lt.1.d-6) then
           iq=iq+1
           lfound=.true.
        endif
        read(idynunit,*)
        do na=1,nat
           do nb=1,nat
              read(idynunit,*) naa,nbb
              IF (na.NE.naa.OR.nb.NE.nbb) then
                 write(6,*) 'error rear_interp_dyn in reading file, wrong na,nb'
                 stop
              endif
              READ (idynunit, * ) ( (dynr (1, i, na, j, nb), dynr (2, i, na, j, nb) &
                   , j = 1, 3), i = 1, 3)
           enddo
        enddo
        if(lfound) then
           !print*,'found: ',iqph
           !print*,'found: ',pe_id,'-',iqph
           do i = 1, 3 * nat
              na = (i - 1) / 3 + 1
              icar = i - 3 * (na - 1)
              do j = 1, 3 * nat
                 nb = (j - 1) / 3 + 1
                 jcar = j - 3 * (nb - 1)
                 dyn_interp (i,j,iq) = CMPLX( dynr (1, icar, na, jcar, nb) , dynr (2, icar, na, jcar, nb) )
              enddo
           enddo
           rewind(idynunit)
         else
           !print*,'not found: ',iqph+iq, xq_s,'vs', xq(:,iqph+iq) 

        endif
!    else
!       write(6,*) 'This is not a dynamical matrix file'
     endif
     if(iq.eq.nq_buffer) exit
     if((iqph+iq-1).eq.nq_int) exit
  enddo



  return
end subroutine read_interp_dyn

subroutine find_irrq_in_open_qgrid(nq_irr, xq_irr, nq, xq_r, imap_irr)
  USE w90_constants, only : dp
  USE io_var, only : stdout,error
  implicit none
  integer, INTENT(IN) :: nq, nq_irr
  integer, INTENT(OUT) :: imap_irr(nq_irr)
  real(dp), INTENT(IN) :: xq_irr(3,nq_irr), xq_r(3,nq)
! internal
  integer :: iq, iq_irr, i_found

  i_found=0
  imap_irr=0

  do iq_irr=1,nq_irr
     do iq=1,nq
        if(dabs(xq_irr(1,iq_irr)-xq_r(1,iq)).lt.1.d-6.and.  &
             dabs(xq_irr(2,iq_irr)-xq_r(2,iq)).lt.1.d-6.and.  &
             dabs(xq_irr(3,iq_irr)-xq_r(3,iq)).lt.1.d-6) then
           i_found=i_found+1
           imap_irr(iq_irr)=iq
        endif

     enddo
  enddo

  if(i_found.ne.nq_irr) then
     write(stdout,*) 'irreducible grid q-points are not part of the open grid',i_found,'\=',nq_irr
     write(stdout,*) 'double check your dynq0 file'
     write(stdout,*) 'The program is stopped.'
     call error( 'dynmatrix_tools', 'Irreducible grid q-points are not part of the open grid: double check your dynq0 file', 2 )
  endif

end subroutine find_irrq_in_open_qgrid

!-----------------------------------------------------------------------
subroutine q2qstar_ph_nowrite (dyn, at, bg, nat, nsym, s, invs, irt, rtau, &
     nq, sxq, isq, imq,  phi_nonanal)
  !-----------------------------------------------------------------------
  ! Generates the dynamical matrices for the star of q and writes them on
  ! disk for later use.
  ! If there is a symmetry operation such that q -> -q +G then imposes on
  ! dynamical matrix those conditions related to time reversal symmetry.
  !
  use w90_constants, only : dp
  implicit none
  ! input variables
  integer :: nat, nsym, s (3, 3, 48), invs (48), irt (48, nat), &
       nq, isq (48), imq
  ! number of atoms in the unit cell
  ! number of symmetry operations
  ! the symmetry operations
  ! index of the inverse operations
  ! index of the rotated atom
  ! degeneracy of the star of q
  ! symmetry op. giving the rotated q
  ! index of -q in the star (0 if non present)

  complex(DP) :: dyn (3 * nat, 3 * nat)
  ! the input dynamical matrix. if imq.ne.0 the
  ! output matrix is symmetrized w.r.t. time-reversal
  
  real(DP) :: at (3, 3), bg (3, 3), rtau (3, 48, nat), sxq (3, 48)
  ! direct lattice vectors
  ! reciprocal lattice vectors
  ! for each atom and rotation gives the R vector involved
  ! list of q in the star
  !
  !  local variables
  integer :: na, nb, iq, nsq, isym, icar, jcar, i, j
  ! counters
  ! nsq: number of sym.op. giving each q in the list

  complex(DP) :: phi (3, 3, nat, nat), phi2 (3, 3, nat, nat)
  ! work space
  !
  complex(DP) :: phi_nonanal(3,3,nat,nat,48)

  ! Sets number of symmetry operations giving each q in the list
  !
  nsq = nsym / nq
  if (nsq * nq /= nsym) then
     write(6,*) 'q2star_ph', 'wrong degeneracy'
     stop
  endif

  !
  ! Writes dyn.mat. dyn(3*nat,3*nat) on the 4-index array phi(3,3,nat,nta)
  !
  do i = 1, 3 * nat
     na = (i - 1) / 3 + 1
     icar = i - 3 * (na - 1)
     do j = 1, 3 * nat
        nb = (j - 1) / 3 + 1
        jcar = j - 3 * (nb - 1)
        phi (icar, jcar, na, nb) = dyn (i, j)
     enddo
  enddo

  !
  ! Go to crystal coordinates
  !
  do na = 1, nat
     do nb = 1, nat
        call trntnsc (phi (1, 1, na, nb), at, bg, - 1)
     enddo
  enddo
  !
  ! If -q is in the list impose first of all the conditions coming from
  ! time reversal symmetry
  !

  if (imq /= 0) then
     phi2 (:,:,:,:) = (0.d0, 0.d0)
     isym = 1
     do while (isq (isym) /= imq)
        isym = isym + 1
     enddo
     call rotate_and_add_dyn (phi, phi2, nat, isym, s, invs, irt, &
          rtau, sxq (1, imq) )

     do na = 1, nat
        do nb = 1, nat
           do i = 1, 3
              do j = 1, 3
                 phi (i, j, na, nb) = 0.5d0 * (phi (i, j, na, nb) + &
                                        CONJG(phi2(i, j, na, nb) ) )
              enddo
           enddo
        enddo
     enddo
     phi2 (:,:,:,:) = phi (:,:,:,:)
     !
     ! Back to cartesian coordinates
     !
     do na = 1, nat
        do nb = 1, nat
           call trntnsc (phi2 (1, 1, na, nb), at, bg, + 1)
        enddo
     enddo

     !
     ! Saves 4-index array phi(3,3,nat,nta) on the dyn.mat. dyn(3*nat,3*nat)
     !
     do i = 1, 3 * nat
        na = (i - 1) / 3 + 1
        icar = i - 3 * (na - 1)
        do j = 1, 3 * nat
           nb = (j - 1) / 3 + 1
           jcar = j - 3 * (nb - 1)
           dyn (i, j) = phi2 (icar, jcar, na, nb)
        enddo
     enddo

  endif

  !
  ! For each q of the star rotates phi with the appropriate sym.op. -> phi
  !

  phi_nonanal=cmplx(0.d0,0.d0)

  do iq = 1, nq
     phi2 (:,:,:,:) = cmplx(0.d0, 0.d0)
     do isym = 1, nsym
        if (isq (isym) == iq) then
           call rotate_and_add_dyn (phi, phi2, nat, isym, s, invs, irt, &
                rtau, sxq (1, iq) )
        endif
     enddo
     phi2 (:,:,:,:) = phi2 (:,:,:,:) / DBLE (nsq)


     !
     ! Back to cartesian coordinates
     !
     do na = 1, nat
        do nb = 1, nat
           call trntnsc (phi2 (1, 1, na, nb), at, bg, + 1)
        enddo
     enddo
     
     !
     ! Writes the dynamical matrix in cartesian coordinates on file
     !
!     call write_dyn_on_file (sxq (1, iq), phi2, nat, iudyn)
!     if (imq == 0) then
        !
        ! if -q is not in the star recovers its matrix by time reversal
        !
!        do na = 1, nat
!           do nb = 1, nat
!              do i = 1, 3
!                 do j = 1, 3
!                    phi2 (i, j, na, nb) = CONJG(phi2 (i, j, na, nb) )
!                 enddo
!              enddo
!           enddo
!        enddo


        !
        ! and writes it (changing temporarily sign to q)
        !
!        sxq (:, iq) = - sxq (:, iq)
!        call write_dyn_on_file (sxq (1, iq), phi2, nat, iudyn)
!        sxq (:, iq) = - sxq (:, iq)
!     endif
     phi_nonanal(:,:,:,:,iq)=phi2 (:,:,:,:)

  enddo
  !
  return
end subroutine q2qstar_ph_nowrite



!-----------------------------------------------------------------------
subroutine rotate_and_add_dyn (phi, phi2, nat, isym, s, invs, irt, &
     rtau, sxq)
  !-----------------------------------------------------------------------
  !  Rotates a dynamical matrix (phi) in crystal coordinates according
  !  to the specified symmetry operation and add the rotated matrix
  !  to phi2.   phi is left unmodified.
  !
  use w90_constants, only : dp
  implicit none
  ! input variables

  integer :: nat, isym, s (3, 3, 48), invs (48), irt (48, nat)
  ! number of atoms in the unit cell
  ! index of the symm.op.
  ! the symmetry operations
  ! index of the inverse operations
  ! index of the rotated atom

  complex(DP) :: phi (3, 3, nat, nat), phi2 (3, 3, nat, nat)
  ! the input dyn.mat. in crystal coordinates
  ! the rotated dyn.mat. in crystal coordinates

  real(DP) :: rtau (3, 48, nat), sxq (3)
  ! for eaxh atom and rotation gives the R vector
  !involved
  ! the rotated q involved in this sym.op.
  !  local variables
  integer :: na, nb, sna, snb, ism1, i, j, k, l
  ! counters on atoms
  ! indices of rotated atoms
  ! index of the inverse symm.op.
  ! generic counters
  real(DP) :: arg
  ! argument of the phase
  complex(DP) :: phase, work
  ! auxiliary variable
  !
  real(DP) :: tpi


  parameter (tpi = 2.d0 * 3.14159265358979d0)
  ism1 = invs (isym)
  do na = 1, nat
     do nb = 1, nat
        sna = irt (isym, na)
        snb = irt (isym, nb)
        arg = (sxq (1) * (rtau (1, isym, na) - rtau (1, isym, nb) ) &
             + sxq (2) * (rtau (2, isym, na) - rtau (2, isym, nb) ) + sxq (3) &
             * (rtau (3, isym, na) - rtau (3, isym, nb) ) ) * tpi
        phase = CMPLX (cos (arg), - sin (arg), kind=DP )
        do i = 1, 3
           do j = 1, 3
              work = CMPLX (0.d0, 0.d0,kind=DP)
              do k = 1, 3
                 do l = 1, 3
                    work = work + s (i, k, ism1) * s (j, l, ism1) * phi (k, l, na, nb) &
                         * phase
                 enddo
              enddo
              phi2 (i, j, sna, snb) = phi2 (i, j, sna, snb) + work
           enddo
        enddo
     enddo
  enddo
  !
  return
end subroutine rotate_and_add_dyn

!
!-----------------------------------------------------------------------
subroutine trntnsc (phi, at, bg, iflg)
  !-----------------------------------------------------------------------
  !
  ! trasforms a COMPLEX tensor (like the dynamical matrix)
  ! from crystal to cartesian axis (iflg >=  1) or viceversa (iflg <= -1)
  !
  use w90_constants, only : dp
  implicit none

  integer :: iflg
  ! input: gives the versus of the trans.

  complex(DP) :: phi (3, 3)
  ! inp/out: the matrix to transform

  real(DP) :: at (3, 3), bg (3, 3)
  ! input: the direct lattice vectors
  ! input: the reciprocal lattice

  integer :: i, j, k, l
  !
  !  counters on polarizations
  ! /
  !/


  complex(DP) :: wrk (3, 3)
  ! a working array
  if (iflg.gt.0) then
     !
     ! forward transformation (crystal to cartesian axis)
     !

     call ZCOPY (9, phi, 1, wrk, 1)
     do i = 1, 3
        do j = 1, 3
           phi (i, j) = (0.d0, 0.d0)
           do k = 1, 3
              do l = 1, 3
                 phi (i, j) = phi (i, j) + wrk (k, l) * bg (i, k) * bg (j, l)
              enddo
           enddo
        enddo
     enddo
  else
     !
     ! backward transformation (cartesian to crystal axis)
     !
     do i = 1, 3
        do j = 1, 3
           wrk (i, j) = (0.d0, 0.d0)
           do k = 1, 3
              do l = 1, 3
                 wrk (i, j) = wrk (i, j) + phi (k, l) * at (k, i) * at (l, j)
              enddo
           enddo
        enddo
     enddo
     call ZCOPY (9, wrk, 1, phi, 1)
  endif
  return
end subroutine trntnsc
