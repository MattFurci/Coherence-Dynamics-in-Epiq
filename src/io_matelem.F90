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

subroutine read_g_matelem(nq, nel_aux, num_bands, imap_irr, at, bg, recip_lattice, stdout)
  use w90_constants, only : dp,ryd2ev,amconv, bohr, twopi, cmplx_0
  use espresso_dynamical_matrix, only : nbnd_min,nbnd_max, nmodes,nat,ntyp,ibrav,celldm,&
    atm,amass,ityp,tau,w2,omega_ph,g_matrix,xk_r,xq, nq_irr, phi_q, nqs, xq_tpiba_pw, &
    lborn, nspin, noncolin
  use input_param, only : prefix, read_dumped_gR, calculation, read_modes,Fourier_interp_dyn, &
    use_alternative_dyn, prefix_alt_dyn, alternative_mass,elphmat_dir,fet,verbosity
  use io_var, only : io_file_unit,ios,error,err_str
  use wannier_window, only : eigval,num_kpts
  use symmetry_q
  use symmetry, only: irt
  use utility, only : utility_frac_to_cart, define_band_string
  use parallel_var, only: ionode,loop_percentage, idx_q_pp
  use w90_comms, only : comms_barrier,comms_allreduce,comms_reduce
  use header, only: epiq_section
  use parallel_var, only: parallelize_index_array

  implicit none
  integer       :: nq,  num_bands,stdout,iq, nq_max
  integer, intent(in) :: imap_irr(nq_irr)
  real(kind=dp) :: nel_aux, at(3,3),bg(3,3)
  complex(kind=dp), allocatable :: dyn(:,:,:)

  !internal
  integer                 :: iqph,lstr_j, iounit,i,j, nbnd_r, nk_r, nbnd,nu,k, irr_q
  integer                 :: na, nb, icar, jcar, ialt_dyn_unit, irred_q
  integer                 :: ntyp_local, nat_local, ibrav_local
  integer, allocatable    :: ityp_local(:)
  REAL(KIND=DP)           :: celldm_local(6), at_local(3,3)
  REAL(kind=dp)           :: xq_r(3), xq_s(3), recip_lattice(3,3)
  REAL(KIND=DP)           :: xqstar(3,48)
  REAL(KIND=DP), ALLOCATABLE           :: amass_local(:), tau_local(:,:)
  COMPLEX(KIND=DP), ALLOCATABLE :: phi_q_(:,:,:,:,:)
  CHARACTER(len=3)        :: band_i
  CHARACTER(len=3), allocatable ::  atm_local(:)
  CHARACTER(LEN=4)        :: postfix
  CHARACTER(LEN=9)                   ::  symm_type_local
  CHARACTER(len=256)        :: fname



  COMPLEX(kind=dp), ALLOCATABLE     :: zz(:,:,:)
  REAL(kind=dp), allocatable        :: eig(:,:)

  ! Order of k-points is the same from wannier90 and (0<ki<1), order of q-points is the one
  ! from elph calculation (usually different and -0.5<qi<0.5). Same number of k
  ! and q points
  !   write(stdout,'(/,1x,37("-"))')
  !   write(stdout,"(6x,'Reading el-ph mat elements',6x)")
  !   write(stdout,'(1x,37("-"),/)')

  call epiq_section('Reading el-ph mat elements')

  irr_q=1
  if (read_dumped_gR) then
       nq_max=nq
  else
  call parallelize_index_array(nq,idx_q_pp)
   nq_max = size(idx_q_pp)
   end if

  do iq=1,nq_max 
  if (read_dumped_gR) then
    iqph = iq
  else
  iqph = idx_q_pp(iq)
  end if
    call define_band_string(iqph,band_i,lstr_j)
    if(ionode)&
      call loop_percentage("",iqph,nq,3)

    iounit=io_file_unit()
    fname = trim(adjustl(elphmat_dir))//trim(adjustl(prefix))//'_elph.mat.q_'//band_i(1:lstr_j)
    open(unit=iounit,file=trim(adjustl(fname)),status='unknown',form='unformatted',IOSTAT=ios)
    if(ios.ne.0) call error('io_matelem','error opening '//fname,1)
    REWIND (iounit)
    READ (iounit) (xq_r(j),j=1,3)
    if(trim(verbosity).eq.'high')  then
      write(stdout,'(3x,"Reading file: ",a)') trim(fname)
      write(stdout,'(3x,"Read q-point : ",3(1x,f13.7))') xq_r(:)
    end if

    if(dabs(xq_r(1)-xq(1,iqph)).gt.1.d-6.or.&
      dabs(xq_r(2)-xq(2,iqph)).gt.1.d-6.or.&
      dabs(xq_r(3)-xq(3,iqph)).gt.1.d-6) then
      write(stdout,'("Inconsistent momentum number ",1i4," :")') iqph
      write(stdout,'("q (elphmat) = ( ",3f14.8," )")') (xq_r(j),j=1,3)
      write(stdout,'("q (input) = ( ",3f14.8," )")') (xq(j,iqph),j=1,3)
      stop
    endif

    if (.not.fet) READ (iounit) noncolin, nspin, lborn !REMOVE FOR VERSION 5.1 FET
    if (fet) noncolin=.false.
    if (fet) lborn=.false.
    if (fet) nspin=1
    READ (iounit) nel_aux

    READ (iounit) nbnd_min,nbnd_max,nbnd_r !nbnd_r = total number of bands in pw
    READ (iounit) nmodes, nk_r, nat, ntyp

    READ (iounit) ibrav,(celldm(j),j=1,6)

    if(nk_r.ne.num_kpts) then
      write(err_str,*) 'Inconsistent Wannier and elph_mat files, nk_r=',nk_r
      call error('io_matelem',err_str,2)
    endif

    if(iq.eq.1) allocate(atm(ntyp),amass(ntyp),ityp(nat),tau(3,nat))


    READ (iounit)  (atm(j),j=1,ntyp),(amass(j),j=1,ntyp), &
      (ityp(j),j=1,nat),((tau(j,i),j=1,3),i=1,nat)

    do j=1, ntyp
      if(alternative_mass(j).lt.0.d0) then
        amass(j)=amass(j)*amconv
      else
        amass(j)=alternative_mass(j)*amconv
      endif
    enddo


    nbnd=nbnd_max-nbnd_min+1 !nbnd_min,nbnd_max are read from PH

    if(nbnd.lt.num_bands) then
      write(stdout,*) 'not enough bands in PH   run, num_bands=',num_bands,'< nbnd=',nbnd
      stop
    endif

    !
    ! warning, here zz are actually the patterns that in this case are 1
    !

    if(iq.eq.1) then
      ALLOCATE(eig(num_bands,num_kpts))
      ALLOCATE(w2(nmodes,nq),omega_ph(nmodes,nq),xk_r(3,num_kpts))
      ALLOCATE(zz(nmodes,nmodes,nq))
      ALLOCATE(dyn(nmodes,nmodes,nq))

      if(Fourier_interp_dyn.or.use_alternative_dyn) ALLOCATE(phi_q(3,3,nat,nat,nq))
      if(Fourier_interp_dyn.or.use_alternative_dyn) phi_q = cmplx_0

      if(read_dumped_gR) then
        ALLOCATE(g_matrix(num_bands,num_bands,nmodes,1,1)) !saving memory hack
      else
        ALLOCATE(g_matrix(num_bands,num_bands,nmodes,num_kpts,nq_max))
      endif
    endif
    READ (iounit) (w2 (nu,iqph) , nu = 1, nmodes)
    READ (iounit) ((zz(i,j,iqph),i=1,nmodes),j=1,nmodes)   !eigenvectors in the QE basis
    READ (iounit) ((dyn(i,j,iqph),i=1,nmodes),j=1,nmodes)  ! eigenvectors divided by masses

    if(Fourier_interp_dyn.and..not.use_alternative_dyn) then
      phi_q(1:3,1:3,1:nat,1:nat,iqph)=cmplx_0
      do i = 1, 3 * nat
        na = (i - 1) / 3 + 1
        icar = i - 3 * (na - 1)
        do j = 1, 3 * nat
          nb = (j - 1) / 3 + 1
          jcar = j - 3 * (nb - 1)
          do nu=1,nmodes
            phi_q(icar,jcar,na,nb,iqph)=phi_q(icar,jcar,na,nb,iqph)+&
              conjg(dyn(i,nu,iqph))*  ( amass (ityp (na) ) )*w2(nu,iqph)* &
              dyn(j,nu,iqph)*  ( amass (ityp (nb) ) )
          enddo
        enddo
      enddo

    endif


    if(read_dumped_gR) then     !saving memory ack
      do k=1,num_kpts
        READ (iounit) (xk_r(i,k),i=1,3)
        READ (iounit) (eig(i,k),i=1,num_bands)

        do nu=1,nmodes
          READ (iounit) &
            ((g_matrix(j, i, nu, 1, 1),j=1,num_bands),i=1,num_bands)
        enddo
      enddo

    else
      do k=1,num_kpts
        READ (iounit) (xk_r(i,k),i=1,3)
        READ (iounit) (eig(i,k),i=1,num_bands)

        do nu=1,nmodes
          READ (iounit) &
            ((g_matrix(j, i, nu, k, iq),j=1,num_bands),i=1,num_bands)

        enddo
      enddo
    endif

    if(calculation.eq.'phonon_frequency_grid') then
      if(iq.eq.1) then
        allocate(irt_q(48,nat,nq_irr))
        allocate(rtau_q(3,48,nat,nq_irr))
        nsym_q=0
        nqs_q=0
        imq_q=0
        invs_q=0
        isq_q=0
        s_q=0
        irt_q=0
        rtau_q=0
        sxq_q=0
      endif
      do irr_q = 1,nq_irr
              write(stdout,*) 'iqph:', iqph
      if(imap_irr(irr_q).eq.iqph) then
              write(stdout,*) 'map_irr:', imap_irr(irr_q)
        call read_sym(nat,nsym_q(irr_q),nqs_q(irr_q),imq_q(irr_q),invs_q(1,irr_q),&
          isq_q(1,irr_q),s_q(1,1,1,irr_q),irt_q(1,1,irr_q),rtau_q(1,1,1,irr_q),&
          sxq_q(1,1,irr_q),at,bg,iounit)
        !irr_q=irr_q+1
      endif
      end do
    endif

    if(calculation.eq.'phonon_frequency') then
      if(iq.eq.1) then
        allocate(irt(48,nat))
        allocate(rtau(3,48,nat))
      endif
    endif

    close(iounit)        

  enddo !(over nq)
  !  if(old_format_dat) eigval=eig*ryd2eV
  if (.not.read_dumped_gR) then
     call comms_barrier()
   call comms_allreduce (w2(1,1),nmodes*nq,'SUM')
     call comms_allreduce (omega_ph(1,1),nmodes*nq,'SUM')
     call comms_allreduce (zz(1,1,1),nmodes*nmodes*nq,'SUM')
     call comms_allreduce (dyn(1,1,1),nmodes*nmodes*nq,'SUM')
     if(Fourier_interp_dyn.or.use_alternative_dyn) call comms_allreduce (phi_q(1,1,1,1,1),3*3*nat*nat*nq,'SUM')
     !sym
    if(calculation.eq.'phonon_frequency_grid') then
     call comms_reduce (nsym_q(1),nq_irr,'SUM')
     call comms_reduce (nqs_q(1),nq_irr,'SUM')
     call comms_reduce (imq_q(1),nq_irr,'SUM')
     call comms_reduce (invs_q(1,1),48*nq_irr,'SUM')
     call comms_reduce (isq_q(1,1),48*nq_irr,'SUM')
     call comms_reduce (s_q(1,1,1,1),3*3*48*nq_irr,'SUM')
     call comms_reduce (irt_q(1,1,1),48*nat*nq_irr,'SUM')
     call comms_reduce (rtau_q(1,1,1,1),3*48*nat*nq_irr,'SUM')
     call comms_reduce (sxq_q(1,1,1),3*48*nq_irr,'SUM')
     end if
    end if

  if(use_alternative_dyn) then

    write(stdout,*) 'Reading alternative dynamical matrices from files ', &
      trim(adjustl(prefix_alt_dyn))
    write(stdout,*) 'Number of dynamical matrix files is ', nq
     
      ALLOCATE ( phi_q_(3,3,nat,nat,48) )
    ALLOCATE ( ityp_local(nat) )
    ALLOCATE ( atm_local(ntyp) )
    ALLOCATE ( amass_local(ntyp) )
    ALLOCATE( tau_local(3,nat) )
    ALLOCATE( xq_tpiba_pw(3,nq) )

    nat_local=nat

    iqph=1
    irred_q=1

    do while(iqph.lt.nq)
      ialt_dyn_unit=io_file_unit()

      write(postfix,'(1I4)') irred_q
      open(unit=ialt_dyn_unit,file=trim(adjustl(prefix_alt_dyn))//trim(adjustl(postfix)),&
        status='unknown',form='formatted')
      rewind(ialt_dyn_unit)


      phi_q_=cmplx_0
      call read_dyn_star(ialt_dyn_unit, nqs, xqstar, ityp_local, &
        ntyp_local, nat_local, ibrav_local, symm_type_local, &
        celldm_local, at_local, atm_local, &
        amass_local, tau_local, phi_q_ )

      xq_r(1:3)=xq(1:3,iqph)
      call utility_frac_to_cart(xq_r,xq_s,recip_lattice)
      xq_s=xq_s*celldm(1)*bohr/twopi

      if(dabs(xq_s(1)-xqstar(1,1)).gt.1.d-6.or.dabs(xq_s(2)-xqstar(2,1)).gt.1.d-6.or. &
        dabs(xq_s(3)-xqstar(3,1)).gt.1.d-6) then
        write(stdout,'("Inconsistent momentum number ",1i4," :")') iqph
        write(stdout,'("q (alt_dyn) = ( ",3f14.8," )")') (xq_s(j),j=1,3)
        write(stdout,'("q (read) = ( ",3f14.8," )")') (xq(j,iqph),j=1,3)
        stop
      endif

      do irr_q=1,nqs
        xq_tpiba_pw(1:3,iqph-1+irr_q)=xqstar(1:3,irr_q)
        do icar=1,3
          do jcar=1,3
            do i=1,nat
              do j=1,nat
                phi_q(icar,jcar,i,j,iqph-1+irr_q)=phi_q_(icar,jcar,i,j,irr_q)
              enddo
            enddo
          enddo
        enddo
      enddo

      iqph=iqph+nqs
      irred_q=irred_q+1
      close(ialt_dyn_unit)
    enddo

    deallocate(phi_q_)
    deallocate(ityp_local)
    deallocate(tau_local)
    deallocate(atm_local)
    deallocate(amass_local)

  endif

  !write(stdout,*) '======================================================='




  deallocate(zz,eig)
  deallocate(dyn)

end subroutine read_g_matelem


subroutine read_g_matelem_ground(nq, nel_aux, num_bands, imap_irr, at, bg, recip_lattice, stdout)
  use w90_constants, only : dp,ryd2ev,amconv, bohr, twopi, cmplx_0
  use espresso_dynamical_matrix, only : nbnd_min,nbnd_max, nmodes,nat,ntyp,ibrav,celldm,&
    atm,amass,ityp,tau,w2,omega_ph,g_matrix,xk_r,xq, nq_irr, phi_q, nqs, xq_tpiba_pw, &
    lborn, nspin, noncolin
  use input_param, only : prefix_ground, read_dumped_gR, calculation, read_modes,Fourier_interp_dyn, &
    use_alternative_dyn, prefix_alt_dyn, alternative_mass,elphmat_dir,fet,verbosity
  use io_var, only : io_file_unit,ios,error,err_str
  use wannier_window, only : eigval,num_kpts
  use symmetry_q
  use symmetry, only: irt
  use utility, only : utility_frac_to_cart, define_band_string
  use parallel_var, only: ionode,loop_percentage, idx_q_pp
  use w90_comms, only : comms_barrier,comms_allreduce,comms_reduce
  use header, only: epiq_section
  use parallel_var, only: parallelize_index_array

  implicit none
  integer       :: nq,  num_bands,stdout,iq, nq_max
  integer, intent(in) :: imap_irr(nq_irr)
  real(kind=dp) :: nel_aux, at(3,3),bg(3,3)
  complex(kind=dp), allocatable :: dyn(:,:,:)

  !internal
  integer                 :: iqph,lstr_j, iounit,i,j, nbnd_r, nk_r, nbnd,nu,k, irr_q
  integer                 :: na, nb, icar, jcar, ialt_dyn_unit, irred_q
  integer                 :: ntyp_local, nat_local, ibrav_local
  integer, allocatable    :: ityp_local(:)
  REAL(KIND=DP)           :: celldm_local(6), at_local(3,3)
  REAL(kind=dp)           :: xq_r(3), xq_s(3), recip_lattice(3,3)
  REAL(KIND=DP)           :: xqstar(3,48)
  REAL(KIND=DP), ALLOCATABLE           :: amass_local(:), tau_local(:,:)
  COMPLEX(KIND=DP), ALLOCATABLE :: phi_q_(:,:,:,:,:)
  CHARACTER(len=3)        :: band_i
  CHARACTER(len=3), allocatable ::  atm_local(:)
  CHARACTER(LEN=4)        :: postfix
  CHARACTER(LEN=9)                   ::  symm_type_local
  CHARACTER(len=256)        :: fname



  COMPLEX(kind=dp), ALLOCATABLE     :: zz(:,:,:)
  REAL(kind=dp), allocatable        :: eig(:,:)

  ! Order of k-points is the same from wannier90 and (0<ki<1), order of q-points is the one
  ! from elph calculation (usually different and -0.5<qi<0.5). Same number of k
  ! and q points
  !   write(stdout,'(/,1x,37("-"))')
  !   write(stdout,"(6x,'Reading el-ph mat elements',6x)")
  !   write(stdout,'(1x,37("-"),/)')

  call epiq_section('Reading el-ph mat elements')

  irr_q=1
  
  if (read_dumped_gR) then
       nq_max=nq
  else
    call parallelize_index_array(nq,idx_q_pp)
    nq_max = size(idx_q_pp)
  end if

  do iq=1,nq_max 
  if (read_dumped_gR) then
    iqph = iq
  else
  iqph = idx_q_pp(iq)
  end if
    call define_band_string(iqph,band_i,lstr_j)
    if(ionode)&
      call loop_percentage("",iqph,nq,3)

    iounit=io_file_unit()
    fname = trim(adjustl(elphmat_dir))//trim(adjustl(prefix_ground))//'_elph.mat.q_'//band_i(1:lstr_j)
    open(unit=iounit,file=trim(adjustl(fname)),status='unknown',form='unformatted',IOSTAT=ios)
    if(ios.ne.0) call error('io_matelem','error opening '//fname,1)
    REWIND (iounit)
    READ (iounit) (xq_r(j),j=1,3)
    if(trim(verbosity).eq.'high')  then
      write(stdout,'(3x,"Reading file: ",a)') trim(fname)
      write(stdout,'(3x,"Read q-point : ",3(1x,f13.7))') xq_r(:)
    end if

    if(dabs(xq_r(1)-xq(1,iqph)).gt.1.d-6.or.&
      dabs(xq_r(2)-xq(2,iqph)).gt.1.d-6.or.&
      dabs(xq_r(3)-xq(3,iqph)).gt.1.d-6) then
      write(stdout,'("Inconsistent momentum number ",1i4," :")') iqph
      write(stdout,'("q (elphmat) = ( ",3f14.8," )")') (xq_r(j),j=1,3)
      write(stdout,'("q (input) = ( ",3f14.8," )")') (xq(j,iqph),j=1,3)
      stop
    endif

    if (.not.fet) READ (iounit) noncolin, nspin, lborn !REMOVE FOR VERSION 5.1 FET
    if (fet) noncolin=.false.
    if (fet) lborn=.false.
    if (fet) nspin=1
    READ (iounit) nel_aux

    READ (iounit) nbnd_min,nbnd_max,nbnd_r !nbnd_r = total number of bands in pw
    READ (iounit) nmodes, nk_r, nat, ntyp

    READ (iounit) ibrav,(celldm(j),j=1,6)

    if(nk_r.ne.num_kpts) then
      write(err_str,*) 'Inconsistent Wannier and elph_mat files, nk_r=',nk_r
      call error('io_matelem',err_str,2)
    endif

    if(iq.eq.1) allocate(atm(ntyp),amass(ntyp),ityp(nat),tau(3,nat))


    READ (iounit)  (atm(j),j=1,ntyp),(amass(j),j=1,ntyp), &
      (ityp(j),j=1,nat),((tau(j,i),j=1,3),i=1,nat)

    do j=1, ntyp
      if(alternative_mass(j).lt.0.d0) then
        amass(j)=amass(j)*amconv
      else
        amass(j)=alternative_mass(j)*amconv
      endif
    enddo


    nbnd=nbnd_max-nbnd_min+1 !nbnd_min,nbnd_max are read from PH

    if(nbnd.lt.num_bands) then
      write(stdout,*) 'not enough bands in PH   run, num_bands=',num_bands,'< nbnd=',nbnd
      stop
    endif

    !
    ! warning, here zz are actually the patterns that in this case are 1
    !

    if(iq.eq.1) then
      ALLOCATE(eig(num_bands,num_kpts))
      ALLOCATE(w2(nmodes,nq),omega_ph(nmodes,nq),xk_r(3,num_kpts))
      ALLOCATE(zz(nmodes,nmodes,nq))
      ALLOCATE(dyn(nmodes,nmodes,nq))

      if(Fourier_interp_dyn.or.use_alternative_dyn) ALLOCATE(phi_q(3,3,nat,nat,nq))
      if(Fourier_interp_dyn.or.use_alternative_dyn) phi_q = cmplx_0

      if(read_dumped_gR) then
        ALLOCATE(g_matrix(num_bands,num_bands,nmodes,1,1)) !saving memory hack
      else
        ALLOCATE(g_matrix(num_bands,num_bands,nmodes,num_kpts,nq_max))
      endif
    endif
    READ (iounit) (w2 (nu,iqph) , nu = 1, nmodes)
    READ (iounit) ((zz(i,j,iqph),i=1,nmodes),j=1,nmodes)   !eigenvectors in the QE basis
    READ (iounit) ((dyn(i,j,iqph),i=1,nmodes),j=1,nmodes)  ! eigenvectors divided by masses

    if(Fourier_interp_dyn.and..not.use_alternative_dyn) then
      phi_q(1:3,1:3,1:nat,1:nat,iqph)=cmplx_0
      do i = 1, 3 * nat
        na = (i - 1) / 3 + 1
        icar = i - 3 * (na - 1)
        do j = 1, 3 * nat
          nb = (j - 1) / 3 + 1
          jcar = j - 3 * (nb - 1)
          do nu=1,nmodes
            phi_q(icar,jcar,na,nb,iqph)=phi_q(icar,jcar,na,nb,iqph)+&
              conjg(dyn(i,nu,iqph))*  ( amass (ityp (na) ) )*w2(nu,iqph)* &
              dyn(j,nu,iqph)*  ( amass (ityp (nb) ) )
          enddo
        enddo
      enddo

    endif


    if(read_dumped_gR) then     !saving memory ack
      do k=1,num_kpts
        READ (iounit) (xk_r(i,k),i=1,3)
        READ (iounit) (eig(i,k),i=1,num_bands)

        do nu=1,nmodes
          READ (iounit) &
            ((g_matrix(j, i, nu, 1, 1),j=1,num_bands),i=1,num_bands)
        enddo
      enddo

    else
      do k=1,num_kpts
        READ (iounit) (xk_r(i,k),i=1,3)
        READ (iounit) (eig(i,k),i=1,num_bands)

        do nu=1,nmodes
          READ (iounit) &
            ((g_matrix(j, i, nu, k, iq),j=1,num_bands),i=1,num_bands)

        enddo
      enddo
    endif

    if(calculation.eq.'phonon_frequency_grid') then
      if(iq.eq.1) then
        allocate(irt_q(48,nat,nq_irr))
        allocate(rtau_q(3,48,nat,nq_irr))
        nsym_q=0
        nqs_q=0
        imq_q=0
        invs_q=0
        isq_q=0
        s_q=0
        irt_q=0
        rtau_q=0
        sxq_q=0
      endif
      do irr_q = 1,nq_irr
              write(stdout,*) 'iqph:', iqph
      if(imap_irr(irr_q).eq.iqph) then
              write(stdout,*) 'map_irr:', imap_irr(irr_q)
        call read_sym(nat,nsym_q(irr_q),nqs_q(irr_q),imq_q(irr_q),invs_q(1,irr_q),&
          isq_q(1,irr_q),s_q(1,1,1,irr_q),irt_q(1,1,irr_q),rtau_q(1,1,1,irr_q),&
          sxq_q(1,1,irr_q),at,bg,iounit)
        !irr_q=irr_q+1
      endif
      end do
    endif

    if(calculation.eq.'phonon_frequency') then
      if(iq.eq.1) then
        allocate(irt(48,nat))
        allocate(rtau(3,48,nat))
      endif
    endif

    close(iounit)        

  enddo !(over nq)
  !  if(old_format_dat) eigval=eig*ryd2eV
  if (.not.read_dumped_gR) then
     call comms_barrier()
   call comms_allreduce (w2(1,1),nmodes*nq,'SUM')
     call comms_allreduce (omega_ph(1,1),nmodes*nq,'SUM')
     call comms_allreduce (zz(1,1,1),nmodes*nmodes*nq,'SUM')
     call comms_allreduce (dyn(1,1,1),nmodes*nmodes*nq,'SUM')
     if(Fourier_interp_dyn.or.use_alternative_dyn) call comms_allreduce (phi_q(1,1,1,1,1),3*3*nat*nat*nq,'SUM')
     !sym
    if(calculation.eq.'phonon_frequency_grid') then
     call comms_reduce (nsym_q(1),nq_irr,'SUM')
     call comms_reduce (nqs_q(1),nq_irr,'SUM')
     call comms_reduce (imq_q(1),nq_irr,'SUM')
     call comms_reduce (invs_q(1,1),48*nq_irr,'SUM')
     call comms_reduce (isq_q(1,1),48*nq_irr,'SUM')
     call comms_reduce (s_q(1,1,1,1),3*3*48*nq_irr,'SUM')
     call comms_reduce (irt_q(1,1,1),48*nat*nq_irr,'SUM')
     call comms_reduce (rtau_q(1,1,1,1),3*48*nat*nq_irr,'SUM')
     call comms_reduce (sxq_q(1,1,1),3*48*nq_irr,'SUM')
     end if
    end if

  if(use_alternative_dyn) then

    write(stdout,*) 'Reading alternative dynamical matrices from files ', &
      trim(adjustl(prefix_alt_dyn))
    write(stdout,*) 'Number of dynamical matrix files is ', nq
     
      ALLOCATE ( phi_q_(3,3,nat,nat,48) )
    ALLOCATE ( ityp_local(nat) )
    ALLOCATE ( atm_local(ntyp) )
    ALLOCATE ( amass_local(ntyp) )
    ALLOCATE( tau_local(3,nat) )
    ALLOCATE( xq_tpiba_pw(3,nq) )

    nat_local=nat

    iqph=1
    irred_q=1

    do while(iqph.lt.nq)
      ialt_dyn_unit=io_file_unit()

      write(postfix,'(1I4)') irred_q
      open(unit=ialt_dyn_unit,file=trim(adjustl(prefix_alt_dyn))//trim(adjustl(postfix)),&
        status='unknown',form='formatted')
      rewind(ialt_dyn_unit)


      phi_q_=cmplx_0
      call read_dyn_star(ialt_dyn_unit, nqs, xqstar, ityp_local, &
        ntyp_local, nat_local, ibrav_local, symm_type_local, &
        celldm_local, at_local, atm_local, &
        amass_local, tau_local, phi_q_ )

      xq_r(1:3)=xq(1:3,iqph)
      call utility_frac_to_cart(xq_r,xq_s,recip_lattice)
      xq_s=xq_s*celldm(1)*bohr/twopi

      if(dabs(xq_s(1)-xqstar(1,1)).gt.1.d-6.or.dabs(xq_s(2)-xqstar(2,1)).gt.1.d-6.or. &
        dabs(xq_s(3)-xqstar(3,1)).gt.1.d-6) then
        write(stdout,'("Inconsistent momentum number ",1i4," :")') iqph
        write(stdout,'("q (alt_dyn) = ( ",3f14.8," )")') (xq_s(j),j=1,3)
        write(stdout,'("q (read) = ( ",3f14.8," )")') (xq(j,iqph),j=1,3)
        stop
      endif

      do irr_q=1,nqs
        xq_tpiba_pw(1:3,iqph-1+irr_q)=xqstar(1:3,irr_q)
        do icar=1,3
          do jcar=1,3
            do i=1,nat
              do j=1,nat
                phi_q(icar,jcar,i,j,iqph-1+irr_q)=phi_q_(icar,jcar,i,j,irr_q)
              enddo
            enddo
          enddo
        enddo
      enddo

      iqph=iqph+nqs
      irred_q=irred_q+1
      close(ialt_dyn_unit)
    enddo

    deallocate(phi_q_)
    deallocate(ityp_local)
    deallocate(tau_local)
    deallocate(atm_local)
    deallocate(amass_local)

  endif

  !write(stdout,*) '======================================================='




  deallocate(zz,eig)
  deallocate(dyn)

end subroutine read_g_matelem_ground


subroutine read_g_matelem_photo(nq, nel_aux, num_bands, imap_irr, at, bg, recip_lattice, stdout)
  use w90_constants, only : dp,ryd2ev,amconv, bohr, twopi, cmplx_0
  use photo_dynamical_matrix, only : nbnd_min_photo,nbnd_max_photo, nmodes_photo,nat_photo,ntyp_photo,ibrav_photo,celldm_photo,&
    atm_photo,amass_photo,ityp_photo,tau_photo,w2_photo,omega_ph_photo,g_matrix_photo,xk_r_photo,xq_photo, nq_irr_photo, phi_q_photo, &
    & nqs_photo, xq_tpiba_pw_photo, lborn_photo, nspin_photo, noncolin_photo
  use input_param, only : prefix, read_dumped_gR, calculation, read_modes,Fourier_interp_dyn, &
    use_alternative_dyn, prefix_alt_dyn, alternative_mass,elphmat_dir,fet,verbosity, prefix_ground, prefix_photo
  use io_var, only : io_file_unit,ios,error,err_str
  use wannier_window, only : eigval,num_kpts
  use symmetry_q
  use symmetry, only: irt
  use utility, only : utility_frac_to_cart, define_band_string
  use parallel_var, only: ionode,loop_percentage, idx_q_pp
  use w90_comms, only : comms_barrier,comms_allreduce,comms_reduce
  use header, only: epiq_section
  use parallel_var, only: parallelize_index_array

  implicit none
  integer       :: nq, num_bands, stdout, iq, nq_max
  integer, intent(in) :: imap_irr(nq_irr_photo)
  real(kind=dp) :: nel_aux, at(3,3),bg(3,3)
  complex(kind=dp), allocatable :: dyn(:,:,:)

  !internal
  integer                 :: iqph,lstr_j, iounit,i,j, nbnd_r, nk_r, nbnd,nu,k, irr_q
  integer                 :: na, nb, icar, jcar, ialt_dyn_unit, irred_q
  integer                 :: ntyp_local, nat_local, ibrav_local
  integer, allocatable    :: ityp_local(:)
  REAL(KIND=DP)           :: celldm_local(6), at_local(3,3)
  REAL(kind=dp)           :: xq_r(3), xq_s(3), recip_lattice(3,3)
  REAL(KIND=DP)           :: xqstar(3,48)
  REAL(KIND=DP), ALLOCATABLE           :: amass_local(:), tau_local(:,:)
  COMPLEX(KIND=DP), ALLOCATABLE :: phi_q_(:,:,:,:,:)
  CHARACTER(len=3)        :: band_i
  CHARACTER(len=3), allocatable ::  atm_local(:)
  CHARACTER(LEN=4)        :: postfix
  CHARACTER(LEN=9)                   ::  symm_type_local
  CHARACTER(len=256)        :: fname



  COMPLEX(kind=dp), ALLOCATABLE     :: zz(:,:,:)
  REAL(kind=dp), allocatable        :: eig(:,:)

  ! Order of k-points is the same from wannier90 and (0<ki<1), order of q-points is the one
  ! from elph calculation (usually different and -0.5<qi<0.5). Same number of k
  ! and q points
  !   write(stdout,'(/,1x,37("-"))')
  !   write(stdout,"(6x,'Reading el-ph mat elements',6x)")
  !   write(stdout,'(1x,37("-"),/)')

  call epiq_section('Reading el-ph mat elements')

  irr_q=1
 
  if (read_dumped_gR) then
       nq_max=nq
  else
    call parallelize_index_array(nq,idx_q_pp)
    nq_max = size(idx_q_pp)
  end if

  do iq=1,nq_max 
  if (read_dumped_gR) then
    iqph = iq
  else
  iqph = idx_q_pp(iq)
  end if
    call define_band_string(iqph,band_i,lstr_j)
    if(ionode)&
      call loop_percentage("",iqph,nq,3)

    iounit=io_file_unit()
    fname = trim(adjustl(elphmat_dir))//trim(adjustl(prefix_photo))//'_elph.mat.q_'//band_i(1:lstr_j)
    open(unit=iounit,file=trim(adjustl(fname)),status='unknown',form='unformatted',IOSTAT=ios)
    if(ios.ne.0) call error('io_matelem','error opening '//fname,1)
    REWIND (iounit)
    READ (iounit) (xq_r(j),j=1,3)
    if(trim(verbosity).eq.'high')  then
      write(stdout,'(3x,"Reading file: ",a)') trim(fname)
      write(stdout,'(3x,"Read q-point : ",3(1x,f13.7))') xq_r(:)
    end if

    if(dabs(xq_r(1)-xq_photo(1,iqph)).gt.1.d-6.or.&
      dabs(xq_r(2)-xq_photo(2,iqph)).gt.1.d-6.or.&
      dabs(xq_r(3)-xq_photo(3,iqph)).gt.1.d-6) then
      write(stdout,'("Inconsistent momentum number ",1i4," :")') iqph
      write(stdout,'("q (elphmat) = ( ",3f14.8," )")') (xq_r(j),j=1,3)
      write(stdout,'("q (input) = ( ",3f14.8," )")') (xq_photo(j,iqph),j=1,3)
      stop
    endif

    if (.not.fet) READ (iounit) noncolin_photo, nspin_photo, lborn_photo !REMOVE FOR VERSION 5.1 FET
    if (fet) noncolin_photo=.false.
    if (fet) lborn_photo=.false.
    if (fet) nspin_photo=1
    READ (iounit) nel_aux

    READ (iounit) nbnd_min_photo,nbnd_max_photo,nbnd_r !nbnd_r = total number of bands in pw
    READ (iounit) nmodes_photo, nk_r, nat_photo, ntyp_photo

    READ (iounit) ibrav_photo,(celldm_photo(j),j=1,6)

    if(nk_r.ne.num_kpts) then
      write(err_str,*) 'Inconsistent Wannier and elph_mat files, nk_r=',nk_r
      call error('io_matelem',err_str,2)
    endif

    if(iq.eq.1) allocate(atm_photo(ntyp_photo),amass_photo(ntyp_photo),ityp_photo(nat_photo),tau_photo(3,nat_photo))


    READ (iounit)  (atm_photo(j),j=1,ntyp_photo),(amass_photo(j),j=1,ntyp_photo), &
      (ityp_photo(j),j=1,nat_photo),((tau_photo(j,i),j=1,3),i=1,nat_photo)

    do j=1, ntyp_photo
      if(alternative_mass(j).lt.0.d0) then
        amass_photo(j)=amass_photo(j)*amconv
      else
        amass_photo(j)=alternative_mass(j)*amconv
      endif
    enddo


    nbnd=nbnd_max_photo-nbnd_min_photo+1 !nbnd_min,nbnd_max are read from PH

    if(nbnd.lt.num_bands) then
      write(stdout,*) 'not enough bands in PH   run, num_bands=',num_bands,'< nbnd=',nbnd
      stop
    endif

    !
    ! warning, here zz are actually the patterns that in this case are 1
    !

    if(iq.eq.1) then
      ALLOCATE(eig(num_bands,num_kpts))
      ALLOCATE(w2_photo(nmodes_photo,nq),omega_ph_photo(nmodes_photo,nq),xk_r_photo(3,num_kpts))
      ALLOCATE(zz(nmodes_photo,nmodes_photo,nq))
      ALLOCATE(dyn(nmodes_photo,nmodes_photo,nq))

      if(Fourier_interp_dyn.or.use_alternative_dyn) ALLOCATE(phi_q_photo(3,3,nat_photo,nat_photo,nq))
      if(Fourier_interp_dyn.or.use_alternative_dyn) phi_q_photo = cmplx_0

      if(read_dumped_gR) then
        ALLOCATE(g_matrix_photo(num_bands,num_bands,nmodes_photo,1,1)) !saving memory hack
      else
        ALLOCATE(g_matrix_photo(num_bands,num_bands,nmodes_photo,num_kpts,nq_max))
      endif
    endif
    READ (iounit) (w2_photo(nu,iqph) , nu = 1, nmodes_photo)
    READ (iounit) ((zz(i,j,iqph),i=1,nmodes_photo),j=1,nmodes_photo)   !eigenvectors in the QE basis
    READ (iounit) ((dyn(i,j,iqph),i=1,nmodes_photo),j=1,nmodes_photo)  ! eigenvectors divided by masses

    if(Fourier_interp_dyn.and..not.use_alternative_dyn) then
      phi_q_photo(1:3,1:3,1:nat_photo,1:nat_photo,iqph)=cmplx_0
      do i = 1, 3 * nat_photo
        na = (i - 1) / 3 + 1
        icar = i - 3 * (na - 1)
        do j = 1, 3 * nat_photo
          nb = (j - 1) / 3 + 1
          jcar = j - 3 * (nb - 1)
          do nu=1,nmodes_photo
            phi_q_photo(icar,jcar,na,nb,iqph)=phi_q_photo(icar,jcar,na,nb,iqph)+&
              conjg(dyn(i,nu,iqph))*  ( amass_photo (ityp_photo (na) ) )*w2_photo(nu,iqph)* &
              dyn(j,nu,iqph)*  ( amass_photo (ityp_photo (nb) ) )
          enddo
        enddo
      enddo

    endif


    if(read_dumped_gR) then     !saving memory ack
      do k=1,num_kpts
        READ (iounit) (xk_r_photo(i,k),i=1,3)
        READ (iounit) (eig(i,k),i=1,num_bands)

        do nu=1,nmodes_photo
          READ (iounit) &
            ((g_matrix_photo(j, i, nu, 1, 1),j=1,num_bands),i=1,num_bands)
        enddo
      enddo

    else
      do k=1,num_kpts
        READ (iounit) (xk_r_photo(i,k),i=1,3)
        READ (iounit) (eig(i,k),i=1,num_bands)

        do nu=1,nmodes_photo
          READ (iounit) &
            ((g_matrix_photo(j, i, nu, k, iq),j=1,num_bands),i=1,num_bands)

        enddo
      enddo
    endif

    if(calculation.eq.'phonon_frequency_grid') then
      if(iq.eq.1) then
        allocate(irt_q(48,nat_photo,nq_irr_photo))
        allocate(rtau_q(3,48,nat_photo,nq_irr_photo))
        nsym_q=0
        nqs_q=0
        imq_q=0
        invs_q=0
        isq_q=0
        s_q=0
        irt_q=0
        rtau_q=0
        sxq_q=0
      endif
      do irr_q = 1,nq_irr_photo
              write(stdout,*) 'iqph:', iqph
      if(imap_irr(irr_q).eq.iqph) then
              write(stdout,*) 'map_irr:', imap_irr(irr_q)
        call read_sym(nat_photo,nsym_q(irr_q),nqs_q(irr_q),imq_q(irr_q),invs_q(1,irr_q),&
          isq_q(1,irr_q),s_q(1,1,1,irr_q),irt_q(1,1,irr_q),rtau_q(1,1,1,irr_q),&
          sxq_q(1,1,irr_q),at,bg,iounit)
        !irr_q=irr_q+1
      endif
      end do
    endif

    if(calculation.eq.'phonon_frequency') then
      if(iq.eq.1) then
        allocate(irt(48,nat_photo))
        allocate(rtau(3,48,nat_photo))
      endif
    endif

    close(iounit)        

  enddo !(over nq)
  !  if(old_format_dat) eigval=eig*ryd2eV
  if (.not.read_dumped_gR) then
     call comms_barrier()
   call comms_allreduce (w2_photo(1,1),nmodes_photo*nq,'SUM')
     call comms_allreduce (omega_ph_photo(1,1),nmodes_photo*nq,'SUM')
     call comms_allreduce (zz(1,1,1),nmodes_photo*nmodes_photo*nq,'SUM')
     call comms_allreduce (dyn(1,1,1),nmodes_photo*nmodes_photo*nq,'SUM')
     if(Fourier_interp_dyn.or.use_alternative_dyn) call comms_allreduce (phi_q_photo(1,1,1,1,1),3*3*nat_photo*nat_photo*nq,'SUM')
     !sym
    if(calculation.eq.'phonon_frequency_grid') then
     call comms_reduce (nsym_q(1),nq_irr_photo,'SUM')
     call comms_reduce (nqs_q(1),nq_irr_photo,'SUM')
     call comms_reduce (imq_q(1),nq_irr_photo,'SUM')
     call comms_reduce (invs_q(1,1),48*nq_irr_photo,'SUM')
     call comms_reduce (isq_q(1,1),48*nq_irr_photo,'SUM')
     call comms_reduce (s_q(1,1,1,1),3*3*48*nq_irr_photo,'SUM')
     call comms_reduce (irt_q(1,1,1),48*nat_photo*nq_irr_photo,'SUM')
     call comms_reduce (rtau_q(1,1,1,1),3*48*nat_photo*nq_irr_photo,'SUM')
     call comms_reduce (sxq_q(1,1,1),3*48*nq_irr_photo,'SUM')
     end if
    end if

  if(use_alternative_dyn) then

    write(stdout,*) 'Reading alternative dynamical matrices from files ', &
      trim(adjustl(prefix_alt_dyn))
    write(stdout,*) 'Number of dynamical matrix files is ', nq

    ALLOCATE ( phi_q_(3,3,nat_photo,nat_photo,48) )
    ALLOCATE ( ityp_local(nat_photo) )
    ALLOCATE ( atm_local(ntyp_photo) )
    ALLOCATE ( amass_local(ntyp_photo) )
    ALLOCATE( tau_local(3,nat_photo) )
    ALLOCATE( xq_tpiba_pw_photo(3,nq) )

    nat_local=nat_photo 

    iqph=1
    irred_q=1

    do while(iqph.lt.nq)
      ialt_dyn_unit=io_file_unit()

      write(postfix,'(1I4)') irred_q
      open(unit=ialt_dyn_unit,file=trim(adjustl(prefix_alt_dyn))//trim(adjustl(postfix)),&
        status='unknown',form='formatted')
      rewind(ialt_dyn_unit)


      phi_q_=cmplx_0
      call read_dyn_star(ialt_dyn_unit, nqs_photo, xqstar, ityp_local, &
        ntyp_local, nat_local, ibrav_local, symm_type_local, &
        celldm_local, at_local, atm_local, &
        amass_local, tau_local, phi_q_ )

      xq_r(1:3)=xq_photo(1:3,iqph)
      call utility_frac_to_cart(xq_r,xq_s,recip_lattice)
      xq_s=xq_s*celldm_photo(1)*bohr/twopi

      if(dabs(xq_s(1)-xqstar(1,1)).gt.1.d-6.or.dabs(xq_s(2)-xqstar(2,1)).gt.1.d-6.or. &
        dabs(xq_s(3)-xqstar(3,1)).gt.1.d-6) then
        write(stdout,'("Inconsistent momentum number ",1i4," :")') iqph
        write(stdout,'("q (alt_dyn) = ( ",3f14.8," )")') (xq_s(j),j=1,3)
        write(stdout,'("q (read) = ( ",3f14.8," )")') (xq_photo(j,iqph),j=1,3)
        stop
      endif

      do irr_q=1,nqs_photo
        write(stdout,*) 'xqstar=',xqstar(1:3,irr_q)
        xq_tpiba_pw_photo(1:3,iqph-1+irr_q)=xqstar(1:3,irr_q)
        do icar=1,3
          do jcar=1,3
            do i=1,nat_photo
              do j=1,nat_photo
                phi_q_photo(icar,jcar,i,j,iqph-1+irr_q)=phi_q_(icar,jcar,i,j,irr_q)
              enddo
            enddo
          enddo
        enddo
      enddo

      iqph=iqph+nqs_photo
      irred_q=irred_q+1
      close(ialt_dyn_unit)
    enddo

    deallocate(phi_q_)
    deallocate(ityp_local)
    deallocate(tau_local)
    deallocate(atm_local)
    deallocate(amass_local)

  endif

  !write(stdout,*) '======================================================='




  deallocate(zz,eig)
  deallocate(dyn)

end subroutine read_g_matelem_photo



subroutine read_g_matelem_old(nq, nel_aux, num_bands, stdout)
  use w90_constants, only : dp,ryd2ev,bohr,cmplx_0,twopi
  use espresso_dynamical_matrix, only : nbnd_min,nbnd_max, nmodes,nat,ntyp,ibrav,celldm,&
    atm,amass,ityp,tau,w2,omega_ph,g_matrix,xk_r,xq, nq_irr, phi_q, nqs, xq_tpiba_pw, &
    lborn, nspin, noncolin
  use input_param, only : prefix, read_dumped_gR,elphmat_dir,verbosity,Fourier_interp_dyn, &
    use_alternative_dyn, prefix_alt_dyn
  use io_var, only : io_file_unit,ios,error
  use wannier_window, only : eigval,num_kpts
  use utility, only : utility_frac_to_cart, define_band_string

  implicit none
  integer       :: nq,  num_bands,stdout
  real(kind=dp) :: nel_aux

  !internal
  integer                 :: iqph,lstr_j, iounit,i,j, nbnd_r, nk_r, nbnd,nu,k, irr_q
  integer                 :: na, nb, icar, jcar, ialt_dyn_unit, irred_q
  integer                 :: ntyp_local, nat_local, ibrav_local
  integer, allocatable    :: ityp_local(:)
  REAL(KIND=DP)           :: celldm_local(6), at_local(3,3)
  REAL(kind=dp)           :: xq_r(3), xq_s(3), recip_lattice(3,3)
  REAL(KIND=DP)           :: xqstar(3,48)
  CHARACTER(len=3)        :: band_i
  REAL(KIND=DP), ALLOCATABLE           :: amass_local(:), tau_local(:,:)
  COMPLEX(KIND=DP), ALLOCATABLE :: phi_q_(:,:,:,:,:)
  CHARACTER(len=3), allocatable ::  atm_local(:)
  CHARACTER(LEN=4)        :: postfix
  CHARACTER(LEN=9)                   ::  symm_type_local
  CHARACTER(len=256)        :: fname

  COMPLEX(kind=dp), ALLOCATABLE     :: zz(:,:,:)
  REAL(kind=dp), allocatable        :: eig(:,:)
  complex(kind=dp), allocatable :: dyn(:,:,:)


  write(stdout,*) '===================================='
  write(stdout,*) 'Reading electron-phonon matrix elements'


  do iqph=1,nq
    call define_band_string(iqph,band_i,lstr_j)
    fname = trim(adjustl(elphmat_dir))//trim(adjustl(prefix))//'_elph.mat.q_'//band_i(1:lstr_j)
    !write(stdout,*) '++++++++++++++++++++'
    !write(stdout,*) 'Reading file ... ',fname

    iounit=io_file_unit()
    open(unit=iounit,file=trim(adjustl(fname)),status='unknown',form='unformatted',IOSTAT=ios)
    if(ios.ne.0) then
      call error('io_matelem','error opening '//fname,1)
    end if
    REWIND (iounit)
    READ (iounit) (xq_r(j),j=1,3)
    if(trim(verbosity).eq.'high')  then
      write(stdout,'(3x,"Reading file: ",a)') trim(fname)
      write(stdout,'(3x,"Read q-point : ",3(1x,f13.7))') xq_r(:)
    end if

    if(nq.eq.1) then
      if(dabs(xq_r(1)-xq(1,iqph)).gt.1.d-6.or.&
        dabs(xq_r(2)-xq(2,iqph)).gt.1.d-6.or.&
        dabs(xq_r(3)-xq(3,iqph)).gt.1.d-6) then
        write(stdout,'("Inconsistent momentum number ",1i4," :")') iqph
        write(stdout,'("q (elphmat) = ( ",3f14.8," )")') (xq_r(j),j=1,3)
        write(stdout,'("q (input) = ( ",3f14.8," )")') (xq(j,iqph),j=1,3)
        stop
      endif
    endif



    READ (iounit) nel_aux
    READ (iounit) nbnd_min,nbnd_max,nbnd_r !nbnd_r = total number of bands in pw
    READ (iounit) nmodes, nk_r, nat, ntyp

    READ (iounit) ibrav,(celldm(j),j=1,6)

    if(nk_r.ne.num_kpts) then
      write(stdout,*) 'Inconsistent Wannier and elph_mat files, nk_r=',nk_r
      stop
    endif

    if(iqph.eq.1) allocate(atm(ntyp),amass(ntyp),ityp(nat),tau(3,nat))

    READ (iounit)  (atm(j),j=1,ntyp),(amass(j),j=1,ntyp), &
      (ityp(j),j=1,nat),((tau(j,i),j=1,3),i=1,nat)

    nbnd=nbnd_max-nbnd_min+1 !nbnd_min,nbnd_max are read from PH

    if(nbnd.lt.num_bands) then
      write(stdout,*) 'not enough bands in PH   run, num_bands=',num_bands,'< nbnd=',nbnd
      stop
    endif

    !
    ! warning, here zz are actually the patterns that in this case are 1
    !

    if(iqph.eq.1) then
      ALLOCATE(eig(num_bands,num_kpts))
      ALLOCATE(w2(nmodes,nq),omega_ph(nmodes,nq),xk_r(3,num_kpts))
      ALLOCATE(zz(nmodes,nmodes,nq))
      ALLOCATE(dyn(nmodes,nmodes,nq))

      if(Fourier_interp_dyn.or.use_alternative_dyn)then
        ALLOCATE(phi_q(3,3,nat,nat,nq))
        !else
        !call error('io_matelem','error reading dynq. In old elphmat is not present. Provide separately',1)
      endif

      if(read_dumped_gR) then
        ALLOCATE(g_matrix(num_bands,num_bands,nmodes,1,1)) !saving memory hack
      else
        ALLOCATE(g_matrix(num_bands,num_bands,nmodes,num_kpts,nq))
      endif
    endif
    READ (iounit) (w2 (nu,iqph) , nu = 1, nmodes)
    READ (iounit) ((zz(i,j,iqph),i=1,nmodes),j=1,nmodes)
    READ (iounit) ((dyn(i,j,iqph),i=1,nmodes),j=1,nmodes)


    if(read_dumped_gR) then     !saving memory ack
      do k=1,num_kpts
        READ (iounit) (xk_r(i,k),i=1,3)
        READ (iounit) (eig(i,k),i=1,num_bands)

        do nu=1,nmodes
          READ (iounit) &
            ((g_matrix(j, i, nu, 1, 1),j=1,num_bands),i=1,num_bands)

        enddo
      enddo

    else
      do k=1,num_kpts
        READ (iounit) (xk_r(i,k),i=1,3)
        READ (iounit) (eig(i,k),i=1,num_bands)

        do nu=1,nmodes
          READ (iounit) &
            ((g_matrix(j, i, nu, k, iqph),j=1,num_bands),i=1,num_bands)

        enddo
      enddo
    endif

    close(iounit)

  enddo !(over nq)

  !if(old_format_dat) eigval=eig*ryd2eV

  if(use_alternative_dyn) then

    write(stdout,*) 'Reading alternative dynamical matrices from files ', &
      trim(adjustl(prefix_alt_dyn))
    write(stdout,*) 'Number of dynamical matrix files is ', nq

    ALLOCATE ( phi_q_(3,3,nat,nat,48) )
    ALLOCATE ( ityp_local(nat) )
    ALLOCATE ( atm_local(ntyp) )
    ALLOCATE ( amass_local(ntyp) )
    ALLOCATE( tau_local(3,nat) )
    ALLOCATE( xq_tpiba_pw(3,nq) )

    nat_local=nat

    iqph=1
    irred_q=1

    do while(iqph.lt.nq)
      ialt_dyn_unit=io_file_unit()

      write(postfix,'(1I4)') irred_q
      open(unit=ialt_dyn_unit,file=trim(adjustl(prefix_alt_dyn))//trim(adjustl(postfix)),&
        status='unknown',form='formatted')
      rewind(ialt_dyn_unit)


      phi_q_=cmplx_0
      call read_dyn_star(ialt_dyn_unit, nqs, xqstar, ityp_local, &
        ntyp_local, nat_local, ibrav_local, symm_type_local, &
        celldm_local, at_local, atm_local, &
        amass_local, tau_local, phi_q_ )

      xq_r(1:3)=xq(1:3,iqph)
      call utility_frac_to_cart(xq_r,xq_s,recip_lattice)
      xq_s=xq_s*celldm(1)*bohr/twopi

      if(dabs(xq_s(1)-xqstar(1,1)).gt.1.d-6.or.dabs(xq_s(2)-xqstar(2,1)).gt.1.d-6.or. &
        dabs(xq_s(3)-xqstar(3,1)).gt.1.d-6) then
        write(stdout,'("Inconsistent momentum number ",1i4," :")') iqph
        write(stdout,'("q (alt_dyn) = ( ",3f14.8," )")') (xq_s(j),j=1,3)
        write(stdout,'("q (read) = ( ",3f14.8," )")') (xq(j,iqph),j=1,3)
        stop
      endif

      do irr_q=1,nqs
        xq_tpiba_pw(1:3,iqph-1+irr_q)=xqstar(1:3,irr_q)
        do icar=1,3
          do jcar=1,3
            do i=1,nat
              do j=1,nat
                phi_q(icar,jcar,i,j,iqph-1+irr_q)=phi_q_(icar,jcar,i,j,irr_q)
              enddo
            enddo
          enddo
        enddo
      enddo

      iqph=iqph+nqs
      irred_q=irred_q+1
      close(ialt_dyn_unit)
    enddo

    deallocate(phi_q_)
    deallocate(ityp_local)
    deallocate(tau_local)
    deallocate(atm_local)
    deallocate(amass_local)

  endif

  deallocate(zz,eig)


end subroutine read_g_matelem_old


subroutine  read_g_and_H_from_file(num_wann,nmodes,nrpts,nrpts_q,gw_R,ham_r,iounit,gR_filename)
  USE w90_constants, only : dp
  USE input_param, only : calculation
  USE computing_var, only : gw_R_comm
  use control_flags, only : do_commutator
  use input_param, only : elphmat_dir

  implicit none
  integer :: num_wann,nmodes,nrpts,nrpts_q,iounit
  integer :: num_wann_,nmodes_,nrpts_,nrpts_q_
  complex(kind=dp)              :: gw_R(num_wann,num_wann,nmodes,nrpts,nrpts_q)
  complex(kind=dp)              :: ham_r(num_wann,num_wann,nrpts)
  character(len=75)             :: gR_filename
  CHARACTER(len=256)            :: fname

  !internal
  integer ir,irq,inu,i,j

  write(*, *), gR_filename
  fname = trim(adjustl(elphmat_dir))//trim(adjustl(gR_filename))
  open(unit=iounit,file=trim(adjustl(fname)),status='unknown',form='unformatted')
  rewind(iounit)
  read(iounit) num_wann_,nmodes_,nrpts_,nrpts_q_

  if(num_wann_.ne.num_wann.or.nmodes_.ne.nmodes &
    .or.nrpts_.ne.nrpts.or.nrpts_q_.ne.nrpts_q) then
    write(6,*) 'Inconsistent G and H file'
    write(6,*) 'num_wann_,nmodes_,nrpts_,nrpts_q_'
    write(6,*) num_wann_,nmodes_,nrpts_,nrpts_q_
    write(6,*) 'num_wann,nmodes,nrpts,nrpts_q'
    write(6,*) num_wann,nmodes,nrpts,nrpts_q
    stop
  endif

  do ir=1,nrpts
    do j=1,num_wann
      read(iounit) (ham_r(i,j,ir),i=1,num_wann)
    enddo
  enddo

  do irq=1,nrpts_q
    do ir=1,nrpts
      do inu=1,nmodes
        do j=1,num_wann
          read(iounit) (gw_R(i,j,inu,ir,irq),i=1,num_wann)
        enddo
      enddo
    enddo
  enddo

  if(do_commutator) then

    do ir=1,nrpts
      do inu=1,3
        do j=1,num_wann
          read(iounit) (gw_R_comm(i,j,inu,ir),i=1,num_wann)
        enddo
      enddo
    enddo

  endif

  close(iounit)

end subroutine read_g_and_H_from_file

subroutine  read_g_and_H_ascii_from_file(num_wann,nmodes,nrpts,nrpts_q,gw_R,ham_r,iounit,gR_filename)
  USE w90_constants, only : dp
  USE input_param, only : calculation
  USE computing_var, only : gw_R_comm
  use parallel_var, only :  ionode,&
    loop_percentage
  use control_flags, only :do_commutator
  use input_param, only : elphmat_dir

  implicit none

  integer :: num_wann,nmodes,nrpts,nrpts_q,iounit
  integer :: num_wann_,nmodes_,nrpts_,nrpts_q_
  complex(kind=dp)              :: gw_R(num_wann,num_wann,nmodes,nrpts,nrpts_q)
  complex(kind=dp)              :: ham_r(num_wann,num_wann,nrpts)
  character(len=75)             :: gR_filename
  CHARACTER(len=256)            :: fname
  !internal
  integer ir,irq,inu,i,j

  fname = trim(adjustl(elphmat_dir))//trim(adjustl(gR_filename))
  open(unit=iounit,file=trim(adjustl(fname)),status='unknown',form='formatted')
  rewind(iounit)
  read(iounit,*) num_wann_,nmodes_,nrpts_,nrpts_q_

  if(num_wann_.ne.num_wann.or.nmodes_.ne.nmodes &
    .or.nrpts_.ne.nrpts.or.nrpts_q_.ne.nrpts_q) then
    write(6,*) 'Inconsistent G and H file'
    write(6,*) 'num_wann_,nmodes_,nrpts_,nrpts_q_'
    write(6,*) num_wann_,nmodes_,nrpts_,nrpts_q_
    write(6,*) 'num_wann,nmodes,nrpts,nrpts_q'
    write(6,*) num_wann,nmodes,nrpts,nrpts_q
    stop
  endif

  do ir=1,nrpts
    if(ionode)&
      call loop_percentage("Reading H:",ir,nrpts,3)
    do j=1,num_wann
      do i=1,num_wann
        read(iounit,*) ham_r(i,j,ir)
      enddo
    enddo
  enddo

  do irq=1,nrpts_q
    if(ionode)&
      call loop_percentage("Reading g:",irq,nrpts_q,3)
    do ir=1,nrpts
      do inu=1,nmodes
        do j=1,num_wann
          do i=1,num_wann
            read(iounit,*) gw_R(i,j,inu,ir,irq)
          enddo
        enddo
      enddo
    enddo
  enddo

  if(do_commutator) then
    do ir=1,nrpts
      do inu=1,3
        do j=1,num_wann
          do i=1,num_wann
            read(iounit,*) gw_R_comm(i,j,inu,ir)
          enddo
        enddo
      enddo
    enddo
  endif

  close(iounit)

end subroutine read_g_and_H_ascii_from_file



subroutine  dump_g_and_H(num_wann,nmodes,nrpts,nrpts_q,gw_R,ham_r,iounit,gR_filename)
  USE w90_constants, only : dp
  USE input_param, only : calculation
  USE computing_var, only: gw_R_comm,g_op_r
  USE io_var, only : stdout
  use control_flags, only :do_commutator
  implicit none
  integer :: num_wann,nmodes,nrpts,nrpts_q,iounit
  complex(kind=dp)              :: gw_R(num_wann,num_wann,nmodes,nrpts,nrpts_q)
  complex(kind=dp)              :: ham_r(num_wann,num_wann,nrpts)
  character(len=75)             :: gR_filename
  !internal
  integer ir,irq,inu,i,j

  open(unit=iounit,file=gR_filename,status='unknown',form='unformatted')
  write(iounit) num_wann,nmodes,nrpts,nrpts_q

  do ir=1,nrpts
    do j=1,num_wann
      write(iounit) (ham_r(i,j,ir),i=1,num_wann)
    enddo
  enddo

  do irq=1,nrpts_q
    do ir=1,nrpts
      do inu=1,nmodes
        do j=1,num_wann
          write(iounit) (g_op_r(i,j,inu,ir,irq),i=1,num_wann)
        enddo
      enddo
    enddo
  enddo


  if(do_commutator) then

    write(stdout,'(3x,a)')'Dumping commutator in real space'
    do ir=1,nrpts
      do inu=1,3
        do j=1,num_wann
          write(iounit) (gw_R_comm(i,j,inu,ir),i=1,num_wann)
        enddo
      enddo
    enddo

  endif

  close(iounit)

end subroutine dump_g_and_H

subroutine  dump_g_and_H_ascii(num_wann,nmodes,nrpts,nrpts_q,gw_R,ham_r,iounit,gR_filename)
  USE w90_constants, only : dp
  USE input_param, only : calculation
  USE io_var, only : stdout
  USE computing_var, only: gw_R_comm
  use control_flags, only :do_commutator
  implicit none
  integer :: num_wann,nmodes,nrpts,nrpts_q,iounit
  complex(kind=dp)              :: gw_R(num_wann,num_wann,nmodes,nrpts,nrpts_q)
  complex(kind=dp)              :: ham_r(num_wann,num_wann,nrpts)
  character(len=*)             :: gR_filename
  !internal
  integer ir,irq,inu,i,j

  open(unit=iounit,file=gR_filename,status='unknown',form='formatted')
  write(iounit,*) num_wann,nmodes,nrpts,nrpts_q

  do ir=1,nrpts
    do j=1,num_wann
      do i=1,num_wann
        write(iounit,*) ham_r(i,j,ir)
      enddo
    enddo
  enddo


  do irq=1,nrpts_q
    do ir=1,nrpts
      do inu=1,nmodes
        do j=1,num_wann
          do i=1,num_wann
            write(iounit,*) gw_R(i,j,inu,ir,irq)
          enddo
        enddo
      enddo
    enddo
  enddo



  if(do_commutator) then
    write(stdout,'(3x,a)')'Dumping commutator in real space'
    do ir=1,nrpts
      do inu=1,3
        do j=1,num_wann
          do i=1,num_wann
            write(iounit,*) gw_R_comm(i,j,inu,ir)
          enddo
        enddo
      enddo
    enddo

  endif


  close(iounit)


end subroutine dump_g_and_H_ascii

subroutine read_chimat_q(nq,num_bands,xq,xq_mom,kpq,g_kpq,chimat,prefix,iqph_ref,&
    real_lattice,celldm,stdout)
  use w90_constants, only : dp, twopi, bohr
  use io_var, only : io_file_unit
  use utility, only : utility_cart_to_frac
  implicit none
  integer, INTENT(IN) :: nq, stdout, num_bands
  integer, INTENT(OUT) :: kpq(nq),g_kpq(3,nq),iqph_ref
  real(kind=dp) :: xq_mom(3),xq(3,nq),celldm,xq_s(3),real_lattice(3,3)
  complex(kind=dp), INTENT(OUT) :: chimat(num_bands,num_bands,nq)
  CHARACTER*20           :: prefix
  ! internal
  logical :: ldummy,lfound
  integer                 :: iqph, lstr_j, iounit, idummy, ib,ibnd,jbnd
  integer                 :: nbnd_,nq_
  real(kind=dp)           :: rdummy(2)
  complex(kind=dp)         :: cdummy(3)
  CHARACTER(len=3)        :: band_i
  CHARACTER (len=60)       :: header


  iounit=io_file_unit()
  open(unit=iounit,file=trim(adjustl(prefix))//'.chimat_q',status='unknown',form='formatted')
  REWIND (iounit)
  READ(iounit,*) header
  READ(iounit,*) nbnd_, nq_,idummy

  if(nbnd_.ne.num_bands) then
    write(stdout,*) 'Wrong number of nbnd_=',nbnd_,'\=',num_bands
    stop
  endif

  READ(iounit,*)  xq_mom(1),xq_mom(2),xq_mom(3)

  !
  ! In the chimat file xq is already in crystalline coordinates
  !

  lfound=.false.
  do iqph=1,nq
    if(dabs(xq_mom(1)-xq(1,iqph)).lt.1.d-6.and.dabs(xq_mom(2)-xq(2,iqph)).lt.1.d-6 &
      .and.dabs(xq_mom(3)-xq(3,iqph)).lt.1.d-6) then
      lfound=.true.
      iqph_ref=iqph
      exit
    endif
  enddo

  if(.not.lfound) then
    write(stdout,*) 'xq_mom=(',xq_mom(:),') is not in the q-list'
    stop
  endif

  !
  ! COMMENT:
  !  chi2wannier90 writes <k n|k+q m>
  !

  do iqph=1,nq_
    READ(iounit,*) idummy, kpq(iqph),g_kpq(1:3,iqph)
    do ibnd=1,nbnd_
      do jbnd=1,nbnd_
        read(iounit,*) rdummy(1),rdummy(2)
        chimat(ibnd,jbnd,iqph)=cmplx(rdummy(1),rdummy(2))
      enddo
    enddo
  ENDDO

  close(iounit)

  return
end subroutine read_chimat_q

subroutine read_chimat(nq,num_bands,xq,xq_mom,kpq,g_kpq,chimat,prefix,iqph_ref,&
    real_lattice,celldm,stdout)
  use w90_constants, only : dp, twopi, bohr
  use io_var, only : io_file_unit
  use utility, only : utility_cart_to_frac
  implicit none
  integer, INTENT(IN) :: nq, stdout, num_bands
  integer, INTENT(OUT) :: kpq(nq),g_kpq(3,nq),iqph_ref
  real(kind=dp) :: xq_mom(3),xq(3,nq),celldm,xq_s(3),real_lattice(3,3)
  complex(kind=dp), INTENT(OUT) :: chimat(num_bands,num_bands,nq)
  CHARACTER*20           :: prefix
  ! internal
  logical :: ldummy,lfound
  integer                 :: iqph, lstr_j, iounit, idummy, ib,ibnd,jbnd
  integer, allocatable    :: kpq_scra(:,:), g_kpq_scra(:,:,:)
  integer                 :: nbnd_,nq_
  real(kind=dp)           :: rdummy
  complex(kind=dp)         :: cdummy(3)
  CHARACTER(len=3)        :: band_i
  CHARACTER (len=60)       :: header
  complex(kind=dp), allocatable :: chi_scra(:,:,:)

  allocate(chi_scra(num_bands,num_bands,nq))

  iounit=io_file_unit()
  open(unit=iounit,file=trim(adjustl(prefix))//'.chimat',status='unknown',form='unformatted')
  REWIND (iounit)
  READ(iounit) header
  READ(iounit) nbnd_, nq_,nq_

  if(nbnd_.ne.num_bands) then
    write(stdout,*) 'Wrong number of nbnd_=',nbnd_,'\=',num_bands
    stop
  endif

  do ib=1,nq_
    READ(iounit) idummy, xq(1:3,ib)
  enddo

  !
  ! In the chimat file xq is already in crystalline coordinates
  !

  lfound=.false.
  do iqph=1,nq
    if(dabs(xq_mom(1)-xq(1,iqph)).lt.1.d-6.and.dabs(xq_mom(2)-xq(2,iqph)).lt.1.d-6 &
      .and.dabs(xq_mom(3)-xq(3,iqph)).lt.1.d-6) then
      !        chimat(:,:,:)=chi_scra(:,:,:,iqph)
      lfound=.true.
      iqph_ref=iqph
      exit
    endif
  enddo

  if(.not.lfound) then
    write(stdout,*) 'xq_mom=(',xq_mom(:),') is not in the q-list'
    stop
  endif


  allocate(kpq_scra(nq,nq))
  allocate(g_kpq_scra(3,nq,nq))

  do iqph=1,nq_
    DO ib=1,nq_
      READ(iounit) idummy, kpq_scra(iqph,ib),g_kpq_scra(1:3,iqph,ib)
    enddo
  enddo

  do iqph=1,nq_
    kpq(iqph)=kpq_scra(iqph,iqph_ref)
    g_kpq(1:3,iqph)=g_kpq_scra(1:3,iqph,iqph_ref)
  enddo


  do iqph=1,nq_
    DO ib=1,nq_
      !
      ! This below is because by mistake I write too many times g_kpq
      !
      read(iounit) idummy, idummy, idummy,idummy,idummy
      do ibnd=1,nbnd_
        do jbnd=1,nbnd_
          read(iounit) chi_scra(ibnd,jbnd, ib)
        enddo
      enddo
    ENDDO
    if(iqph.eq.iqph_ref) chimat=chi_scra
  ENDDO

  deallocate(kpq_scra)
  deallocate(g_kpq_scra)
  deallocate(chi_scra)
  close(iounit)
  return
end subroutine read_chimat




!-----------------------------------------------------------------------
subroutine writemodes (nax,nat,q,w2,z,iout)
  !-----------------------------------------------------------------------
  !
  !   write modes on output file in a readable way
  !
  use w90_constants, only : dp
  implicit none
  ! input
  integer nax, nat, iout
  real(DP) q(3), w2(3*nat)
  complex(DP) z(3*nax,3*nat)
  ! local
  integer nat3, na, nta, ipol, i, j
  real(DP):: freq(3*nat)
  real(DP):: rydthz,rydcm1,cm1thz,znorm
  !
  nat3=3*nat
  !
  !  conversion factors RYD=>THZ, RYD=>1/CM e 1/CM=>THZ
  !
  rydthz = 13.6058*241.796
  rydcm1 = 13.6058*8065.5
  cm1thz = 241.796/8065.5
  !
  !  write frequencies and normalised displacements
  !
  write(iout,'(5x,''diagonalizing the dynamical matrix ...''/)')
  write(iout,'(1x,''q = '',3f12.4)') q
  write(iout,'(1x,74(''*''))')
  do i = 1,nat3
    !
    freq(i)= sqrt(abs(w2(i)))*rydcm1
    if (w2(i).lt.0.0) freq(i) = -freq(i)
    write (iout,9010) i, freq(i)*cm1thz, freq(i)
    znorm = 0.0
    do j=1,nat3
      znorm=znorm+abs(z(j,i))**2
    end do
    znorm = sqrt(znorm)
    do na = 1,nat
      write (iout,9020) (z((na-1)*3+ipol,i)/znorm,ipol=1,3)
    end do
    !
  end do
  write(iout,'(1x,74(''*''))')
  !
  !      if (flvec.ne.' ') then
  !         open (unit=iout,file=flvec,status='unknown',form='unformatted')
  !         write(iout) nat, nat3, (ityp(i),i=1,nat), (q(i),i=1,3)
  !         write(iout) (freq(i),i=1,nat3), ((z(i,j),i=1,nat3),j=1,nat3)
  !         close(iout)
  !      end if
  !
  return
  !
  9010 format(5x,'omega(',i2,') =',f15.6,' [THz] =',f15.6,' [cm-1]')
  9020 format (1x,'(',3 (f10.6,1x,f10.6,3x),')')
  !
end subroutine writemodes


subroutine read_operator(operator_file,npol,frac2cart,oper)
  use w90_constants, only : dp, twopi, bohr
  use io_var, only : open_file,error
  use input_param, ONLY : real_lattice,recip_lattice
  use espresso_dynamical_matrix, ONLY : celldm
  use utility, only : utility_cart_to_frac, utility_frac_to_cart
  use wannier_window, ONLY : num_wann, num_kpts, num_bands
  use header
  implicit none
  INTEGER :: npol
  LOGICAL :: frac2cart
  character(len=*)         :: operator_file
  !COMPLEX(kind=dp):: oper(:,:,:,:)
  COMPLEX(kind=dp):: oper(num_bands,num_bands,num_kpts,npol)
  !COMPLEX(kind=dp), ALLOCATABLE:: oper(:,:,:,:)

  INTEGER :: k,i,j,iounit
  INTEGER :: knum, ipol, jpol, jbnd, ibnd
  REAL(kind=dp) :: re_comm, im_comm,x_re(npol),x_im(npol)

  !call epiq_subsection('Reading operator from file: '//trim(adjustl(operator_file)))

  call open_file(iounit,trim(adjustl(operator_file)))
  !print*,num_bands,num_bands,num_kpts,npol

  !allocate(oper(num_bands,num_bands,num_kpts,npol))
  !allocate(oper(18,18,36,3))

  do k=1,num_kpts
    do ipol=1,npol
      do j=1,num_bands
        do i=1,num_bands

          read(iounit,*) knum, jpol, jbnd, ibnd, re_comm, im_comm

          if(k.ne.knum.or.ipol.ne.jpol.or.jbnd.ne.j.or.ibnd.ne.i) then
            call error('io_matelem',&
              'Inconsistent nbnd or num_kpts or ipol in operator file'//trim(adjustl(operator_file)),2)
          endif

          oper(j,i,k,ipol)=CMPLX(re_comm,im_comm)

        enddo
      enddo
    enddo
  enddo
  close(iounit)

  if(frac2cart)then
    do k=1,num_kpts
      do i=1,num_bands
        do j=1,num_bands
          !*twopi/celldm/bohr
          call utility_frac_to_cart(REAL(oper(j,i,k,:),dp),x_re(:),recip_lattice)
          call utility_frac_to_cart(AIMAG(oper(j,i,k,:)),x_im(:),recip_lattice)
          do ipol=1,npol
            oper(j,i,k,ipol)=CMPLX(x_re(ipol),x_im(ipol))/ celldm(1) /bohr!real_lattice(1,1) !
          enddo
        enddo
      enddo
    enddo
  endif



  !iounit=io_file_unit()
  !open(unit=iounit,file=trim(adjustl(commutator_file))//'.hu',status='unknown',form='formatted')



  !do k=1,num_kpts
  !!write (iounit,*) (xk_r(i,k),i=1,3)
  !!write (iounit,*) (eig(i,k),i=1,num_bands)

  !do ipol=1,3
  !do i=1,num_bands
  !do j=1,num_bands

  !if( abs( comm(j,i,k,ipol)  ).gt.1d-5)then

  !!*twopi/celldm/bohr
  !!call utility_cart_to_frac(REAL(comm(j,i,k,:),dp),x_re(:),recip_lattice)
  !!call utility_cart_to_frac(AIMAG(comm(j,i,k,:)),x_im(:),recip_lattice)
  !call utility_frac_to_cart(REAL(comm(j,i,k,:),dp),x_re(:),recip_lattice)
  !call utility_frac_to_cart(AIMAG(comm(j,i,k,:)),x_im(:),recip_lattice)

  !!write (iounit,*)k,ipol,i,j, comm(j,i,k,ipol),abs( comm(j,i,k,ipol) )
  !write (iounit,*)k,ipol,i,j, abs( comm(j,i,k,ipol) )
  !!write (iounit,*)k,ipol,i,j, abs(cmplx(x_re(ipol),x_im(ipol)) )/real_lattice(1,1)
  !else
  !write (iounit,*)k,ipol,i,j
  !end if



  !enddo
  !enddo
  !enddo
  !enddo
  !!do ipol=1,3
  !!write (iounit,*) (recip_lattice(jpol,ipol), jpol=1,3  )
  !!enddo
  !!write (iounit,*)

  !!do ipol=1,3
  !!write (iounit,*) (real_lattice(jpol,ipol), jpol=1,3  )
  !!enddo

  !close(iounit)
end subroutine read_operator


subroutine write_operator(operator_file,num_kpts,num_bands,npol,oper,idx_type)
  use w90_constants, only : dp, twopi, bohr
  use io_var, only : open_file,error
  use input_param, ONLY : real_lattice,recip_lattice
  use espresso_dynamical_matrix, ONLY : celldm
  use utility, only : utility_cart_to_frac, utility_frac_to_cart
  use header
  implicit none
  INTEGER :: npol, num_kpts, num_bands,idx_type
  character(len=*)         :: operator_file
  !COMPLEX(kind=dp):: oper(:,:,:,:)
  COMPLEX(kind=dp):: oper(num_bands,num_bands,num_kpts,npol)
  !COMPLEX(kind=dp), ALLOCATABLE:: oper(:,:,:,:)

  INTEGER :: k,i,j,iounit,ipol

  call epiq_subsection('Writing operator to file: '//trim(adjustl(operator_file)))

  call open_file(iounit,trim(adjustl(operator_file)))

  if (idx_type.eq.1)then
    do k=1,num_kpts
      do ipol=1,npol
        do j=1,num_bands
          do i=1,num_bands
            if(abs( abs( oper(j,i,k,ipol) ) ).gt.1d-14)then
              write(iounit,'(4(i6,1x),3(es14.7,1x) )') k, ipol, j, i, oper(j,i,k,ipol), abs( oper(j,i,k,ipol) )
            else
              write(iounit,'(4(i6,1x),3(es14.7,1x) )') k, ipol, j, i, 0.0,0.0,0.0
            ENDIF
          enddo
        enddo
      enddo
    enddo
  else if(idx_type.eq.2)then
    do k=1,num_kpts
      do ipol=1,npol
        do j=1,num_bands
          do i=1,num_bands
            if(abs( oper(j,i,ipol,k) ).gt.1d-14)then
              write(iounit,'(4(i6,1x),3(es14.7,1x) )') k, ipol, j, i, oper(j,i,ipol,k), abs( oper(j,i,ipol,k) )
            else
              write(iounit,'(4(i6,1x),3(es14.7,1x) )') k, ipol, j, i, 0.0,0.0,0.0
            ENDIF
          enddo
        enddo
      enddo
    enddo

  endif

  close(iounit)

end subroutine write_operator

