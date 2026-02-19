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


Module dump_matrix
  implicit none 

contains

  subroutine banner_dump_matrix()
    use io_var, only: stdout
    implicit none 
    write(stdout,*) '---------------------------------'
    write(stdout,*) '   Dump matrix elements on file    '
    write(stdout,*) '---------------------------------'

  end  subroutine banner_dump_matrix



  subroutine allocate_dump_matrix()

    use input_param, only : nsigma,read_modes,Fourier_interp_dyn
    use computing_var
    use espresso_dynamical_matrix, only :nmodes
    use wannier_window, only :  num_wann
    use kq_points
    use io_var, only: stdout
    implicit none 

    !external functions
    INTEGER                       :: dyn_buffer_size
    !
    ! I determine the buffer size for reading the dynamical matrices.
    !


    nq_buffer=dyn_buffer_size(nq_int,nmodes,memory_dyn)

    write(stdout,*) 'Buffer size for dynamical matrix is nq_buffer=',nq_buffer

    allocate(w_interp(nmodes,nq_buffer))
    allocate(zz_interp(nmodes,nmodes,nq_buffer))

    if(.not.Fourier_interp_dyn.and..not.read_modes) &
      allocate(dyn_interp(nmodes,nmodes,nq_buffer))

  end  subroutine allocate_dump_matrix

  subroutine deallocate_dump_matrix()
    use espresso_dynamical_matrix
    use computing_var, only: w_interp,zz_interp,dyn_interp
    use input_param, only : read_modes,Fourier_interp_dyn
    use io_var, only: stdout
    implicit none 

    deallocate(w_interp)
    deallocate(zz_interp)
    if(.not.Fourier_interp_dyn.and..not.read_modes) deallocate(dyn_interp)

  end  subroutine deallocate_dump_matrix



  subroutine openfile_dump_matrix()
    use io_var, only : io_file_unit
    use input_param, only : read_modes,Fourier_interp_dyn,&
      interp_mode_file,prefix
    use computing_var, only:idynunit,ilambdaunit
    use wannier_window
    use parallel_var, only :  nd_nmbr
    use kq_points
    use espresso_dynamical_matrix, only :nmodes

    implicit none 


    if(.not.Fourier_interp_dyn) then
      !
      ! open file with interpolated dynamical matrices (reading)
      !


      idynunit=io_file_unit()
      open(unit=idynunit,file=trim(adjustl(interp_mode_file)),&
        status='unknown',form='formatted')
      rewind(idynunit)
    endif

    !
    ! open file with results (writing)
    !

    ilambdaunit=io_file_unit()
    open(unit=ilambdaunit,file=trim(prefix)//'_gmatkq.bin.pe_'//nd_nmbr,&
      status='unknown',form='unformatted')
    rewind(ilambdaunit)
    write(ilambdaunit) num_wann, nmodes, nq_int, nk_int

  end subroutine openfile_dump_matrix




  subroutine closefile_dump_matrix()
    use computing_var, only:idynunit,ilambdaunit
    implicit none 
    close(idynunit)
    close(ilambdaunit)

  end subroutine closefile_dump_matrix



  subroutine compute_dump_matrix()
    use io_var, only :  stdout
    !use input_param, only : read_modes,Fourier_interp_dyn
    !use computing_var, only:idynunit,ilambdaunit
    use input_param 
    use control_flags, only :  compute_k
    use computing_var 
    use parallel_var, only :  idx_q_pp,pe_id,nd_nmbr,&
      parallelize_index_array,ionode,loop_percentage
    use control_flags, only :  adiabatic,non_adiabatic
    use cpu_timing
    use kq_points
    use io_var, only : io_time,io_file_unit
    use w90_constants, only : pi,twopi,ryd2ev, bohr
    use espresso_dynamical_matrix
    use wannier_window
    use diel_constants
    use dielectric
    use quter_standalone, only : quter, fftinterp_mat2, impose_asr2
    use utility, only : utility_frac_to_cart,transf_gcart_normal_modes_basis 
    implicit none 
    INTEGER                       :: idefpotunit,idefpotunit_2,idefpotunit_3,idefpotunit_4,idefpotunit_5
    INTEGER                       :: idefpotunit_6,idefpotunit_7,idefpotunit_8
    logical:: use_ph_Rgrid_only
    integer                       ::ibnd_js,jbnd_js,ipert_js,jpert_js,mpred,npred,vu,irr
    real (kind=dp) :: amassCell
    COMPLEX(kind=dp), ALLOCATABLE ::el_ph_sum_dp (:,:),u_pat(:,:),DefMat(:,:),el_ph_sum_dp1(:,:),el_ph_sum_dp2(:,:)
    COMPLEX(kind=dp)              :: RawDefpot,RawDefpot1,RawDefpot2
    time_read_dynmat(2)=io_time()
    time_interpolate(2)=io_time()
    time_transf_g(2)=io_time()
#ifdef TIMING  
    time_fft_r2k_int(2)=io_time()
    time_get_Uint(2)=io_time()
    time_UgU(2)=io_time()
#endif
    use_ph_Rgrid_only=.false.
    idefpotunit=io_file_unit()
    write(stdout,*) 'idefpotunit:', idefpotunit
    open(unit=idefpotunit,file='DefPot_BZ',status='unknown')

    idefpotunit_2=io_file_unit()
    open(unit=idefpotunit_2,file='DefPot_BZ_2',status='unknown')

    idefpotunit_3=io_file_unit()
    open(unit=idefpotunit_3,file='DefPot_BZ_3',status='unknown')

    idefpotunit_4=io_file_unit()
    open(unit=idefpotunit_4,file='DefPot_BZ_4',status='unknown')
    idefpotunit_5=io_file_unit()
    open(unit=idefpotunit_5,file='DefPot_BZ_5',status='unknown')

    idefpotunit_6=io_file_unit()
    open(unit=idefpotunit_6,file='DefPot_BZ_6',status='unknown')

    idefpotunit_7=io_file_unit()
    open(unit=idefpotunit_7,file='DefPot_BZ_7',status='unknown')

    idefpotunit_8=io_file_unit()
    open(unit=idefpotunit_8,file='DefPot_BZ_8',status='unknown')


    call parallelize_index_array(nq_int,idx_q_pp)
    !!!!!!!!!!!!!!!DIEL
    allocate( el_ph_sum_dp(3*nat,3*nat))
    allocate( el_ph_sum_dp1(3*nat,3*nat))
    allocate( el_ph_sum_dp2(3*nat,3*nat))
    allocate( u_pat(3*nat,3*nat))
    amassCell=0.d0
    DO nu =1,nat
      amassCell= amassCell+amass (ityp (nu))
      write(stdout,*) amass (ityp (nu))
    END DO
    write(stdout,*)'amassCell=',amassCell     
    ibnd_js = 0
    jbnd_js = 0
    !!!!!!!!!!!!!!!!!!!!!!

    do iq=1,size(idx_q_pp)
      iqph=idx_q_pp(iq)
      if(ionode)&
        call loop_percentage("",iqph,nq)

      write(ilambdaunit) (xq_int(j,iqph),j=1,3)

      if(mod(iqph-1,nq_buffer).eq.0) then
        time_read_dynmat(1)=io_time()
        iqph_start_buf=iqph-1
        if(.not.Fourier_interp_dyn.and.read_modes) then
          call read_interp_modes(iqph,nq_buffer,nq_int,nat,w_interp,&
            zz_interp,xq_int,amass,celldm,ntyp,ityp,real_lattice,idynunit) 
        elseif(.not.Fourier_interp_dyn.and..not.read_modes) then
          call read_interp_dyn(iqph,nq_buffer,nq_int,nat,dyn_interp,&
            xq_int,real_lattice,celldm,idynunit)
          do iqs=1,nq_buffer
            call utility_frac_to_cart(xq_int(:,iqph+iqs-1),xq_s,recip_lattice)
            xq_s=xq_s*(celldm(1)*bohr)/twopi
            zz_interp(:,:,iqs)=dyn_interp(:,:,iqs)
            call dyndia (xq_s,nmodes, nat, ntyp, ityp, amass, 0,&
              zz_interp(1,1,iqs),w_interp(1,iqs))
            do nu = 1, nmodes
              if(w_interp(nu,iqs) < 0.d0) then
                w_interp(nu,iqs)= -sqrt(abs(w_interp(nu,iqs)))* ryd2ev
              else
                w_interp(nu,iqs)= sqrt(abs(w_interp(nu,iqs)))* ryd2ev
              endif
            enddo

          enddo

        endif
        time_read_dynmat(2)=time_read_dynmat(2)+io_time()-time_read_dynmat(1)
      endif

      if(.not.use_ph_Rgrid_only) then
        DO k=1,nk_int
          k_int=xk_int(:,k)

          time_interpolate(1)=io_time()
          if (diel) then
            call  diel_matr (xq_int(1,iqph),diel_term)
          endif
          call interp_on_k_and_q(k_int, irvec, xq_int(1,iqph),irvec_q,ndegen,ndegen_q, &
            num_wann,nmodes, ham_r ,nrpts,nrpts_q, g_int,g_op_r,num_kpts, nq, &
            eig_int,eig_int_q)
          time_interpolate(2)=time_interpolate(2)+io_time()-time_interpolate(1)

          time_transf_g(1)=io_time()
          call transf_gcart_normal_modes_basis(num_wann,nmodes,&
            zz_interp(1,1,iqph-iqph_start_buf),g_int,g_mu)
          time_transf_g(2)=time_transf_g(2)+io_time()-time_transf_g(1)


          write(ilambdaunit) (xk_int(j,k),j=1,3)
          write(ilambdaunit) (((g_mu(i,j,mu),mu=1,nmodes),j=1,num_wann),i=1,num_wann)

          time_interpolate(1)=io_time()
          call interp_on_k_and_q(k_int, irvec, xq_int(1,iqph),irvec_q,ndegen,ndegen_q, &
            num_wann,nmodes, ham_r ,nrpts,nrpts_q, g_int,g_op_r,num_kpts, nq, &
            eig_int,eig_int_q)
          time_interpolate(2)=time_interpolate(2)+io_time()-time_interpolate(1)

          time_transf_g(1)=io_time()
          call transf_gcart_normal_modes_basis(num_wann,nmodes,&
            zz_interp(1,1,iqph-iqph_start_buf),g_int,g_mu)
          time_transf_g(2)=time_transf_g(2)+io_time()-time_transf_g(1)


          !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!JS
          el_ph_sum_dp2(:,:) = (0.d0, 0.d0)
          DO ibnd_js=3,4
            DO jbnd_js = 2,2
              DO jpert_js = 1, 3 * nat
                DO ipert_js = 1, 3 * nat
                  el_ph_sum_dp2 (ipert_js, jpert_js) = el_ph_sum_dp2 (ipert_js, jpert_js)  +           &
                    conjg(g_int(jbnd_js,ibnd_js,ipert_js))*g_int(jbnd_js,ibnd_js,jpert_js)
                  !+diel_term(ipert_js)*diel_term(jpert_js)
                ENDDO ! ipert
              ENDDO! jpert
            ENDDO !jbnd
          ENDDO !ibnd
          !      DO ibnd_js=3,4
          !       DO jbnd_js = 2,2
          !            DO ipert_js = 1, 3 * nat
          !          write(6,*) 'MatEl=',iqph,ibnd_js,jbnd_js,ipert_js,g_int(jbnd_js,ibnd_js,ipert_js),g_mu(jbnd_js,ibnd_js,ipert_js)
          !            ENDDO
          !      ENDDO
          !     ENDDO
          do nu = 1, nmodes
            RawDefpot = (0.d0,0.d0)
            do mu = 1, 3 * nat
              do vu = 1, 3 * nat
                do mpred = 1, 3 * nat
                  do npred = 1, 3 * nat
                    RawDefpot = RawDefpot + conjg (zz_interp(vu,nu,iqph))*u_pat(vu,mpred)*el_ph_sum_dp2 (mpred, npred) &
                      *conjg (u_pat(mu, npred))*zz_interp(mu,nu,iqph)
                  enddo!npred
                enddo!mpred
              enddo!vu
            enddo!mu
            RawDefpot = RawDefpot* amassCell
            !!     write(6,*)  'with g_matrix'
            write (idefpotunit, *) iqph,nu,sqrt(abs(real(RawDefpot)))/0.529177d0
          enddo  !! nu
          !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!JS
          el_ph_sum_dp2(:,:) = (0.d0, 0.d0)
          DO ibnd_js=3,4
            DO jbnd_js = 3,3
              DO jpert_js = 1, 3 * nat
                DO ipert_js = 1, 3 * nat
                  el_ph_sum_dp2 (ipert_js, jpert_js) = el_ph_sum_dp2 (ipert_js, jpert_js)  +           &
                    conjg(g_int(jbnd_js,ibnd_js,ipert_js))*g_int(jbnd_js,ibnd_js,jpert_js)
                ENDDO ! ipert
              ENDDO! jpert
            ENDDO !jbnd
          ENDDO !ibnd
          do nu = 1, nmodes
            RawDefpot = (0.d0,0.d0)
            do mu = 1, 3 * nat
              do vu = 1, 3 * nat
                do mpred = 1, 3 * nat
                  do npred = 1, 3 * nat
                    RawDefpot = RawDefpot + conjg (zz_interp(vu,nu,iqph))*u_pat(vu,mpred)*el_ph_sum_dp2 (mpred, npred) &
                      *conjg (u_pat(mu, npred))*zz_interp(mu,nu,iqph)
                  enddo!npred
                enddo!mpred
              enddo!vu
            enddo!mu
            RawDefpot = RawDefpot* amassCell
            !!     write(6,*)  'with g_matrix'
            write (idefpotunit_2, *) iqph,nu,sqrt(abs(real(RawDefpot)))/0.529177d0
          enddo  !! nu
          !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
          el_ph_sum_dp2(:,:) = (0.d0, 0.d0)
          DO ibnd_js=3,4
            DO jbnd_js = 4,4
              DO jpert_js = 1, 3 * nat
                DO ipert_js = 1, 3 * nat
                  el_ph_sum_dp2 (ipert_js, jpert_js) = el_ph_sum_dp2 (ipert_js, jpert_js)  +           &
                    conjg(g_int(jbnd_js,ibnd_js,ipert_js))*g_int(jbnd_js,ibnd_js,jpert_js)
                ENDDO ! ipert
              ENDDO! jpert
            ENDDO !jbnd
          ENDDO !ibnd
          do nu = 1, nmodes
            RawDefpot = (0.d0,0.d0)
            do mu = 1, 3 * nat
              do vu = 1, 3 * nat
                do mpred = 1, 3 * nat
                  do npred = 1, 3 * nat
                    RawDefpot = RawDefpot + conjg (zz_interp(vu,nu,iqph))*u_pat(vu,mpred)*el_ph_sum_dp2 (mpred, npred) &
                      *conjg (u_pat(mu, npred))*zz_interp(mu,nu,iqph)
                  enddo!npred
                enddo!mpred
              enddo!vu
            enddo!mu
            RawDefpot = RawDefpot* amassCell
            !!     write(6,*)  'with g_matrix'
            write (idefpotunit_3, *) iqph,nu,sqrt(abs(real(RawDefpot)))/0.529177d0
          enddo  !! nu
          !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
          el_ph_sum_dp2(:,:) = (0.d0, 0.d0)
          DO ibnd_js=5,5
            DO jbnd_js = 5,5
              DO jpert_js = 1, 3 * nat
                DO ipert_js = 1, 3 * nat
                  el_ph_sum_dp2 (ipert_js, jpert_js) = el_ph_sum_dp2 (ipert_js,jpert_js)  +           &
                    conjg(g_int(jbnd_js,ibnd_js,ipert_js))*g_int(jbnd_js,ibnd_js,jpert_js)
                ENDDO ! ipert
              ENDDO! jpert
            ENDDO !jbnd
          ENDDO !ibnd
          do nu = 1, nmodes
            RawDefpot = (0.d0,0.d0)
            do mu = 1, 3 * nat
              do vu = 1, 3 * nat
                do mpred = 1, 3 * nat
                  do npred = 1, 3 * nat
                    RawDefpot = RawDefpot + conjg(zz_interp(vu,nu,iqph))*u_pat(vu,mpred)*el_ph_sum_dp2 (mpred, npred) &
                      & *conjg (u_pat(mu, npred))*zz_interp(mu,nu,iqph)
                  enddo!npred
                enddo!mpred
              enddo!vu
            enddo!mu
            RawDefpot = RawDefpot* amassCell
            !!     write(6,*)  'with g_matrix'
            write (idefpotunit_4, *) iqph,nu,sqrt(abs(real(RawDefpot)))/0.529177d0
          enddo  !! nu
          !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
          el_ph_sum_dp2(:,:) = (0.d0, 0.d0)
          DO ibnd_js=5,5
            DO jbnd_js = 6,6
              DO jpert_js = 1, 3 * nat
                DO ipert_js = 1, 3 * nat
                  el_ph_sum_dp2 (ipert_js, jpert_js) = el_ph_sum_dp2(ipert_js,jpert_js)  +           &
                    conjg(g_int(jbnd_js,ibnd_js,ipert_js))*g_int(jbnd_js,ibnd_js,jpert_js)
                ENDDO ! ipert
              ENDDO! jpert
            ENDDO !jbnd
          ENDDO !ibnd
          do nu = 1, nmodes
            RawDefpot = (0.d0,0.d0)
            do mu = 1, 3 * nat
              do vu = 1, 3 * nat
                do mpred = 1, 3 * nat
                  do npred = 1, 3 * nat
                    RawDefpot = RawDefpot +conjg(zz_interp(vu,nu,iqph))*u_pat(vu,mpred)*el_ph_sum_dp2 (mpred, npred) &
                      & *conjg (u_pat(mu, npred))*zz_interp(mu,nu,iqph)
                  enddo!npred
                enddo!mpred
              enddo!vu
            enddo!mu
            RawDefpot = RawDefpot* amassCell
            !!     write(6,*)  'with g_matrix'
            write (idefpotunit_5, *) iqph,nu,sqrt(abs(real(RawDefpot)))/0.529177d0
          enddo  !! nu
          !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
          el_ph_sum_dp2(:,:) = (0.d0, 0.d0)
          DO ibnd_js=4,4
            DO jbnd_js = 2,2
              DO jpert_js = 1, 3 * nat
                DO ipert_js = 1, 3 * nat
                  el_ph_sum_dp2 (ipert_js, jpert_js) = el_ph_sum_dp2(ipert_js,jpert_js)  +           &
                    conjg(g_int(jbnd_js,ibnd_js,ipert_js))*g_int(jbnd_js,ibnd_js,jpert_js)
                ENDDO ! ipert
              ENDDO! jpert
            ENDDO !jbnd
          ENDDO !ibnd
          do nu = 1, nmodes
            RawDefpot = (0.d0,0.d0)
            do mu = 1, 3 * nat
              do vu = 1, 3 * nat
                do mpred = 1, 3 * nat
                  do npred = 1, 3 * nat
                    RawDefpot = RawDefpot +conjg(zz_interp(vu,nu,iqph))*u_pat(vu,mpred)*el_ph_sum_dp2 (mpred, npred) &
                      & *conjg (u_pat(mu, npred))*zz_interp(mu,nu,iqph)
                  enddo!npred
                enddo!mpred
              enddo!vu
            enddo!mu
            RawDefpot = RawDefpot* amassCell
            !!     write(6,*)  'with g_matrix'
            write (idefpotunit_6, *) iqph,nu,sqrt(abs(real(RawDefpot)))/0.529177d0
          enddo  !! nu
          !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
          el_ph_sum_dp2(:,:) = (0.d0, 0.d0)
          DO ibnd_js=4,4
            DO jbnd_js = 3,3
              DO jpert_js = 1, 3 * nat
                DO ipert_js = 1, 3 * nat
                  el_ph_sum_dp2 (ipert_js, jpert_js) = el_ph_sum_dp2(ipert_js,jpert_js)  +           &
                    conjg(g_int(jbnd_js,ibnd_js,ipert_js))*g_int(jbnd_js,ibnd_js,jpert_js)
                ENDDO ! ipert
              ENDDO! jpert
            ENDDO !jbnd
          ENDDO !ibnd
          do nu = 1, nmodes
            RawDefpot = (0.d0,0.d0)
            do mu = 1, 3 * nat
              do vu = 1, 3 * nat
                do mpred = 1, 3 * nat
                  do npred = 1, 3 * nat
                    RawDefpot = RawDefpot +conjg(zz_interp(vu,nu,iqph))*u_pat(vu,mpred)*el_ph_sum_dp2 (mpred, npred) &
                      & *conjg (u_pat(mu, npred))*zz_interp(mu,nu,iqph)
                  enddo!npred
                enddo!mpred
              enddo!vu
            enddo!mu
            RawDefpot = RawDefpot* amassCell
            !!     write(6,*)  'with g_matrix'
            write (idefpotunit_7, *) iqph,nu,sqrt(abs(real(RawDefpot)))/0.529177d0
          enddo  !! nu

          !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
          el_ph_sum_dp2(:,:) = (0.d0, 0.d0)
          DO ibnd_js=4,4
            DO jbnd_js = 4,4
              DO jpert_js = 1, 3 * nat
                DO ipert_js = 1, 3 * nat
                  el_ph_sum_dp2 (ipert_js, jpert_js) = el_ph_sum_dp2(ipert_js,jpert_js)  +           &
                    conjg(g_int(jbnd_js,ibnd_js,ipert_js))*g_int(jbnd_js,ibnd_js,jpert_js)
                ENDDO ! ipert
              ENDDO! jpert
            ENDDO !jbnd
          ENDDO !ibnd
          do nu = 1, nmodes
            RawDefpot = (0.d0,0.d0)
            do mu = 1, 3 * nat
              do vu = 1, 3 * nat
                do mpred = 1, 3 * nat
                  do npred = 1, 3 * nat
                    RawDefpot = RawDefpot +conjg(zz_interp(vu,nu,iqph))*u_pat(vu,mpred)*el_ph_sum_dp2 (mpred, npred) &
                      & *conjg (u_pat(mu, npred))*zz_interp(mu,nu,iqph)
                  enddo!npred
                enddo!mpred
              enddo!vu
            enddo!mu
            RawDefpot = RawDefpot* amassCell
            !!     write(6,*)  'with g_matrix'
            write (idefpotunit_8, *) iqph,nu,sqrt(abs(real(RawDefpot)))/0.529177d0
          enddo  !! nu
        end do
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

        write(ilambdaunit) (xk_int(j,k),j=1,3)
        write(ilambdaunit) (((g_mu(i,j,mu),mu=1,nmodes),j=1,num_wann),i=1,num_wann)


      else
        DO k=1,nk_int      
          k_int=xk_int(:,k)

          time_interpolate(1)=io_time()
          call interp_on_k_and_q(k_int, irvec, xq_int(1,iqph),irvec_q,ndegen,ndegen_q, &
            num_wann,nmodes, ham_r ,nrpts,nrpts_q, g_int,g_op_r,num_kpts, nq, &
            eig_int,eig_int_q) 
          time_interpolate(2)=time_interpolate(2)+io_time()-time_interpolate(1)

          time_transf_g(1)=io_time()
          call transf_gcart_normal_modes_basis(num_wann,nmodes,&
            zz_interp(1,1,iqph-iqph_start_buf),g_int,g_mu)
          time_transf_g(2)=time_transf_g(2)+io_time()-time_transf_g(1)


          write(ilambdaunit) (xk_int(j,k),j=1,3)
          write(ilambdaunit) (((g_mu(i,j,mu),mu=1,nmodes),j=1,num_wann),i=1,num_wann)
        enddo !loop on k points
      end if

    enddo

  end subroutine compute_dump_matrix



end Module dump_matrix
