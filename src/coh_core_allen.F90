module coh_core
    !
    use w90_constants, only : dp
    implicit none
    
    contains

    subroutine coh_run()
        !
        ! Conventions
        ! Each electronic rate has 5 components: 
        ! 1. band index
        ! 2. k-point index
        ! 3. smearing index
        ! 4. collision, order: laser/elph/elel, laser/elel, laser/elph, laser
        ! 5. contribution index: 1 for euler/rk2, 2 for rk4, 7 for rkf45
        !
        ! Each phonon rate has 5 components
        ! 1. mode index
        ! 2. q-point index
        ! 3. smearing index
        ! 4. collision, order: elph/phph, elph, phph
        ! 5. contribution index: 1 for euler/rk2, 2 for rk4, 7 for rkf45
        !
        ! Each momentum/position rate has 4 components
        ! 1. mode index
        ! 2. smearing index
        ! 3. collision, order: harm/elph/phph, harm/elph, harm/phph, elph/phph, harm, elph, phph
        ! 4. contribution index: 1 for euler/rk2, 2 for rk4, 7 for rkf45
        !
        ! Each auxiliary electron/phonon occupation has 5 components
        ! 1. band/mode index
        ! 2. k/q-point index
        ! 3. smearing index
        ! 4. collision, as above + total in first position
        ! 5. contribution: 1 for euler/rk2/rk4, 2 for rkf45
        !
        use io_var, only : io_time, stdout, warning
        use input_param, only : nsigma,wan_start,wan_end,tot_time,integrator,timestep, thr_coh
        use coh_var, only : a,b,c,nbnd_dyn,nsteps,simulation_time,coh_nuq
        use w90_constants, only : hbar_evfs
        use espresso_dynamical_matrix, only : nmodes
        use photo_dynamical_matrix, only : nmodes_photo
        use kq_points, only : nk_int,nq_int
        use header, only : epiq_section,epiq_subsection
        use w90_comms, only : comms_array_split
        use w90_constants, only : cmplx_0
        use parallel_var, only : pe_id, nproc

        implicit none
        
        ! Local variables
        ! string containing integer time step
        character(len=256) :: str_int
        ! acceptation flag for adaptive propagation
        logical :: accepted=.false.
        ! various integers
        integer :: i, ik, isigma, iq, nu, j
        ! error estimate for stepsize adaptation and rescale factor for actual adaptaion
        real(kind=dp) :: err_coh, rescale_factor
        ! auxiliary time dependent frequencies and log derivatives
        real(kind=dp), allocatable :: omega_dress_aux(:,:,:, :), logder_omega_dress_aux(:,:,:, :)
        ! auxiliary electronic and phononic population for RK intermediate steps
        real(kind=dp), allocatable :: f_nk_aux(:,:,:,:), f_nkpq_aux(:,:,:,:,:), n_nuq_aux(:,:,:,:)
        ! coherence evolution rate and coherence auxiliary variable for intermediate RK steps
        complex(kind=dp), allocatable :: coh_rate(:,:,:,:),coh_nuq_aux(:,:,:,:)

        ! Selection of integrator type
        select case(integrator)
            case('RK2') 
                i=1
                j=1
            case('RK4')
                i=2
                j=1
            case('RKDP54')
                i=8
                j=2
        end select

        ! Allocation of rates and occupations
        allocate(coh_rate(nmodes,nq_int,nsigma,i)) ! more than one just for accumulation purposes  
        ! for the auxiliary variables only one is enough
        allocate(omega_dress_aux(nmodes,nq_int,nsigma,j))
        allocate(logder_omega_dress_aux(nmodes,nq_int,nsigma,j))
        allocate(f_nk_aux(nbnd_dyn,nk_int,nsigma,j))
        allocate(f_nkpq_aux(nbnd_dyn,nk_int,nq_int,nsigma,j))
        allocate(n_nuq_aux(nmodes,nq_int,nsigma,j))
        allocate(coh_nuq_aux(nmodes,nq_int,nsigma,j))
        
        ! Initialize coherence rates to 0
        omega_dress_aux = 0.0_dp
        logder_omega_dress_aux = 0.0_dp
        f_nk_aux = 0.0_dp
        f_nkpq_aux = 0.0_dp
        n_nuq_aux = 0.0_dp
        coh_nuq_aux = 0.0_dp
        coh_nuq = cmplx_0
        coh_rate = cmplx_0


        ! Print intial information 
        !if(nsteps(1) == 0) call calculate_and_save_observables_new( coh_rate(:,:,:,:,1),&
        !ph_rate(:,:,:,:,1), pol_rate(:,:,:,:,1), p_rate(:,:,:,1), 0 )
        !
        ! Here the dynamics begins
        !
        nsteps(1) = nsteps(1) + 1
        nsteps(2) = nsteps(2) + 1

        do while(simulation_time(2) - tot_time < 1.0d-6)
            
            ! writes the current step in str_int
            write(str_int,'(i6)') nsteps(1)
            call epiq_section("Timestep "//trim(adjustl(str_int)))
            !
            select case(integrator)
            !
            case('RK2')

                if (pe_id == 1) then
                    write(stdout,*) '    '
                    write(stdout,'("   Calculating rates 1/2      ",f11.3," s")') io_time()
                end if

                ! Compute rates
                call calculate_rates_new(omega_dress_aux(:, :, :, 1), logder_omega_dress_aux(:, :, :, 1), f_nk_aux(:, :, :, 1), &
                &                        f_nkpq_aux(:, :, :, :, 1), n_nuq_aux(:, :, :, 1), coh_nuq, coh_rate(:,:,:,1))
                ! Copy initial values 
                do isigma=1,nsigma
                    forall(nu=1:nmodes, iq=1:nq_int) coh_nuq_aux(nu,iq,isigma, 1) = coh_nuq(nu,iq,isigma)
                enddo
                ! Evolve
                call evolve_new(coh_nuq_aux(:, :, :, 1), coh_rate(:,:,:,1)*0.5_dp,timestep*0.5_dp)
                
                if (pe_id == 1) then
                    write(stdout,'("   Calculating rates 2/2      ",f11.3," s")') io_time()
                    write(stdout,*) '    '
                end if
                
                ! Compute rates
                call calculate_rates_new(omega_dress_aux(:, :, :, 1), logder_omega_dress_aux(:, :, :, 1), f_nk_aux(:, :, :, 1), &
                &                        f_nkpq_aux(:, :, :, :, 1), n_nuq_aux(:, :, :, 1), coh_nuq_aux(:, :, :, 1), coh_rate(:,:,:,1))
                ! Copy initial values
                do isigma=1,nsigma
                    forall(nu=1:nmodes, iq=1:nq_int) coh_nuq_aux(nu,iq,isigma,1) = coh_nuq(nu,iq,isigma)
                enddo
                ! Evolve 
                call evolve_new(coh_nuq_aux(:,:,:,1), coh_rate(:,:,:,1), timestep)
                
                ! Copy final values
                do isigma=1,nsigma
                    forall(nu=1:nmodes, iq=1:nq_int) coh_nuq(nu,iq,isigma) = coh_nuq_aux(nu,iq,isigma,1)
                enddo

                ! Update simulation time
                simulation_time(2) = simulation_time(2) + timestep
                simulation_time(1) = simulation_time(2)
                simulation_time(3) = simulation_time(3) + timestep
                
            case('RK4')
                if (pe_id == 1) then
                    write(stdout,*) '    '
                    write(stdout,'("   Calculating rates 1/2      ",f11.3," s")') io_time()
                end if
                
                ! Compute rates
                call calculate_rates_new(omega_dress_aux(:, :, :, 1), logder_omega_dress_aux(:, :, :, 1), f_nk_aux(:, :, :, 1), &
                &                        f_nkpq_aux(:, :, :, :, 1), n_nuq_aux(:, :, :, 1), coh_nuq, coh_rate(:,:,:,1))
                ! Copy initial values 
                do isigma=1,nsigma
                    forall(nu=1:nmodes, iq=1:nq_int) coh_nuq_aux(nu,iq,isigma,1) = coh_nuq(nu,iq,isigma)
                enddo
                ! Evolve
                call evolve_new(coh_nuq_aux(:, :, :, 1) ,coh_rate(:,:,:,1)*0.5_dp,timestep*0.5_dp)
                ! Update rates
                coh_rate(:,:,:,1) = coh_rate(:,:,:,1)/6.0_dp

                if (pe_id == 1) then
                    write(stdout,'("   Calculating rates 2/4      ",f11.3," s")') io_time()
                end if
                
                ! Compute rates
                call calculate_rates_new(omega_dress_aux(:, :, :, 1), logder_omega_dress_aux(:, :, :, 1), f_nk_aux(:, :, :, 1), &
                &                        f_nkpq_aux(:, :, :, :, 1), n_nuq_aux(:, :, :, 1), coh_nuq_aux(:, :, :, 1), coh_rate(:,:,:,2))
                ! Copy initial values 
                do isigma=1,nsigma
                    forall(nu=1:nmodes, iq=1:nq_int) coh_nuq_aux(nu,iq,isigma,1) = coh_nuq(nu,iq,isigma)
                enddo
                ! Evolve
                call evolve_new(coh_nuq_aux(:, :, :, 1),coh_rate(:,:,:,2)*0.5_dp,timestep*0.5_dp)
                ! Update rates
                coh_rate(:,:,:,1) = coh_rate(:,:,:,1) + coh_rate(:,:,:,2)/3.0_dp
                
                if (pe_id == 1) then
                    write(stdout,'("   Calculating rates 3/4      ",f11.3," s")') io_time()
                end if

                ! Compute rates
                call calculate_rates_new(omega_dress_aux(:, :, :, 1), logder_omega_dress_aux(:, :, :, 1), f_nk_aux(:, :, :, 1), &
                &                        f_nkpq_aux(:, :, :, :, 1), n_nuq_aux(:, :, :, 1), coh_nuq_aux(:,:,:,1), coh_rate(:,:,:,2))
                ! Copy initial values 
                do isigma=1,nsigma
                    forall(nu=1:nmodes, iq=1:nq_int) coh_nuq_aux(nu,iq,isigma,1) = coh_nuq(nu,iq,isigma)
                enddo
                ! Evolve
                call evolve_new(coh_nuq_aux(:,:,:,1),coh_rate(:,:,:,2),timestep)
                ! Update rates
                coh_rate(:,:,:,1) = coh_rate(:,:,:,1) + coh_rate(:,:,:,2)/3.0_dp
                
                if (pe_id == 1) then
                    write(stdout,'("   Calculating rates 4/4      ",f11.3," s")') io_time()
                    write(stdout,*) '    '
                end if

                ! Compute rates
                call calculate_rates_new(omega_dress_aux(:, :, :, 1), logder_omega_dress_aux(:, :, :, 1), f_nk_aux(:, :, :, 1), &
                &                        f_nkpq_aux(:, :, :, :, 1), n_nuq_aux(:, :, :, 1), coh_nuq_aux(:,:,:,1), coh_rate(:,:,:,2))
                ! Update rates
                coh_rate(:,:,:,1) = coh_rate(:,:,:,1) + coh_rate(:,:,:,2)/6.0_dp
                ! Copy initial values
                do isigma=1,nsigma
                    forall(nu=1:nmodes, iq=1:nq_int) coh_nuq_aux(nu,iq,isigma,1) = coh_nuq(nu,iq,isigma)
                enddo
                ! Evolve
                call evolve_new(coh_nuq_aux(:, :, :, 1), coh_rate(:,:,:,1), timestep)

                ! Copy final values
                do isigma=1,nsigma
                    forall(nu=1:nmodes, iq=1:nq_int) coh_nuq(nu,iq,isigma) = coh_nuq_aux(nu,iq,isigma,1)
                enddo

                ! Update simulation time
                simulation_time(2) = simulation_time(2) + timestep
                simulation_time(1) = simulation_time(2)
                simulation_time(3) = simulation_time(3) + timestep
                
            case('RKDP54')
                do
                    if (pe_id == 1) then
                        write(stdout,*) '    '
                        write(stdout,'("   Calculating rates 1/7      ",f11.3," s")') io_time()
                    end if
                    
                    ! Compute rates
                    if(.not.accepted) then 
                        call calculate_rates_new(omega_dress_aux(:, :, :, 1), logder_omega_dress_aux(:, :, :, 1), f_nk_aux(:, :, :, 1), &
                        &                        f_nkpq_aux(:, :, :, :, 1), n_nuq_aux(:, :, :, 1), coh_nuq, coh_rate(:,:,:,1))
                    endif
                    ! Copy initial values 
                    do isigma=1,nsigma
                        ! here both component of coh_nuq_aux are used to store the initial value as teh second will be used 
                        ! the second estimate of the next evolution step
                        forall(nu=1:nmodes, iq=1:nq_int) coh_nuq_aux(nu,iq,isigma,:) = coh_nuq(nu,iq,isigma)
                    enddo
                    ! Set rates for partial evolution
                    coh_rate(:,:,:,8) = coh_rate(:,:,:,1)*a(1,1)
                    ! Evolve
                    call evolve_new(coh_nuq_aux(:,:,:,1), coh_rate(:,:,:,8), timestep*c(1))

                    if (pe_id == 1) then
                        write(stdout,'("   Calculating rates 2/7      ",f11.3," s")') io_time()
                    end if
                   
                    ! Compute rates
                    call calculate_rates_new(omega_dress_aux(:, :, :, 1), logder_omega_dress_aux(:, :, :, 1), f_nk_aux(:, :, :, 1), &
                    &                        f_nkpq_aux(:, :, :, :, 1), n_nuq_aux(:, :, :, 1), coh_nuq_aux(:,:,:,1), coh_rate(:,:,:,2))
                    ! Copy initial values 
                    do isigma=1,nsigma
                        forall(nu=1:nmodes, iq=1:nq_int) coh_nuq_aux(nu,iq,isigma,1) = coh_nuq(nu,iq,isigma)
                    enddo
                    ! Set rates for partial evolution
                    coh_rate(:,:,:,8) = coh_rate(:,:,:,1)*a(2,1)
                    do i=2,2
                        coh_rate(:,:,:,8) = coh_rate(:,:,:,8) + coh_rate(:,:,:,i)*a(2,i)
                    enddo
                    ! Evolve
                    call evolve_new(coh_nuq_aux(:,:,:,1), coh_rate(:,:,:,8), timestep*c(2))

                    if (pe_id == 1) then
                        write(stdout,'("   Calculating rates 3/7      ",f11.3," s")') io_time()
                    end if

                    ! Compute rates
                    call calculate_rates_new(omega_dress_aux(:, :, :, 1), logder_omega_dress_aux(:, :, :, 1), f_nk_aux(:, :, :, 1), &
                    &                        f_nkpq_aux(:, :, :, :, 1), n_nuq_aux(:, :, :, 1), coh_nuq_aux(:,:,:,1), coh_rate(:,:,:,3))
                    ! Copy initial values 
                    do isigma=1,nsigma
                        forall(nu=1:nmodes, iq=1:nq_int) coh_nuq_aux(nu,iq,isigma,1) = coh_nuq(nu,iq,isigma)
                    enddo
                    ! Set rates for partial evolution
                    coh_rate(:,:,:,8) = coh_rate(:,:,:,1)*a(3,1)
                    do i=2,3
                        coh_rate(:,:,:,8) = coh_rate(:,:,:,8) + coh_rate(:,:,:,i)*a(3,i)
                    enddo
                    ! Evolve
                    call evolve_new(coh_nuq_aux(:,:,:,1), coh_rate(:,:,:,8), timestep*c(3))

                    if (pe_id == 1) then
                        write(stdout,'("   Calculating rates 4/7      ",f11.3," s")') io_time()
                    end if
                    
                    ! Compute rates
                    call calculate_rates_new(omega_dress_aux(:, :, :, 1), logder_omega_dress_aux(:, :, :, 1), f_nk_aux(:, :, :, 1), &
                    &                        f_nkpq_aux(:, :, :, :, 1), n_nuq_aux(:, :, :, 1), coh_nuq_aux(:,:,:,1), coh_rate(:,:,:,4))
                    ! Copy initial values 
                    do isigma=1,nsigma
                        forall(nu=1:nmodes, iq=1:nq_int) coh_nuq_aux(nu,iq,isigma,1) = coh_nuq(nu,iq,isigma)
                    enddo
                    ! Set rates for partial evolution
                    coh_rate(:,:,:,8) = coh_rate(:,:,:,1)*a(4,1)
                    do i=2,4
                        coh_rate(:,:,:,8) = coh_rate(:,:,:,8) + coh_rate(:,:,:,i)*a(4,i)
                    enddo
                    ! Evolve
                    call evolve_new(coh_nuq_aux(:,:,:,1), coh_rate(:,:,:,8),timestep*c(4))

                    if (pe_id == 1) then
                        write(stdout,'("   Calculating rates 5/7      ",f11.3," s")') io_time()
                    end if
                    
                    ! Compute rates
                    call calculate_rates_new(omega_dress_aux(:, :, :, 1), logder_omega_dress_aux(:, :, :, 1), f_nk_aux(:, :, :, 1), &
                    &                        f_nkpq_aux(:, :, :, :, 1), n_nuq_aux(:, :, :, 1), coh_nuq_aux(:,:,:,1), coh_rate(:,:,:,5))
                    ! Copy initial values 
                    do isigma=1,nsigma
                        forall(nu=1:nmodes, iq=1:nq_int) coh_nuq_aux(nu,iq,isigma,1) = coh_nuq(nu,iq,isigma)
                    enddo
                    ! Set rates for partial evolution
                    coh_rate(:,:,:,8) = coh_rate(:,:,:,1)*a(5,1)
                    do i=2,5
                        coh_rate(:,:,:,8) = coh_rate(:,:,:,8) + coh_rate(:,:,:,i)*a(5,i)
                    enddo
                    ! Evolve
                    call evolve_new(coh_nuq_aux(:,:,:,1), coh_rate(:,:,:,8),timestep*c(5))


                    if (pe_id == 1) then
                        write(stdout,'("   Calculating rates 6/7      ",f11.3," s")') io_time()
                    end if
                    
                    ! Compute rates
                    call calculate_rates_new(omega_dress_aux(:, :, :, 1), logder_omega_dress_aux(:, :, :, 1), f_nk_aux(:, :, :, 1), &
                    &                        f_nkpq_aux(:, :, :, :, 1), n_nuq_aux(:, :, :, 1), coh_nuq_aux(:,:,:,1), coh_rate(:,:,:,6))
                    ! Copy initial values 
                    do isigma=1,nsigma
                        forall(nu=1:nmodes, iq=1:nq_int) coh_nuq_aux(nu,iq,isigma,1) = coh_nuq(nu,iq,isigma)
                    enddo
                    ! Set rates for partial evolution
                    coh_rate(:,:,:,8) = coh_rate(:,:,:,1)*a(6,1)
                    do i=2,6
                        coh_rate(:,:,:,8) = coh_rate(:,:,:,8)+coh_rate(:,:,:,i)*a(6,i)
                    enddo
                    ! Evolve
                    call evolve_new(coh_nuq_aux(:,:,:,1), coh_rate(:,:,:,8),timestep*c(6))
                
                    if (pe_id == 1) then
                        write(stdout,'("   Calculating rates 7/7      ",f11.3," s")') io_time()
                        write(stdout,*) '    '
                    end if
                    
                    ! Compute rates
                    call calculate_rates_new(omega_dress_aux(:, :, :, 1), logder_omega_dress_aux(:, :, :, 1), f_nk_aux(:, :, :, 1), &
                    &                        f_nkpq_aux(:, :, :, :, 1), n_nuq_aux(:, :, :, 1), coh_nuq_aux(:,:,:,1), coh_rate(:,:,:,7))
                    ! Copy occupations at previous step
                    do isigma=1,nsigma
                        forall(nu=1:nmodes, iq=1:nq_int) coh_nuq_aux(nu,iq,isigma,1) = coh_nuq(nu,iq,isigma)
                    enddo
                    ! Get 5th order estimate
                    coh_rate(:,:,:,8) = coh_rate(:,:,:,1)*b(1,1)
                    do i=2,7
                        coh_rate(:,:,:,8) = coh_rate(:,:,:,8) + coh_rate(:,:,:,i)*b(1,i)
                    enddo
                    call evolve_new(coh_nuq_aux(:,:,:,1), coh_rate(:,:,:,8),timestep) 
                    ! Get 4th order estimate
                    coh_rate(:,:,:,8) = coh_rate(:,:,:,1)*b(2,1)
                    do i=2,7
                        coh_rate(:,:,:,8) = coh_rate(:,:,:,8) + coh_rate(:,:,:,i)*b(2,i)
                    enddo
                    call evolve_new(coh_nuq_aux(:,:,:,2), coh_rate(:,:,:,8), timestep) 
                    ! Find propagation error
                    err_coh = maxval(zabs((coh_nuq_aux(:,:,:,1) - coh_nuq_aux(:,:,:,2))))
                    ! Check if step is accepted
                    accepted = (err_coh < thr_coh )
                    ! Estimate rescale factor
                    rescale_factor = min(max(0.9*(thr_coh / err_coh)**0.2, 0.50_dp), 2.00_dp)    
                    write(stdout, *) 'The rescale factor is ', rescale_factor
                    ! Check how many steps we can skip for el-el, el-ph, ph-ph
                    if(.not.accepted) then
                        call warning('carrier_dynamics', &
                        'Propagation error above bounds, reducing timestep')
                        ! Update simulation time
                        timestep = timestep * rescale_factor
                        simulation_time(1) = simulation_time(2)
                    else
                        ! Update simulation time
                        simulation_time(2) = simulation_time(2) + timestep
                        simulation_time(1) = simulation_time(2)
                        simulation_time(3) = simulation_time(3) + timestep
                        ! Update timestep
                        timestep = timestep * rescale_factor
                        ! Copy final rates
                        coh_rate(:,:,:,1) = coh_rate(:,:,:,7)
                        ! Copy final values
                        do isigma=1,nsigma
                            forall(nu=1:nmodes, iq=1:nq_int) coh_nuq(nu,iq,isigma) = coh_nuq_aux(nu,iq,isigma,1)
                        enddo
                    endif
                    ! Exit the loop if accepted
                    if(accepted) exit
                enddo
            end select
            ! Calculate and print observables
            !if(simulation_time(3) >= print_out_every) then
            call save_observable(coh_nuq)
            nsteps(2) = nsteps(2) + 1
            !simulation_time(3) = 0.0_dp
            !endif
            nsteps(1) = nsteps(1) + 1
            !
        enddo

    end subroutine coh_run

    subroutine calculate_rates_new(omega_dress_aux, logder_omega_dress_aux, f_nk_aux, f_nkpq_aux, n_nuq_aux, coh_nuq_aux, coh_rate)

        use input_param, only : nsigma
        use io_var, only : io_time,warning, stdout
        use espresso_dynamical_matrix, only : nmodes
        use coh_var, only : nbnd_dyn
        use kq_points, only : nk_int,nq_int

        implicit none
        
        complex(kind=dp), intent(inout) :: coh_nuq_aux(nmodes,nq_int,nsigma)
        complex(kind=dp), intent(inout) :: coh_rate(nmodes,nq_int,nsigma)
        real(kind=dp), intent(inout) :: omega_dress_aux(nmodes,nq_int,nsigma),logder_omega_dress_aux(nmodes,nq_int,nsigma)
        real(kind=dp), intent(inout) :: f_nk_aux(nbnd_dyn,nk_int,nsigma), f_nkpq_aux(nbnd_dyn,nk_int,nq_int,nsigma),n_nuq_aux(nmodes,nq_int,nsigma)
        
        ! Comute analytic values of functions at current time
        call compute_analytic_occ(omega_dress_aux, logder_omega_dress_aux, f_nk_aux, f_nkpq_aux, n_nuq_aux)

        call compute_coh_rates(omega_dress_aux, logder_omega_dress_aux, f_nk_aux, f_nkpq_aux, n_nuq_aux,coh_nuq_aux,coh_rate)

    end subroutine calculate_rates_new

    subroutine compute_analytic_occ(omega_dress_aux, logder_omega_dress_aux, f_nk_aux, f_nkpq_aux, n_nuq_aux)

        use coh_var, only : simulation_time, f_nk, f_nk_photo, f_nkpq, f_nkpq_photo, n_nuq, omega_bo, omega_bo_photo, nbnd_dyn
        use espresso_dynamical_matrix, only : nmodes
        use kq_points, only : nk_int, nq_int
        
        use input_param, only : transient_time, nsigma
        use parallel_var, only : pe_id, nproc
        use w90_comms, only : comms_array_split
        
        implicit none

        ! the idea here is to implement a simple analytical model to describe the electronic and phononic dynamics
        ! for electrons smooth change from single fermi distribution to double fermi distribution
        !
        !                smooth(x) = 6*(x/a)^5 - 15*(x/a)^4 + 10*(x/a)^3    --->      smooth(0)=0 , smooth(a)=1
        !                f_nk_aux =  f_nk + (f_nk_photo - f_nk)*smooth(t/t_final)
        !
        !                n_nuq_aux = n_nuq              forall t
        !

        ! local variable 
        integer :: ik_dum,ik,iq,isigma,i,nu
        integer :: counts(nproc),displs(nproc)
        
        ! input and outputr variables
        real(kind=dp), intent(inout) :: f_nk_aux(nbnd_dyn,nk_int,nsigma), f_nkpq_aux(nbnd_dyn,nk_int,nq_int,nsigma), n_nuq_aux(nmodes,nq_int,nsigma)
        real(kind=dp), intent(inout) :: omega_dress_aux(nmodes,nq_int,nsigma), logder_omega_dress_aux(nmodes,nq_int,nsigma)
        real(kind=dp) :: smooth, dsmooth 

        call comms_array_split(nk_int,counts,displs)

        ! compute smooth step function at current time
        smooth = 6.0_dp*(simulation_time(1)/transient_time)**5 - 15.0_dp*(simulation_time(1)/transient_time)**4 + &
        &        10.0_dp*(simulation_time(1)/transient_time)**3
        dsmooth = (30.0_dp*(simulation_time(1)**4)/(transient_time**5) - 60.0_dp*(simulation_time(1)**3)/(transient_time**4) + &
        &          30.0_dp*(simulation_time(1)**2)/(transient_time)**3)
        !write(*, *) simulation_time(1), smooth, dsmooth
        ! electrons
        if (simulation_time(1) < transient_time) then
            do isigma = 1, nsigma
                do i = 1, nbnd_dyn
                    do ik_dum = 1, counts(pe_id)
                        ik = ik_dum + displs(pe_id)
                        f_nk_aux(i,ik,isigma) = f_nk(i,ik_dum,isigma) + (f_nk_photo(i,ik_dum,isigma) - f_nk(i,ik_dum,isigma))*smooth
                        !if(i .eq. 5 .and. ik.eq.2) write(*, *) f_nk(i,ik_dum,isigma), f_nk_photo(i,ik_dum,isigma), f_nk_aux(i,ik,isigma)
                        do iq = 1, nq_int
                            f_nkpq_aux(i,ik,iq,isigma) = f_nkpq(i,ik_dum,iq,isigma) + (f_nkpq_photo(i,ik_dum,iq,isigma) - f_nkpq(i,ik_dum,iq, isigma))*smooth
                            !if(i .eq. 5 .and. ik.eq.2) write(*, *) f_nkpq(i,ik_dum,iq, isigma), f_nkpq_photo(i,ik_dum,iq, isigma), f_nkpq_aux(i,ik,iq, isigma)
                        enddo
                    enddo
                enddo  
            enddo
        !else
        !    do isigma = 1, nsigma
        !        do ik_dum = 1, counts(pe_id)
        !            ik = ik_dum + displs(pe_id)
        !            do i = 1, num_wann
        !                do i = 1, num_wann
        !                    f_nk_aux(i,ik,isigma) = f_nk_photo(i,ik,isigma)
        !                enddo
        !            enddo
        !        enddo  
        !    enddo
        endif


        ! phonons
        if (simulation_time(1) < transient_time) then
            do iq = 1, nq_int
                do nu = 1, nmodes
                    do isigma = 1, nsigma
                        omega_dress_aux(nu,iq,isigma) = omega_bo(nu,iq) + (omega_bo_photo(nu,iq) - omega_bo(nu,iq))*smooth
                        logder_omega_dress_aux(nu,iq,isigma) = ((omega_bo_photo(nu,iq) - omega_bo(nu,iq))*dsmooth) / omega_dress_aux(nu,iq,isigma)
                        n_nuq_aux(nu,iq,isigma) = n_nuq(nu,iq,isigma)
                    enddo
                enddo
            enddo 
        !else
        !    do isigma = 1, nsigma
        !        do ik_dum = 1, counts(pe_id)
        !            ik = ik_dum + displs(pe_id)
        !            do i = 1, num_wann
        !                do i = 1, num_wann
        !                    n_nuq_aux(nu,iq,isigma) = n_nuq(nu,iq,isigma)
        !                enddo
        !            enddo
        !        enddo  
        !    enddo
        endif

    
    end subroutine compute_analytic_occ
    
    subroutine compute_coh_rates(omega_dress_aux, logder_omega_dress_aux, f_nk_aux, &
    &                            f_nkpq_aux, n_nuq_aux,coh_nuq_aux,coh_rate)

        use io_var, only : io_time, stdout
        use input_param, only : nsigma,sigma_min,dsigma,wan_start,wan_end,idx_wann_val,ngauss, efermi_val, efermi_cond
        use espresso_dynamical_matrix, only : nmodes
        use kq_points, only : nk_int,nq_int
        use cpu_timing, only : time_rates
        use parallel_var, only : nproc, pe_id, loop_percentage
        use w90_comms, only : comms_array_split, comms_allreduce
        use w90_constants, only : pi,Ryd2eV,hbar_evfs, cmplx_i
        use coh_var, only : nbnd_dyn,max_omega,spin_factor,omega_dress,g_nm_kq_nu,eig_ks, eig_ks_kpq
        
        implicit none
        
        ! Input variables
        real(kind=dp), intent(in) :: omega_dress_aux(nmodes,nq_int,nsigma),logder_omega_dress_aux(nmodes,nq_int,nsigma)
        real(kind=dp), intent(in) :: f_nk_aux(nbnd_dyn,nk_int,nsigma), f_nkpq_aux(nbnd_dyn,nk_int,nq_int,nsigma), n_nuq_aux(nmodes,nq_int,nsigma)
        complex(kind=dp), intent(in) :: coh_nuq_aux(nmodes,nq_int,nsigma)
        complex(kind=dp), intent(inout) :: coh_rate(nmodes,nq_int,nsigma)
        
        ! Local variables 
        integer :: isigma,iq,ik_dum,ik,i,j,nu,counts(nproc),displs(nproc), hit_countm, hit_countp
        complex(kind=dp), allocatable :: coh_rate_tmp(:,:,:)
        real(kind=dp) :: deltap(nsigma), deltam(nsigma),inv_degauss(nsigma),eig_mkpq(nbnd_dyn, nsigma),eig_nk(nbnd_dyn, nsigma),f_nk1(nbnd_dyn,nsigma),&
        f_mkpq(nbnd_dyn,nsigma),omega_nuq(nmodes,nsigma),n_nuq1(nmodes,nsigma),g_mu2(nbnd_dyn,nbnd_dyn,nmodes)
        real(kind=dp) :: w0g1(nsigma), w0g2(nsigma)
        
        ! Time clock
        time_rates(1) = io_time()

        ! Parallel variables
        call comms_array_split(nk_int,counts,displs)
        
        ! Allocate and initialize tmp variables
        allocate(coh_rate_tmp(nmodes,nq_int,nsigma))
        coh_rate_tmp = (0.0_dp, 0.0_dp)
        ! Inverse smearing
        do isigma=1,nsigma
            inv_degauss(isigma)=1.0_dp/(sigma_min+dsigma*(isigma-1))
        enddo

        do iq = 1, nq_int
            ! Define variables
            omega_nuq(:,:) = omega_dress_aux(:,iq,:)
            n_nuq1(:,:) = n_nuq_aux(:,iq,:)
            !
            do ik_dum=1,counts(pe_id)
                ik = ik_dum + displs(pe_id)
                ! Define local copies of eigenvectors in eV for current k,q (we take them from global arrays so the index is ik_dum and not ik)
                forall(isigma=1:nsigma) eig_nk(:, isigma)=eig_ks(wan_start:wan_end,ik)
                forall(isigma=1:nsigma) eig_mkpq(:, isigma)=eig_ks_kpq(wan_start:wan_end, ik, iq)

                !write(*, *) 'Im process ', pe_id, ' and I have', ik, eig_nk(:, :)
                !write(*, *) 'Im process ', pe_id, ' and I have', ik, eig_mkpq(:, :)
                
                ! Define local copies time dependent occupations
                f_nk1=f_nk_aux(:,ik,:)
                f_mkpq=f_nkpq_aux(:, ik, iq, :)
                ! El-ph coupling modulus squared
                g_mu2(:,:,:) = g_nm_kq_nu(:,:,ik_dum,iq,:)
                ! Cycle on n,m,nu
                do j=1, idx_wann_val - wan_start + 1
                    w0g1 = w0gauss_vec ( (efermi_val - eig_nk(j,:)) * inv_degauss(:), 0) * inv_degauss(:)
                    do i=1, idx_wann_val - wan_start + 1
                        !write(*, *) 'Im process ', pe_id, ' and i have ',  ik, j, i, all(abs(eig_mkpq(j,:) - eig_nk(i,:)) > max_omega+3.0_dp/inv_degauss(:))
                        !if(all(abs(eig_mkpq(j,:) - eig_nk(i,:)) > max_omega+3.0_dp/inv_degauss(:))) cycle
                        w0g2 = w0gauss_vec ( (efermi_val - eig_mkpq(i,:)) * inv_degauss(:), 0) * inv_degauss(:)
                        do nu=1,nmodes
                            if(any(abs(eig_mkpq(j,:)-eig_nk(i,:)-omega_nuq(nu,:))*inv_degauss(:) < 3.0_dp)) then 
                                ! Dirac delta (ekpqm-ekn-wqnu)
                                deltam(:) = w0gauss_vec((eig_mkpq(j,:)-eig_nk(i,:)-omega_nuq(nu,:))*inv_degauss(:), 0 )*inv_degauss(:)
                                !write(*, *) 'Im process ', pe_id, ' and I have', ik, i, j, nu, deltam(:)
                                !if(pe_id == 2) write(*, *) deltam(:)
                                ! Update phonon rate decay
                                coh_rate_tmp(nu,iq,:)=coh_rate_tmp(nu,iq,:) - g_mu2(j,i,nu) * &
                                & w0g1 * w0g2 * coh_nuq_aux(nu,iq,:) * omega_dress_aux(nu, iq, :)
                                !write(stdout, *) 'deltam', ik, j, i, nu, g_mu2(j,i,nu), deltam
                                !write(*, *) 'Im process ', pe_id, ' and I have', ik, i, j, nu, g_mu2(j,i,nu) * &
                                !& deltam(:) * (f_mkpq(j,:)-f_nk1(i,:)) * coh_nuq_aux(nu,iq,:)
                                ! Update phonon rate drive
                                coh_rate_tmp(nu,iq,:)=coh_rate_tmp(nu,iq,:) + g_mu2(j,i,nu) * deltam(:) *&
                                & ( -n_nuq1(nu,:)*(f_mkpq(j,:)-f_nk1(i,:)) +  f_mkpq(j,:)*(f_nk1(i,:)-1.0_dp)) 
                                !write(*, *) 'Im process ', pe_id, ' and I have', ik, i, j, nu, g_mu2(j,i,nu)* &
                                !& ( -deltam(:)*(n_nuq1(nu,:)*(f_mkpq(j,:)-f_nk1(i,:)) + f_mkpq(j,:)*(f_nk1(i,:)-1.0_dp)) )
                                !if(pe_id == 2) write(*, *) coh_rate_tmp(nu,iq,:)
                            endif
                            if(any(abs(eig_mkpq(j,:)-eig_nk(i,:)+omega_nuq(nu,:))*inv_degauss(:) < 3.0_dp)) then 
                                ! Dirac delta (ekpqm-ekn+wqnu)
                                deltap(:) = w0gauss_vec((eig_mkpq(j,:)-eig_nk(i,:)+omega_nuq(nu,:))*inv_degauss(:), 0)*inv_degauss(:)                 
                                !if(pe_id == 2) write(*, *) deltap(:)
                                ! Update phonon rate decay
                                coh_rate_tmp(nu,iq,:)=coh_rate_tmp(nu,iq,:) - g_mu2(j,i,nu) * &
                                &  w0g1 * w0g2 * coh_nuq_aux(nu,iq,:) * omega_dress_aux(nu, iq, :)
                                !write(stdout, *) 'deltap', ik, j, i, nu, g_mu2(j,i,nu), deltap
                                ! Update phonon rate drive
                                coh_rate_tmp(nu,iq,:)=coh_rate_tmp(nu,iq,:) + g_mu2(j,i,nu) * deltap(:) * &
                                & ( n_nuq1(nu,:)*(f_mkpq(j,:)-f_nk1(i,:)) + f_nk1(j,:)*(f_mkpq(i,:)-1.0_dp) ) 
                                !if(pe_id == 2) write(*, *) coh_rate_tmp(nu,iq,:)
                            endif
                        enddo
                    enddo
                enddo
                do j = idx_wann_val + 1, wan_end - wan_start + 1
                    w0g1 = w0gauss_vec ( (efermi_val - eig_nk(j,:)) * inv_degauss(:), 0) * inv_degauss(:)
                    do i=idx_wann_val + 1, wan_end - wan_start + 1
                        !write(*, *) 'Im process ', pe_id, ' and i have ',  ik, j, i, all(abs(eig_mkpq(j,:) - eig_nk(i,:)) > max_omega+3.0_dp/inv_degauss(:))
                        !if(all(abs(eig_mkpq(j,:) - eig_nk(i,:)) > max_omega+3.0_dp/inv_degauss(:))) cycle
                        w0g2 = w0gauss_vec ( (efermi_val - eig_mkpq(i,:)) * inv_degauss(:), 0) * inv_degauss(:)
                        do nu=1,nmodes
                            if(any(abs(eig_mkpq(j,:)-eig_nk(i,:)-omega_nuq(nu,:))*inv_degauss(:) < 3.0_dp)) then 
                                ! Dirac delta (ekpqm-ekn-wqnu)
                                deltam(:) = w0gauss_vec((eig_mkpq(j,:)-eig_nk(i,:)-omega_nuq(nu,:))*inv_degauss(:), 0 )*inv_degauss(:)
                                !write(*, *) 'Im process ', pe_id, ' and I have', ik, i, j, nu, deltam(:)
                                !if(pe_id == 2) write(*, *) deltam(:)
                                ! Update phonon rate decay
                                coh_rate_tmp(nu,iq,:)=coh_rate_tmp(nu,iq,:) - g_mu2(j,i,nu) * &
                                & w0g1 * w0g2 * coh_nuq_aux(nu,iq,:) * omega_dress_aux(nu, iq, :)
                                !write(stdout, *) 'deltam', ik, j, i, nu, g_mu2(j,i,nu), deltam
                                !write(*, *) 'Im process ', pe_id, ' and I have', ik, i, j, nu, g_mu2(j,i,nu) * &
                                !& deltam(:) * (f_mkpq(j,:)-f_nk1(i,:)) * coh_nuq_aux(nu,iq,:)
                                ! Update phonon rate drive
                                coh_rate_tmp(nu,iq,:)=coh_rate_tmp(nu,iq,:) + g_mu2(j,i,nu) * deltam(:) *&
                                & ( -n_nuq1(nu,:)*(f_mkpq(j,:)-f_nk1(i,:)) +  f_mkpq(j,:)*(f_nk1(i,:)-1.0_dp)) 
                                !write(*, *) 'Im process ', pe_id, ' and I have', ik, i, j, nu, g_mu2(j,i,nu)* &
                                !& ( -deltam(:)*(n_nuq1(nu,:)*(f_mkpq(j,:)-f_nk1(i,:)) + f_mkpq(j,:)*(f_nk1(i,:)-1.0_dp)) )
                                !if(pe_id == 2) write(*, *) coh_rate_tmp(nu,iq,:)
                            endif
                            if(any(abs(eig_mkpq(j,:)-eig_nk(i,:)+omega_nuq(nu,:))*inv_degauss(:) < 3.0_dp)) then 
                                ! Dirac delta (ekpqm-ekn+wqnu)
                                deltap(:) = w0gauss_vec((eig_mkpq(j,:)-eig_nk(i,:)+omega_nuq(nu,:))*inv_degauss(:), 0)*inv_degauss(:)                 
                                !if(pe_id == 2) write(*, *) deltap(:)
                                ! Update phonon rate decay
                                coh_rate_tmp(nu,iq,:)=coh_rate_tmp(nu,iq,:) - g_mu2(j,i,nu) * &
                                &  w0g1 * w0g2 * coh_nuq_aux(nu,iq,:) * omega_dress_aux(nu, iq, :)
                                !write(stdout, *) 'deltap', ik, j, i, nu, g_mu2(j,i,nu), deltap
                                ! Update phonon rate drive
                                coh_rate_tmp(nu,iq,:)=coh_rate_tmp(nu,iq,:) + g_mu2(j,i,nu) * deltap(:) * &
                                & ( n_nuq1(nu,:)*(f_mkpq(j,:)-f_nk1(i,:)) + f_nk1(j,:)*(f_mkpq(i,:)-1.0_dp) ) 
                                !if(pe_id == 2) write(*, *) coh_rate_tmp(nu,iq,:)
                            endif
                        enddo
                    enddo
                enddo
                !call loop_percentage('  Calculating coh rates', (iq - 1)*nk_int + ik, nq_int*nk_int)
                !write(*, *) 'Im process', pe_id, ' and I have ', coh_rate_tmp(:,iq,:)
            enddo
        enddo

        ! Collect results
        !write(stdout, *) ''
        !write(stdout, *) coh_rate_tmp(:, :, :)
        !write(stdout, *) ''
        call comms_allreduce(coh_rate_tmp(1, 1, 1), nmodes*nq_int*nsigma,'SUM')
        !write(stdout, *) coh_rate_tmp(:, :, :)
        !write(stdout, *) ''
        ! do nu = 1, nmodes
        !     do iq = 1, nq_int
        !         do isigma=1,nsigma
        !             call comms_allreduce(coh_rate_tmp(nu, iq, isigma),1,'SUM')
        !             !call comms_allgatherv(coh_rate_tmp(:,:,isigma),nmodes*counts(pe_id),coh_rate(:,:,isigma),nmodes*counts,nmodes*displs)
        !         enddo
        !     enddo
        ! enddo
        !
        ! call comms_allreduce(coh_rate(1,1,1),nbnd_dyn*nk_int*nsigma,'SUM')
        ! Convert the rates to 1/fs and linewidth to eV
        coh_rate = spin_factor*pi*Ryd2eV/(hbar_evfs*real(nk_int,dp))*coh_rate_tmp
       
        ! Deallocate tmp variables
        deallocate(coh_rate_tmp)

        ! Add analytic frequency contrbution coming from coherent dynamics
        do iq = 1, nq_int
            do nu=1,nmodes
                coh_rate(nu,iq,:) = coh_rate(nu,iq,:) - 2*cmplx_i*(omega_dress_aux(nu,iq,:)/hbar_evfs)*coh_nuq_aux(nu,iq,:) + logder_omega_dress_aux(nu,iq,:)*coh_nuq_aux(nu,iq,:) !coh_rate(nu,iq,:)
            enddo
        enddo
        ! Time clock
        time_rates(2) = time_rates(2) + io_time() - time_rates(1)
        !
    end subroutine compute_coh_rates

    subroutine evolve_new(coh_nuq_aux, coh_rate, dt)

        use input_param, only : nsigma, wan_start,wan_end,timestep
        use kq_points, only : nk_int, nq_int
        use espresso_dynamical_matrix, only : nmodes
        use coh_var, only : simulation_time, nbnd_dyn

        implicit none

        ! Input variables
        complex(kind=dp), intent(inout) :: coh_nuq_aux(nmodes,nq_int,nsigma)
        complex(kind=dp), intent(in) :: coh_rate(nmodes,nq_int,nsigma)
        real(kind=dp), intent(in) :: dt
        !
        ! Internal 
        integer :: i,j,nu,ik,iq,isigma
        
        ! Update coherent phonon occupations
        forall(nu=1:nmodes, iq=1:nq_int, isigma=1:nsigma)
            coh_nuq_aux(nu,iq,isigma) = coh_nuq_aux(nu,iq,isigma) + coh_rate(nu,iq,isigma)*timestep
        end forall
        
        ! Update simulation time 
        simulation_time(1) = simulation_time(2) + dt
        
    end subroutine evolve_new

    subroutine save_observable(coh_nuq)
        
        use espresso_dynamical_matrix, only: nmodes
        use kq_points, only: nq_int
        use input_param, only: nsigma, obs_file_prefix
        use parallel_var, only: pe_id
        use coh_var, only: simulation_time
        use io_var, only : stdout
        
        implicit none

        ! input variables
        complex(kind=dp), intent(in) :: coh_nuq(nmodes, nq_int, nsigma)

        ! local variables
        integer :: isigma, nu, iq
        character(len=256) :: filename
        integer :: unit

        if (pe_id .eq. 1) then
            write(stdout,*) ' Saving phonon coherence at time ', simulation_time(2)

            ! Loop over all points and write to one file per point
            do isigma = 1, nsigma
                do nu = 1, nmodes
                    do iq = 1, nq_int
                        ! Create unique filename per point
                        write(filename, '(A,"_nu",I3.3,"_iq",I4.4,"_isigma",I2.2,".dat")') &
                        & trim(obs_file_prefix), nu, iq, isigma

                        ! Open file in append mode
                        open(newunit=unit, file=filename, status='unknown', position='append', action='write')

                        ! Append line: time, Re, Im
                        write(unit,'(F12.6,2X,F20.12,2X,F20.12)') simulation_time(2), real(coh_nuq(nu, iq, isigma)), aimag(coh_nuq(nu, iq, isigma))
                        
                        ! close file
                        close(unit)
                    end do
                end do
            end do
        endif

    end subroutine save_observable

    

    function w0gauss_vec(x, n) result(res)
        !-----------------------------------------------------------------------
        !  Stepan Tsirkin: a vectorized version of the outine, gets x as an array.
        !
        !! the derivative of utility_wgauss:  an approximation to the delta function
        !!
        !! (n>=0) : derivative of the corresponding Methfessel-Paxton utility_wgauss
        !!
        !! (n=-1 ): derivative of cold smearing:
        !!              1/sqrt(pi)*exp(-(x-1/sqrt(2))**2)*(2-sqrt(2)*x)
        !!
        !! (n=-99): derivative of Fermi-Dirac function: 0.5/(1.0+cosh(x))
        !
        use w90_constants, only: dp, pi
        use io_var, only: io_error
        implicit none
        real(kind=dp), intent(in)   ::  x(:)
        real(kind=dp), allocatable  :: res(:), arg(:)

        !! output: the value of the function
        !! input: the point where to compute the function

        integer :: n
        !! input: the order of the smearing function
        !
        !    here the local variables
        !
        real(kind=dp) :: sqrtpm1

        allocate (res(size(x)))
        allocate (arg(size(x)))
        sqrtpm1 = 1.0_dp/sqrt(pi)

        if (n .eq. -99) then
          call io_error('utility_w0gauss_vec not implemented for n == 99')
        endif

        ! cold smearing  (Marzari-Vanderbilt)
        if (n .eq. -1) then
          call io_error('utility_w0gauss_vec not implemented for n == -1')
        endif

        if (n .gt. 10 .or. n .lt. 0) &
          call io_error('utility_w0gauss higher order smearing is untested and unstable')

        ! Methfessel-Paxton
        arg = min(200.0_dp, x**2)
        res = exp(-arg)*sqrtpm1
        if (n .eq. 0) return
        call io_error('utility_w0gauss_vec not implemented for n >0 ')
        return
    end function w0gauss_vec

end module coh_core

