Module coh_var
    use w90_constants, only :DP
    implicit none

    ! number of electronic bands and spin degeneracy factor
    integer :: nbnd_dyn, spin_factor, spin_factor_photo
    ! k plus q indices
    integer, allocatable          :: kplusq(:,:)
    ! maybe a cutoff CHECK
    real(kind = dp) :: max_omega, max_omega_photo
    !
    COMPLEX(kind=dp), ALLOCATABLE :: zz_interp_photo(:,:,:),dyn_interp_photo(:,:,:)
    ! Coefficients for RKDP54 method
    real(KIND=DP), allocatable    :: a(:,:),b(:,:),c(:)
    ! Electron and phonon occupation numbers, indices n/nu,k/q,sigma 
    real(kind=dp), allocatable    :: f_nk(:,:,:), f_nk_photo(:,:,:), n_nuq(:,:,:)
    real(kind=dp), allocatable    :: f_nkpq(:,:,:,:), f_nkpq_photo(:,:,:,:)
    real(kind=dp), allocatable    :: f_nk_eq(:,:,:),n_nuq_eq(:,:,:)
    ! Electron bare and dressed eigenvalues and linewidths (eV)
    real(kind=dp), allocatable    :: eig_ks(:,:), eig_ks_kpq(:,:,:)
    ! Phonon dressed eigenvalues and frequencies (eV)
    real(kind=dp), allocatable    :: omega_bo(:,:), omega_bo_photo(:,:), omega_dress(:,:,:), logder_omega_dress(:,:,:)
    ! Modulus of e-ph coupling coefficients, order of the indices of g: n,m,k,q,nu
    real(kind=dp), allocatable    :: g_nm_kq_nu(:,:,:,:,:) 
    ! Phonon coherences, indices nu, q, sigma
    complex(kind=dp), allocatable :: coh_nuq(:,:,:)
    ! Dynamics time variable: current dynamics step and current simulation time
    integer, dimension(2)         :: nsteps
    real(kind=dp), dimension(3)   :: simulation_time

    contains

    subroutine coh_var_init()

        use input_param, only : nsigma
        implicit none

        ! Initialization
        a = 0.0_DP; b = 0.0_DP; c = 0.0_DP
        ! b vectors
        b(1,1) = 35.0_DP / 384.0_DP; b(1,2) = 0.0_DP; b(1,3) = 500.0_DP / 1113.0_DP
        b(1,4) = 125.0_DP / 192.0_DP; b(1,5) = -2187.0_DP / 6784.0_DP; b(1,6) = 11.0_DP / 84.0_DP
        b(2,1) = 5179.0_DP / 57600.0_DP; b(2,2) = 0.0_DP; b(2,3) = 7571.0_DP / 16695.0_DP
        b(2,4) = 393.0_DP / 640.0_DP; b(2,5) = -92097.0_DP / 339200.0_DP
        b(2,6) = 187.0_DP / 2100.0_DP; b(2,7) = 1.0_DP / 40.0_DP
        ! c vector
        c(1) = 1.0_DP / 5.0_DP; c(2) = 3.0_DP / 10.0_DP; c(3) = 4.0_DP / 5.0_DP
        c(4) = 8.0_DP / 9.0_DP; c(5) = 1.0_DP; c(6) = 1.0_DP
        ! ! a matrix
         a(1,1) = 1.0_DP / 5.0_DP 
         a(2,1) = 3.0_DP / 40.0_DP;  a(2,2) = 9.0_DP / 40.0_DP 
         a(3,1) = 44.0_DP / 45.0_DP; a(3,2) = -56.0_DP / 15.0_DP; a(3,3) = 32.0_DP/9.0_DP 
         a(4,1) = 19372.0_DP / 6561.0_DP; a(4,2) = -25360.0_DP / 2187.0_DP 
         a(4,3) = 64448.0_DP / 6561.0_DP; a(4,4) = -212.0_DP / 729.0_DP 
         a(5,1) = 9017.0_DP / 3168.0_DP;  a(5,2) = -355.0_DP / 33.0_DP 
         a(5,3) = 46732.0_DP / 5247.0_DP; a(5,4) = 49.0_DP / 176.0_DP 
         a(5,5) = -5103.0_DP / 18656.0_DP 
         a(6,1) = 35.0_DP / 384.0_DP; a(6,2) = 0.0_DP; a(6,3) = 500.0_DP / 1113.0_DP 
         a(6,4) = 125.0_DP / 192.0_DP; a(6,5) = -2187.0_DP / 6784.0_DP; a(6,6) = 11.0_DP / 84.0_DP
        ! ! a matrix alternative
        ! a(1,1) = 1.0_DP / 5.0_DP / c(1)
        ! a(2,1) = 3.0_DP / 40.0_DP / c(2) ;  a(2,2) = 9.0_DP / 40.0_DP / c(2)
        ! a(3,1) = 44.0_DP / 45.0_DP / c(3); a(3,2) = -56.0_DP / 15.0_DP / c(3); a(3,3) = 32.0_DP/9.0_DP / c(3)
        ! a(4,1) = 19372.0_DP / 6561.0_DP / c(4); a(4,2) = -25360.0_DP / 2187.0_DP / c(4)
        ! a(4,3) = 64448.0_DP / 6561.0_DP / c(4); a(4,4) = -212.0_DP / 729.0_DP / c(4)
        ! a(5,1) = 9017.0_DP / 3168.0_DP / c(5);  a(5,2) = -355.0_DP / 33.0_DP / c(5)
        ! a(5,3) = 46732.0_DP / 5247.0_DP / c(5); a(5,4) = 49.0_DP / 176.0_DP / c(5)
        ! a(5,5) = -5103.0_DP / 18656.0_DP / c(5)
        ! a(6,1) = 35.0_DP / 384.0_DP / c(6); a(6,2) = 0.0_DP; a(6,3) = 500.0_DP / 1113.0_DP / c(6)
        ! a(6,4) = 125.0_DP / 192.0_DP / c(6); a(6,5) = -2187.0_DP / 6784.0_DP / c(6); a(6,6) = 11.0_DP / 84.0_DP / c(6)
        ! nsteps and simulation time
        nsteps(1) = 0
        nsteps(2) = 0
        simulation_time(1) = 0.0_dp
        simulation_time(2) = 0.0_dp
        simulation_time(3) = 0.0_dp

    end subroutine coh_var_init

    subroutine coh_var_allocate()

        use w90_constants, only : dp
        use input_param, only : nsigma,read_modes,Fourier_interp_dyn,wan_start,&
        wan_end
        use computing_var, only : dyn_interp,zz_interp
        use espresso_dynamical_matrix, only : nmodes
        use photo_dynamical_matrix, only : nmodes_photo
        use wannier_window, only :  num_wann
        use kq_points, only : nq_int,nk_int
        use parallel_var, only :  pe_id,nproc
        use w90_comms, only: comms_array_split
        !
        implicit none 
        integer :: counts(nproc),displs(nproc)
        ! Use all wannier functions if not specified
        if(wan_end.eq.0) wan_end = num_wann
        ! Initialize number of band used in the dynamics
        nbnd_dyn = wan_end-wan_start+1
        ! Allocate dynamical matrix if interpolation is needed 
        if(.not.read_modes.or.Fourier_interp_dyn) then 
            allocate(dyn_interp(nmodes,nmodes,nq_int))
            allocate(dyn_interp_photo(nmodes_photo,nmodes_photo,nq_int))
        endif
        allocate(zz_interp(nmodes,nmodes,nq_int))
        allocate(zz_interp_photo(nmodes_photo,nmodes_photo,nq_int))
        ! Allocate electronic and phononic eigenvectors, occupations and polarization
        allocate(eig_ks(num_wann,nk_int))
        allocate(eig_ks_kpq(num_wann,nk_int,nq_int))
        allocate(omega_bo(nmodes,nq_int),omega_bo_photo(nmodes_photo,nq_int),omega_dress(nmodes,nq_int,nsigma), logder_omega_dress(nmodes,nq_int,nsigma))
        ! All the variables are stored in chuncks over q points
        call comms_array_split(nk_int,counts,displs)
        allocate(f_nk(nbnd_dyn,counts(pe_id),nsigma), f_nk_photo(nbnd_dyn,counts(pe_id),nsigma), n_nuq(nmodes,nq_int,nsigma))
        allocate(f_nkpq(nbnd_dyn,counts(pe_id),nq_int,nsigma), f_nkpq_photo(nbnd_dyn,counts(pe_id),nq_int,nsigma))
        allocate(f_nk_eq(nbnd_dyn,nk_int,nsigma),n_nuq_eq(nmodes,nq_int,nsigma))
        allocate(coh_nuq(nmodes,nq_int,nsigma))

        allocate(kplusq(counts(pe_id),nq_int))
        ! Allocate matrix elements 
        allocate(g_nm_kq_nu(nbnd_dyn,nbnd_dyn,counts(pe_id), nq_int,nmodes))
        ! Allocation for RKDP54
        allocate(a(6,6),b(2,7),c(6))
        !
    end subroutine coh_var_allocate
    
end Module coh_var
  