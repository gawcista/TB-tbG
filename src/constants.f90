module constants
    implicit none
    logical, public :: timer_mpi = .true.
    logical, public :: timer_cpu = .true.
    logical, public :: timer_kcalc = .false. 
    logical, public :: timer_debug = .false.
    logical, public :: write_hr = .false.
    integer, parameter, public :: prec = SELECTED_REAL_KIND(15)
    real(prec), parameter, public :: pi = 3.14159265358979323846_prec
    real(prec), parameter, public :: k_B = 8.617333262145179e-05_prec ! Boltzmann constant in eV/K
    real(prec), parameter, public :: epsilon_0_SI = 8.8541878188e-12_prec ! 
    real(prec), public :: epsilon_r = 4.9_prec ! from PhysRevB.102.125403
    real(prec), parameter, public :: elec = 1.602176634e-19_prec
    ! hoppings
    real(prec), public :: onsite = -0.78_prec ! on-site energy (eV)
    real(prec), public :: gamma0 = 2.7_prec ! 1-st NN hopping (eV)
    real(prec), public :: gamma1 = 0.48_prec ! interlayer coupling (eV)
    ! geometric parameters (tbG)
    real(prec), parameter :: a0 = 2.4684713048999796_prec ! lattice constant (AA)
    real(prec), parameter :: a_d = a0/3_prec**0.5_prec ! C-C distance (AA)
    real(prec), public :: d0 = 3.380180130823483_prec ! layer distance (AA)
    real(prec), parameter :: l_c = 0.265_prec ! cutoff ratio (AA)
    real(prec), parameter :: r_c = a0*2.5_prec ! cutoff distance
    real(prec), public :: r_neighbor = 10.0_prec ! neighbor-list truncation radius (AA)
    ! geometric parameters (plasmon)
    real(prec) :: delta ! broadening
    real(prec) :: efermi = 0.0_prec
    real(prec) :: temperature = 300.0_prec
    ! decay constants
    real(prec), parameter :: f_decay = log(0.1_prec)/(a_d-a0)
    real(prec), parameter :: q_pi = a_d * f_decay

    ! global variants
    logical :: band_select
    logical :: kpt_select
    logical :: job_band
    logical :: write_band
    logical :: write_matrix
    logical :: write_wavef
    character(len=3) :: model_type
    character(len=64) :: f_input
    character(len=64) :: f_poscar
    character(len=64) :: f_eig
    character(len=64) :: f_kpoint
    character(len=64) :: f_wannier
    character(len=64) :: f_matrix
    character(len=64) :: f_wavef
    character(len=64) :: f_hr
    character(len=64) :: f_eels
    character(len=64) :: f_dos
    character(len=1) :: q_tag,job_type
    real(prec) :: basis(3,3), basis_rec(3,3)
    real(prec), allocatable :: position_frac(:,:), position_cart(:,:),omegalist(:),qlist(:,:)
    integer :: nk_path,eels_mode
    integer :: nions,nbands,nomega,iband(2),nedos
    real(prec) :: sigma_dos, gaussian_cutoff, erange(2)
    logical :: dos_normalize

    integer ::  rank, nproc, ncache
contains
    subroutine init_constants()
        band_select = .false.
        kpt_select = .false.
        job_band = .false.
        write_band = .false.
        write_matrix = .false.
        write_wavef = .false.
        f_input='input.in'
        f_poscar='cont.vasp'
        f_eig='tb_band.dat'
        f_kpoint='KPOINTS'
        f_matrix='tb_eels.mat'
        f_wavef='tb_wavef.dat'
        f_hr='tb_hr.dat'
        f_eels='tb_eels.dat'
        f_dos='tb_dos.dat'
        nk_path = 10
        ncache = 0
        nomega = 21
        q_tag = "D"
        delta = 1e-3_prec
        model_type = "tbg"
        f_wannier = 'wannier90'
        eels_mode = 0
        ! DOS parameters
        sigma_dos = 0.01_prec
        gaussian_cutoff = 0.0_prec
        nedos = 1001
        erange = [-1.0_prec, 1.0_prec]
        dos_normalize = .true.
        call set_omegalist(0._prec,0.1_prec)

    end subroutine init_constants

    subroutine set_omegalist(omega_i,omega_f)
        real(prec), intent(in) :: omega_i,omega_f
        integer :: i
        if (allocated(omegalist)) deallocate(omegalist)
        allocate(omegalist(nomega))
        do i=1, nomega
            omegalist(i)=omega_i+(omega_f-omega_i)*(i-1)/(nomega-1)
        end do
    end subroutine set_omegalist

    function get_label(k_frac) result(label)
        real(prec), intent(in) :: k_frac(3)
        real(prec), parameter :: tol = 1.0e-5_prec
        character(len=3) :: label

        if (all(abs(k_frac - [0.0_prec, 0.0_prec, 0.0_prec]) < tol)) then
            label = ' Γ '
        else if (all(abs(k_frac - [1.0_prec/3.0_prec, 1.0_prec/3.0_prec, 0.0_prec]) < tol)) then
            label = ' K '
        else if (all(abs(k_frac - [0.5_prec, 0.0_prec, 0.0_prec]) < tol)) then
            label = ' M '
        else
            label = ' ? '
        end if

    end function get_label 

    subroutine kpath_default(paths)
        real(prec), intent(out), allocatable :: paths(:,:,:)

        if (.not. allocated(paths)) then
            allocate(paths(3,2,3))
        end if

        paths(1,1,:) = [0.0_prec, 0.0_prec, 0.0_prec]
        paths(1,2,:) = [1.0_prec/3.0_prec, 1.0_prec/3.0_prec, 0.0_prec]
        paths(2,1,:) = [1.0_prec/3.0_prec, 1.0_prec/3.0_prec, 0.0_prec]
        paths(2,2,:) = [0.5_prec, 0.0_prec, 0.0_prec]
        paths(3,1,:) = [0.5_prec, 0.0_prec, 0.0_prec]
        paths(3,2,:) = [0.0_prec, 0.0_prec, 0.0_prec]

    end subroutine kpath_default
    
end module constants
