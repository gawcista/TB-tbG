module ioutils
    use mpi_f08, only: MPI_Wtime
    use utils
    implicit none
    
contains
    subroutine readPOSCAR(filename,lattice)
        use constants, only:prec
        use types, only: crystal
        character(len=64), intent(in):: filename
        type(crystal), intent(out):: lattice

        integer :: i,nelements
        character(len=64) :: temp_line
        character(len=1) :: tag
        real(prec) :: temp_position(3)
        real(8) :: t_start,t_end
        integer :: unit=100

        if (timer_cpu) then
            write(*, '(A,1X,A,1X,A,1X)', advance='no') "[IO] Reading POSCAR file: ", trim(filename), "..."
            t_start = MPI_Wtime()
        end if

        open(unit, file=filename, status='old', action='read')
            read(unit, '(A)') lattice%title
            read(unit, *) lattice%frac
            do i = 1, 3
                read(unit, *) lattice%basis(i,:)
            end do
            lattice%basis = lattice%frac * lattice%basis
            call get_reciprocal_basis(lattice%basis, lattice%basis_rec)
            read(unit, '(A)') temp_line ! read elements line
            nelements = count_words(temp_line)
            allocate(lattice%elements(nelements))
            allocate(lattice%natoms(nelements))
            read(temp_line, *) lattice%elements
            read(unit, *) lattice%natoms
            lattice%nions = sum(lattice%natoms)

            allocate(lattice%atom(lattice%nions))
            read(unit, '(A)') temp_line ! read selective dynamics or coordinate type
            tag = adjustl(temp_line)
            if (tag(1:1)=='S') then
                lattice%selective_dynamics = .true.
                read(unit, '(A)') temp_line
                tag = trim(adjustl(temp_line))
            else 
                lattice%selective_dynamics = .false.
            end if
            lattice%tag = tag(1:1)           
            do i = 1, lattice%nions
                if (lattice%selective_dynamics) then
                    read(unit,*) temp_position,lattice%atom(i)%dynamics
                else
                    read(unit,*) temp_position
                end if
                select case(lattice%tag)
                    case('D')
                        lattice%atom(i)%position_frac = temp_position
                        lattice%atom(i)%position_cart = r2cart_base(lattice%basis,temp_position)
                    case('C')
                        lattice%atom(i)%position_cart = temp_position
                        lattice%atom(i)%position_frac = r2frac_base(lattice%basis,temp_position)
                end select
            end do
        close(unit)
        
        if (timer_cpu) then
            t_end = MPI_Wtime()
            write(*, '(A,1X,F8.3)') "Done! Time elapsed (s): ", t_end - t_start
        end if

    end subroutine readPOSCAR

    subroutine parseCrystal(lattice)
        use types, only: crystal,nbands,band_select
        use constants, only: position_cart,position_frac,nions,basis,basis_rec
        type(crystal), intent(in) :: lattice
        integer :: i

        nions = lattice%nions
        basis = lattice%basis
        if (.not. band_select) then
            iband(1) = 1
            iband(2) = nions
        end if
        nbands = iband(2) - iband(1) + 1
        basis_rec = lattice%basis_rec
        allocate(position_frac(nions,3))
        allocate(position_cart(nions,3))
        do i = 1,nions
            position_frac(i,:) = lattice%atom(i)%position_frac
            position_cart(i,:) = lattice%atom(i)%position_cart
        end do

    end subroutine parseCrystal

    subroutine parsePOSCAR(filename)
        use types, only: crystal
        character(len=64), intent(in) :: filename
        type(crystal) :: lattice

        call readPOSCAR(filename,lattice)
        call parseCrystal(lattice)

    end subroutine parsePOSCAR

    subroutine readKPOINTS(filename,klist_frac,kmode)
        use constants, only:prec,f_kpoint
        type :: node
            real(prec) :: data(3)
            type(node), pointer :: next => null()
        end type node
        character(len=64), optional, intent(in):: filename
        real(prec), allocatable,optional, intent(out) :: klist_frac(:,:)
        character(len=1), optional, intent(out) :: kmode ! M: uniform mesh, L: line mode, E: explicit list
        character(len=1) :: kmode_local
        character(len=64) :: fin,mode,tag
        character(len=128) :: line
        integer :: i,io,unit,nk(3),nkpts
        type(node), pointer :: head, current
        real(prec) :: values(3)

        unit = 102

        if (present(filename)) then
            fin = filename
        else 
            fin = f_kpoint
        end if

        nkpts = 0
        open(unit, file=fin, status='old', action='read')
            read(unit, '(A)') line
            read(unit, *) nk(1)
            if (nk(1) == 0) then
                ! determine k-mesh automatically
                kmode_local = 'M'
                read(unit, '(A)') mode
                read(unit, *) nk
                if (mode(1:1)=='G' .or. mode(1:1)=='g') then
                    call generate_mesh_gamma(nk,klist_frac)
                else if (mode(1:1)=='M' .or. mode(1:1)=='m') then
                    call generate_mesh_mp(nk,klist_frac)
                end if
            else 
                read(unit, '(A)') mode
                mode = adjustl(mode)
                if (mode(1:1)=='L' .or. mode(1:1)=='l') then
                    kmode_local = 'L'
                    nk_path = nk(1)
                    read(unit, '(A)') tag
                    nullify(head)
                    do
                        read(unit, '(A)', iostat=io) line
                        if (io /= 0) exit
                        if (len_trim(line)==0) cycle ! skip empty lines
                        read(line,*) values
                        allocate(current)
                        current%data = values
                        current%next => head
                        head => current
                        nkpts = nkpts + 1
                        
                    end do
                else
                    ! explicit list of nk(1) k-points; a fourth column (weight) is ignored
                    kmode_local = 'E'
                    allocate(klist_frac(nk(1), 3))
                    i = 0
                    do while (i < nk(1))
                        read(unit, '(A)', iostat=io) line
                        if (io /= 0) error stop "[IO] KPOINTS file lists fewer k-points than declared"
                        if (len_trim(line)==0) cycle
                        i = i + 1
                        read(line,*) klist_frac(i,:)
                        if (scan(mode(1:1),'CcKk') > 0) klist_frac(i,:) = k2frac(klist_frac(i,:))
                    end do
                end if
            end if 
        close(unit)

        if (nkpts>0) then
            allocate(klist_frac(nkpts, 3))
            current => head
            do i = nkpts, 1, -1
                klist_frac(i, :) = current%data
                current => current%next
                
            end do
            do while (associated(head))
                current => head
                head => head%next
                deallocate(current)
            end do
        end if

        if (present(kmode)) kmode = kmode_local

    end subroutine readKPOINTS

    subroutine readWannier(seedname)
        character(len=64), optional, intent(in):: seedname
        character(len=64) :: fin
        integer :: unit
        
        unit = 103
        if (present(seedname)) then
            fin = seedname
        else 
            fin = f_wannier
        end if



    end subroutine readWannier


    subroutine writeBand(x_list,eig,style,istart,iend)
        use constants, only:prec,f_eig,nbands
        real(prec), intent(in) :: x_list(:),eig(:,:)
        character(len=3), intent(in), optional :: style
        integer, intent(in), optional :: istart,iend
        character(len=3) :: dstyle = 'gnu'
        integer :: unit, i, j, nkpoints, ib_start, ib_end
        real(8) :: t_start,t_end
        
        t_start = MPI_Wtime()

        unit = 200
        nkpoints = size(x_list,1)

        if (present(style)) then
            dstyle = style
        end if
        if (present(istart)) then
            ib_start = istart
        else
            ib_start = 1
        end if
        if (present(iend)) then
            ib_end = iend
        else
            ib_end = nbands
        end if
        write(*,'(A,I4,A,I4,1X,A,1X,I5,1X,A,1X,A,1X)') "[IO] Writing band ",ib_start,"-",ib_end,"on",nkpoints,"k-points to",f_eig
        open(unit, file=f_eig, status='replace', action='write')
            if (dstyle == 'gnu') then
                write(*,'(A,1X)', advance='no') "[IO] Output style: gnuplot"
                do i = ib_start,ib_end
                    do j = 1, nkpoints
                        write(unit,'(F12.8,1X,F20.15)') x_list(j), eig(i,j)
                    end do
                    write(unit,*) ! blank line between bands
                end do
            end if
        close(unit)

        t_end = MPI_Wtime()
        write(*, '(A,1X,F8.3)') "[IO] Done! Time elapsed (s): ", t_end - t_start
    end subroutine writeBand

    subroutine writeLabels(labels, lable_positions,filename)
        character(len=3), intent(in), allocatable :: labels(:)
        real(prec), intent(in), allocatable:: lable_positions(:)
        character(len=64), intent(in), optional :: filename
        character(len=64) :: fout = 'tb_labels.dat'
        integer :: unit,i,n

        unit=300
        n = size(labels,1)
        if (present(filename)) fout = filename
        open(unit, file=fout, status='replace', action='write')
            do i = 1,n
                write(unit,"(A,1X,F12.8)") labels(i),lable_positions(i)
            end do
            
        close(unit)
    end subroutine writeLabels

    subroutine writeEELS(q_list_cart,omega,eloss,chi0,filename)
        ! chi0 is independent of epsilon_r: loss = -Im[1/(1 - e^2/(2 eps0 eps_r q) * chi0)]
        use constants, only: nomega,temperature,delta,efermi,f_eels,epsilon_r
        real(prec), intent(in) :: q_list_cart(:,:),omega(:),eloss(:,:)
        complex(prec), intent(in) :: chi0(:,:)
        character(len=64), intent(in), optional :: filename
        character(len=64) :: fout
        integer :: unit,iomega,iq,nqpts

        unit = 400
        nqpts = size(q_list_cart,1)
        if (present(filename)) then
            fout = filename
        else
            fout = f_eels
        end if
        write(*,"(A,1X,A)") "[IO] Wrinting EELS data to file:",trim(fout)
        
        open(unit, file=fout, status='replace', action='write')
            write(unit,"(A,F8.4,A,F8.4,A,F8.4,A,F8.4)") "# T=",temperature,"; delta=",delta*1000," meV; E-fermi=",efermi, &
                " eV; eps_r=",epsilon_r
            write(unit,"(A)") "# qx qy qz (1/A), omega (eV), loss function, Re chi0, Im chi0 (1/(eV A^2))"
            do iq = 1,nqpts
                do iomega = 1,nomega
                    write(unit,'(5F12.8,2ES18.9E3)') q_list_cart(iq,:),omega(iomega),eloss(iomega,iq),chi0(iomega,iq)
                end do
                write(unit,*)
            end do
        close(unit)

    end subroutine writeEELS

    subroutine writeEELSmatrix(q_list_cart, IPF_total, matrix_contrib, dS, filename)
        use constants, only: prec, nbands, f_matrix, iband, nomega, omegalist
        use eels, only: V_q
        real(prec), intent(in) :: q_list_cart(:,:)
        complex(prec), intent(in) :: IPF_total(:,:)  ! (nomega, nqpts)
        complex(prec), intent(in) :: matrix_contrib(:,:,:,:)  ! (nbands, nbands, nomega, nqpts)
        real(prec), intent(in) :: dS
        character(len=*), intent(in), optional :: filename
        character(len=64) :: fout
        integer :: iq, iomega, i_glob, j_glob, unit, nqpts
        integer :: i_local, j_local
        complex(prec) :: Vq, f_pi_ij, epsilon_ij, IPF_ij
        complex(prec) :: epsilon_total, IPF_total_value
        real(prec) :: q_vec(3), omega_val
        integer :: ib_start
        
        ib_start = iband(1)
        
        nqpts = size(q_list_cart, 1)
        
        if (present(filename)) then
            fout = filename
        else
            fout = f_matrix
        end if
        
        unit = 500
        open(unit, file=fout, status='replace', action='write')
        
        do iq = 1, nqpts
            q_vec = q_list_cart(iq, :)
            Vq = V_q(q_vec)
            do iomega = 1, nomega
                omega_val = omegalist(iomega)
                ! Calculate total IPF for this (q, omega)
                epsilon_total = 1.0_prec - Vq * IPF_total(iomega, iq)
                IPF_total_value = -aimag(1.0_prec / epsilon_total)
                
                ! Write comment line
                write(unit, '(A,3F12.8,A,F12.8,A,F12.8)') '# q = [', q_vec, '] omega = ', omega_val, &
                    ' IPF_total = ', real(IPF_total_value)
                
                ! Write each transition contribution
                do j_local = 1, nbands
                    j_glob = j_local + ib_start - 1
                    do i_local = 1, nbands
                        i_glob = i_local + ib_start - 1
                        ! Note: matrix indices are (iband_kq, iband_k) in local indexing
                        f_pi_ij = matrix_contrib(i_local, j_local, iomega, iq) * dS
                        epsilon_ij = 1.0_prec - Vq * f_pi_ij
                        IPF_ij = -aimag(1.0_prec / epsilon_ij)
                        write(unit, '(2I6,1X,F20.12)') i_glob, j_glob, real(IPF_ij)
                    end do
                end do
                
                ! Blank line between blocks
                write(unit, *)
            end do
        end do
        
        close(unit)
        write(*, '(4X,A)') '[EELS] Transition matrix contributions written to file: '//trim(fout)
        
    end subroutine writeEELSmatrix

    subroutine writeDOS(energy_grid, dos, filename)
        use constants, only: prec, sigma_dos, erange, nedos, f_dos, gaussian_cutoff
        real(prec), intent(in) :: energy_grid(:), dos(:)
        character(len=64), intent(in), optional :: filename
        character(len=64) :: fout
        integer :: unit, i, npoints
        real(8) :: t_start, t_end

        t_start = MPI_Wtime()

        npoints = size(energy_grid)
        if (npoints /= size(dos)) then
            write(*,*) "[IO] Error: energy_grid and dos arrays have different sizes"
            return
        end if

        if (present(filename)) then
            fout = filename
        else
            fout = f_dos
        end if

        write(*,"(A,1X,A)") "[IO] Writing DOS data to file:", trim(fout)

        open(unit=300, file=fout, status='replace', action='write')
            ! Write file header information
            write(300, "(A)") "# TB-tbG DOS Calculation"
            write(300, "(A, F10.6, A)") "# Sigma = ", sigma_dos, " eV"
            write(300, "(A, F10.6, A, F10.6, A)") "# Energy range: ", erange(1), " to ", erange(2), " eV"
            write(300, "(A, I8)") "# NEDOS = ", nedos
            write(300, "(A, L1)") "# Gaussian cutoff enabled: ", (gaussian_cutoff > 0.0_prec)
            if (gaussian_cutoff > 0.0_prec) then
                write(300, "(A, F10.6)") "# Gaussian cutoff factor = ", gaussian_cutoff
            end if
            write(300, "(A, L1)") "# DOS normalized (divided by Nkpts): ", dos_normalize
            write(300, "(A)") "#"
            write(300, "(A)") "# Energy(eV)   DOS"

            ! Write data
            do i = 1, npoints
                write(300, '(2ES20.10E3)') energy_grid(i), dos(i)
            end do
        close(300)

        t_end = MPI_Wtime()
        write(*, '(A,1X,F8.3,A)') "[IO] Done! Time elapsed (s): ", t_end - t_start
    end subroutine writeDOS

    subroutine writeWavef(klist_frac, eig, wavef)
        ! eigenvectors of H(k) in the atomic gauge, one block per state
        use constants, only: prec, f_wavef, iband, nions
        real(prec), intent(in) :: klist_frac(:,:), eig(:,:)
        complex(prec), intent(in) :: wavef(:,:,:)  ! (nions, nbands, nkpts)
        integer :: unit, ik, ib, i
        real(8) :: t_start, t_end

        t_start = MPI_Wtime()
        write(*,'(A,1X,A,1X)', advance='no') "[IO] Writing eigenvectors to file:", trim(f_wavef)

        unit = 600
        open(unit, file=f_wavef, status='replace', action='write')
            write(unit,'(A)') "# TB-tbG eigenvectors (atomic gauge)"
            write(unit,'(A,I0,A,I0,A,I0,1X,I0)') "# nkpts = ", size(wavef,3), "  norbitals = ", nions, &
                "  bands = ", iband(1), iband(2)
            write(unit,'(A)') "# per state: '# k <index> <k1 k2 k3 (fractional)> band <index> <energy (eV)>', " // &
                "then Re and Im of each coefficient"
            do ik = 1, size(wavef,3)
                do ib = 1, size(wavef,2)
                    write(unit,'(A,I0,3(1X,F16.12),A,I0,1X,ES23.15E3)') "# k ", ik, klist_frac(ik,:), &
                        " band ", ib+iband(1)-1, eig(ib,ik)
                    do i = 1, nions
                        write(unit,'(2ES24.15E3)') real(wavef(i,ib,ik),prec), aimag(wavef(i,ib,ik))
                    end do
                end do
            end do
        close(unit)

        t_end = MPI_Wtime()
        write(*, '(A,1X,F8.3)') "Done! Time elapsed (s): ", t_end - t_start
    end subroutine writeWavef

    subroutine writeHR()
        ! real-space Hamiltonian: the neighbor list from which H(k) is assembled
        use constants, only: prec, nions, position_frac, onsite, r_neighbor, f_hr
        use tbmodel, only: nb_ptr, nb_col, nb_dfrac, nb_t
        integer :: unit, i, j, p, n(2)

        write(*,'(A,1X,A)') "[IO] Writing real-space Hamiltonian to file:", trim(f_hr)

        unit = 700
        open(unit, file=f_hr, status='replace', action='write')
            write(unit,'(A)') "# TB-tbG real-space Hamiltonian (model tbg)"
            write(unit,'(A,I0)') "# norbitals = ", nions
            write(unit,'(A,ES23.15E3)') "# onsite (eV) = ", onsite
            write(unit,'(A,F12.6)') "# rcut (A) = ", r_neighbor
            write(unit,'(A,I0)') "# nhop = ", size(nb_t)
            write(unit,'(A)') "# each pair is listed once with i <= j; H_ji(k) = conjg(H_ij(k))"
            write(unit,'(A)') "# columns: i j n1 n2 d1 d2 d3 t(eV), with d = tau_j + n1*a1 + n2*a2 - tau_i (fractional)"
            do i = 1, nions
                do p = nb_ptr(i), nb_ptr(i+1)-1
                    j = nb_col(p)
                    n = nint(nb_dfrac(1:2,p) - (position_frac(j,1:2) - position_frac(i,1:2)))
                    write(unit,'(2I8,2I5,3F20.15,ES24.15E3)') i, j, n, nb_dfrac(:,p), nb_t(p)
                end do
            end do
        close(unit)
    end subroutine writeHR

end module ioutils
