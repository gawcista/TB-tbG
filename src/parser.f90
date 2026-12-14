module parser
    use constants
    implicit none
contains
    function isComment(char) result(flag)
        character(len=1) :: char
        logical :: flag

        flag = .false. 
        if (char == '!') flag = .true.
        if (char == '#') flag = .true.
        if (char == '/') flag = .true.

    end function

    subroutine arg_parser()
    end subroutine

    subroutine input_parser(filename)
        use utils, only: generate_kline
        character(len=64), intent(in), optional:: filename
        character(len=64) :: fin,key,tmp
        character(len=512) :: line
        integer :: nqpts,io,unit=101
        real(8) :: omega_i,omega_f,q_start(3),q_end(3)
        
        if (present(filename)) then
            fin = filename
        else
            fin = f_input
        end if

        open(unit=unit, file=fin, status="old")
            do
                read(unit,"(A)",iostat=io) line
                if (io /= 0) exit
                if (len_trim(line) == 0) cycle
                tmp = adjustl(line)
                if (isComment(tmp(1:1))) cycle
                read(line,*,iostat=io) key
                if (.not. isComment(key(1:1))) then
                    select case (key)
                        case ('JOB')
                            read(line,*,iostat=io) tmp,job_type
                        case ('FPOSCAR')
                            read(line,*,iostat=io) tmp,f_poscar
                        case ('FEIGEN')
                            job_band = .true.
                            write_band = .true.
                            read(line,*,iostat=io) tmp,f_eig
                        case ('FKPOINTS')
                            kpt_select = .true.
                            read(line,*,iostat=io) tmp,f_kpoint
                        case ('FWANNIER')
                            model_type = 'wan'
                            read(line,*,iostat=io) tmp,f_wannier
                        case('FEMATRIX')
                            read(line,*,iostat=io) tmp,f_matrix   
                        case('FEELS')
                            read(line,*,iostat=io) tmp,f_eels
                        case('FDOS')
                            read(line,*,iostat=io) tmp,f_dos
                        case ('IBAND')
                            band_select = .true.
                            read(line,*,iostat=io) tmp,iband
                            nbands = iband(2)-iband(1)+1
                        case ('NCACHE')
                            read(line,*,iostat=io) tmp,ncache
                        case('EELSMODE') ! 0-all; 1-intraband; 2-interband
                            read(line,*,iostat=io) tmp,eels_mode   
                        case ('OMEGA')
                            read(line,*,iostat=io) tmp,nomega,omega_i,omega_f
                            call set_omegalist(omega_i,omega_f)
                        case ('NEDOS')
                            read(line,*,iostat=io) tmp,nedos
                        case ('ERANGE')
                            read(line,*,iostat=io) tmp,erange(1),erange(2)
                        case ('QPOINT')
                            read(line,*,iostat=io) tmp,nqpts,q_start,q_end
                            call generate_kline(nqpts,q_start,q_end,qlist)
                        case ('QTAG')
                            read(line,*,iostat=io) tmp,q_tag
                        case ('EFERMI')
                            read(line,*,iostat=io) tmp,efermi
                        case ('TEMPERATURE')
                            read(line,*,iostat=io) tmp,temperature
                        case ('DELTA')
                            read(line,*,iostat=io) tmp,delta
                        case ('SIGMA')
                            read(line,*,iostat=io) tmp,sigma_dos
                        case ('GAUSSIAN_CUTOFF')
                            read(line,*,iostat=io) tmp,gaussian_cutoff
                        case ('DOS_NORMALIZE')
                            read(line,*,iostat=io) tmp,dos_normalize
                        case('TMPI')
                            read(line,*,iostat=io) tmp,timer_mpi
                        case('TDEBUG')
                            read(line,*,iostat=io) tmp,timer_debug
                        case('MODEL')
                            read(line,*,iostat=io) tmp,model_type
                        case('WRITEM')
                            read(line,*,iostat=io) tmp,write_matrix      
                        case('WRITEW')
                            read(line,*,iostat=io) tmp,write_wavef
                        case('FWAVEF')
                            read(line,*,iostat=io) tmp,f_wavef
                        case('WRITEH')
                            read(line,*,iostat=io) tmp,write_hr
                        case('FHR')
                            read(line,*,iostat=io) tmp,f_hr
                        case('TB_EPSILON')
                            read(line,*,iostat=io) tmp,epsilon_r
                        case('TB_ONSITE')
                            read(line,*,iostat=io) tmp,onsite
                        case('TB_GAMMA0')
                            read(line,*,iostat=io) tmp,gamma0
                        case('TB_GAMMA1')
                            read(line,*,iostat=io) tmp,gamma1
                        case('TB_D0')
                            read(line,*,iostat=io) tmp,d0
                        case('TB_RCUT')
                            read(line,*,iostat=io) tmp,r_neighbor
                        case default
                            if (rank == 0) write(*,'(A)') "[Input] Warning: unknown keyword ignored: "//trim(key)
                    end select
                    if (io /= 0) then
                        if (rank == 0) write(*,'(A)') "[Input] Error: cannot parse line: "//trim(line)
                        error stop 1
                    end if
                                 
                end if
            end do

    

        close(unit)

        

    end subroutine
end module parser
