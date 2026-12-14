module tbmodel
    use constants, only: prec
    implicit none
    ! neighbor list (CSR, pairs i<=j): hopping t and fractional displacement r_j - r_i + R
    integer, allocatable :: nb_ptr(:), nb_col(:)
    real(prec), allocatable :: nb_dfrac(:,:), nb_t(:)
    
contains
    function f_cutoff(r) result(F_c)
        ! returns the smooth cutoff function
        use constants, only: prec,r_c,l_c
        real(prec), intent(in) :: r
        real(prec) :: F_c
        
        F_c = 1.0_prec/(1.0_prec + exp((r-r_c)/l_c))

    end function f_cutoff

    function tbg_hopping(r_cart) result(t)
        use constants, only: prec, gamma0,gamma1,q_pi,d0,a_d,f_decay
        real(prec), intent(in) :: r_cart(3)
        real(prec) :: t,V_pi,V_sigma,F_c,n,r,q_sigma

        r = NORM2(r_cart)
        n = r_cart(3)/r
        F_c = f_cutoff(r)
        q_sigma = d0 * f_decay
        V_pi = -gamma0*exp(q_pi*(1.0_prec-r/a_d))*F_c
        V_sigma = gamma1*exp(q_sigma*(1.0_prec-r/d0))*F_c
        t = n**2*V_sigma + (1.0_prec-n**2)*V_pi
        
    end function tbg_hopping

    subroutine build_neighbor_list()
        ! collect all pairs (including periodic images in a1,a2) within r_neighbor
        use constants, only: prec,pi,nions,position_frac,basis_rec,r_neighbor,rank
        use utils, only: r_reduced,r2cart
        integer :: i,j,n1,n2,ipass,p,nself,lo(2),hi(2)
        real(prec) :: d_min(3),d_frac(3),r_cart(3),fmax(2)

        if (r_neighbor <= 0.0_prec) error stop "[Model] TB_RCUT must be positive"
        ! |fractional component| of any vector shorter than r_neighbor
        fmax(1) = r_neighbor*norm2(basis_rec(1,:))/(2.0_prec*pi)
        fmax(2) = r_neighbor*norm2(basis_rec(2,:))/(2.0_prec*pi)

        if (allocated(nb_ptr)) deallocate(nb_ptr,nb_col,nb_dfrac,nb_t)
        allocate(nb_ptr(nions+1))
        do ipass = 1,2 ! 1: count, 2: fill
            p = 0
            nself = 0
            do i = 1,nions
                nb_ptr(i) = p + 1
                do j = i,nions
                    d_min = r_reduced(position_frac(j,:) - position_frac(i,:))
                    lo = ceiling(-fmax - d_min(1:2))
                    hi = floor(fmax - d_min(1:2))
                    do n1 = lo(1),hi(1)
                        do n2 = lo(2),hi(2)
                            if (i==j .and. n1==0 .and. n2==0) cycle
                            d_frac = d_min + [real(n1,prec),real(n2,prec),0.0_prec]
                            r_cart = r2cart(d_frac)
                            if (norm2(r_cart) >= r_neighbor) cycle
                            p = p + 1
                            if (i==j) nself = nself + 1
                            if (ipass==2) then
                                nb_col(p) = j
                                nb_dfrac(:,p) = d_frac
                                nb_t(p) = tbg_hopping(r_cart)
                            end if
                        end do
                    end do
                end do
            end do
            nb_ptr(nions+1) = p + 1
            if (ipass==1) allocate(nb_col(p),nb_dfrac(3,p),nb_t(p))
        end do

        if (rank==0) write(*,"(4X,A,I10,1X,A,F6.2,1X,A,F6.1,A)") "[Model]",p,"hoppings within",r_neighbor, &
            "A (",real(2*p-nself,prec)/nions," neighbors per atom)"
    end subroutine build_neighbor_list

    subroutine build_H_tbg(kvec,Hk)
        use constants, only: prec,nions,onsite,pi
        real(prec), intent(in) :: kvec(3)
        complex(prec), intent(out) :: Hk(:,:)
        integer :: i,j,p
        real(prec) :: phase
        complex(prec) :: HR

        Hk = (0.0_prec, 0.0_prec)
        do i = 1,nions
            Hk(i,i) = onsite
            do p = nb_ptr(i),nb_ptr(i+1)-1
                j = nb_col(p)
                phase = 2.0_prec * pi * dot_product(kvec, nb_dfrac(:,p))
                HR = nb_t(p) * exp(cmplx(0.0_prec, phase, prec))
                if (i==j) then
                    Hk(i,i) = Hk(i,i) + real(HR,prec) ! images +R and -R are both listed
                else
                    Hk(i,j) = Hk(i,j) + HR
                    Hk(j,i) = Hk(j,i) + conjg(HR)
                end if
            end do
        end do
    end subroutine build_H_tbg

    subroutine build_H(kvec,Hk)
        use constants, only: prec,model_type
        real(prec), intent(in) :: kvec(3)
        complex(prec), intent(out) :: Hk(:,:)

        select case (model_type)
            case('tbg')
                call build_H_tbg(kvec,Hk)
            case default
                error stop "[Model] MODEL is not implemented (only 'tbg' is available)"
        end select
    end subroutine build_H

    subroutine generate_kpath(paths,nk,k_list_frac,k_list_cart,x_list,labels,lable_positions)  
        use utils, only:k2cart,get_label
        use constants, only: prec
        real(prec), intent(in) :: paths(:,:,:)
        integer, intent(in) :: nk
        real(prec), allocatable, intent(out) :: k_list_frac(:,:),k_list_cart(:,:),x_list(:)
        character(len=3), allocatable, intent(out) :: labels(:)
        real(prec), allocatable, intent(out) :: lable_positions(:)
        integer :: npaths,i,j,nkpts
        real(prec) :: cumulative_distance,k_frac(3),k_cart(3)

        write(*,"(A,1X)", advance='no') "[Main] Generating k-point path ..."

        cumulative_distance = 0.0_prec
        npaths = size(paths,1)
        if ( .not. allocated(k_list_frac) ) then
            allocate(k_list_frac(nk*npaths+1,3))
        end if
        if ( .not. allocated(k_list_cart) ) then
            allocate(k_list_cart(nk*npaths+1,3))    
        end if
        allocate(x_list(nk*npaths+1))
        allocate(labels(npaths+1))
        allocate(lable_positions(npaths+1))
        k_list_frac(1,:) = paths(1,1,:)
        k_list_cart(1,:) = k2cart(k_list_frac(1,:))
        x_list(1) = 0.0_prec
        labels(1) = get_label(paths(1,1,:))
        lable_positions(1) = 0.0_prec
        do i = 1,npaths
            do j = 1,nk
                k_frac = paths(i,1,:) + &
                    (real(j,prec)/real(nk,prec)) * (paths(i,2,:) - paths(i,1,:))
                k_cart = k2cart( k_frac)
                k_list_frac((i-1)*nk + j + 1, :) = k_frac
                k_list_cart((i-1)*nk + j + 1, :) = k_cart
                cumulative_distance = cumulative_distance + &
                    norm2(k_cart - k_list_cart((i-1)*nk + j, :))
                x_list((i-1)*nk + j + 1) = cumulative_distance
            end do
            labels(i+1) = get_label(paths(i,2,:))
            lable_positions(i+1) = cumulative_distance
        end do 
        nkpts = size(k_list_frac,1)
        write(*,"(I4,1X,A)") nkpts,"k-points generated."
    
    end subroutine generate_kpath
    
    
end module tbmodel
