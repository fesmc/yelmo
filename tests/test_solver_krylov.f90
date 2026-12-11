program test_solver_krylov
    ! solver_krylov: (1) results bit-identical for 1, 2, 4 and 7 OpenMP threads,
    ! (2) solution error against a known x, (3) iterations and solution close to
    ! LIS with the same options. Matrices on a 2D grid like Yelmo's:
    !   spd    : variable-coefficient diffusion + drag (SSA energy-like, SPD)
    !   negdef : the spd matrix negated, with identity rows on the border
    !            (mixed-sign diagonal, like the SSA residual formulation)
    !   nonsym : implicit upwind advection + diffusion (non-symmetric)

    use omp_lib
    use solver_krylov
    use solver_linear

    implicit none

    integer, parameter :: dp = kind(1.0d0)
    integer, parameter :: nx = 211, ny = 157            ! n = 33127, not a multiple of the chunk sizes
    integer, parameter :: nthreads(4) = [1, 2, 4, 7]

    integer,  allocatable :: ptr(:), idx(:)
    real(dp), allocatable :: val(:), b(:), xtrue(:)
    integer :: nfail

    nfail = 0

    call linear_solver_set_backend("lis")

    call build_matrix("spd",ptr,idx,val)
    call run_case("spd",    "-i cg -p jacobi -maxiter 2000 -tol 1.0e-10 -initx_zeros true")
    call run_case("spd",    "-i cg -p ssor -maxiter 2000 -tol 1.0e-10 -initx_zeros true")
    call run_case("spd",    "-i minres -p jacobi -maxiter 2000 -tol 1.0e-10 -initx_zeros true")

    call build_matrix("negdef",ptr,idx,val)
    call run_case("negdef", "-i minres -p jacobi -maxiter 2000 -tol 1.0e-10 -initx_zeros true")

    call build_matrix("nonsym",ptr,idx,val)
    call run_case("nonsym", "-i bicgstab -p jacobi -maxiter 2000 -tol 1.0e-12 -initx_zeros true")
    call run_case("nonsym", "-i bicgstab -p ssor -maxiter 2000 -tol 1.0e-12 -initx_zeros true")

    write(*,*)
    if (nfail == 0) then
        write(*,*) "test_solver_krylov: all checks passed"
    else
        write(*,*) "test_solver_krylov: FAILED checks: ", nfail
        error stop 1
    end if

contains

    subroutine run_case(name,settings)

        character(len=*), intent(IN) :: name, settings

        type(krylov_opts) :: opts
        type(krylov_info) :: info, info1
        type(linear_solver_class) :: lgs
        real(dp), allocatable :: x(:), x1(:)
        real(dp) :: err, dlis
        integer  :: n, k, nnz
        logical  :: same

        n = size(b)
        call krylov_parse_opts(opts,settings)

        write(*,"(/,a,a,a,a)") "== ", name, ": ", trim(settings)

        allocate(x(n),x1(n))
        do k = 1, size(nthreads)
            call omp_set_num_threads(nthreads(k))
            x = 0.0_dp
            call krylov_solve(info,x,ptr,idx,val,b,opts)
            if (k == 1) then
                x1 = x; info1 = info
                err = sqrt(sum((x-xtrue)**2) / sum(xtrue**2))
                write(*,"(a,i5,a,i2,a,es10.3,a,es10.3)") "  native: iter ", info%iter, "  status ", info%status, &
                                        "  resid ", info%resid, "  rel. error ", err
                ! MINRES follows lis_minres, which does not converge on these
                ! matrices (Lanczos on M^-1 A with Euclidean inner products):
                ! checked against LIS below instead
                if (opts%method /= KRY_MINRES) then
                    call check(info%status == KRY_SUCCESS, "converged")
                    call check(err < 1e-6_dp, "solution error < 1e-6")
                end if
            else
                same = all(x == x1) .and. info%iter == info1%iter .and. info%resid == info1%resid
                write(*,"(a,i2,a,l1)") "  threads ", nthreads(k), ": bit-identical to 1 thread = ", same
                call check(same, "bit-identical across threads")
            end if
        end do

        ! LIS with the same options (1 thread)
        call omp_set_num_threads(1)
        nnz = ptr(n+1)-1
        call linear_solver_init(lgs,nx,ny,nvar=1,n_terms=5)
        lgs%a_ptr(1:n+1)   = ptr
        lgs%a_index(1:nnz) = idx(1:nnz)
        lgs%a_value(1:nnz) = val(1:nnz)
        lgs%b_value(1:n)   = b
        lgs%x_value(1:n)   = 0.0_dp
        call linear_solver_matrix_solve(lgs,settings)
        dlis = sqrt(sum((lgs%x_value(1:n)-x1)**2) / sum(x1**2))
        write(*,"(a,i5,a,i2,a,es10.3,a,es10.3)") "  LIS:    iter ", lgs%lin_iter, "  status ", lgs%status, &
                                        "  resid ", lgs%L2_rel_norm, "  |x_lis - x|/|x| ", dlis
        if (opts%method == KRY_MINRES) then
            call check(lgs%status == info1%status, "same status as LIS")
            call check(dlis < 1e-8_dp, "solution within 1e-8 of LIS")
        else
            call check(lgs%status == LGS_SUCCESS, "LIS converged")
        end if
        ! SSOR: LIS on 1 thread sweeps the whole matrix, native uses fixed blocks
        if (opts%precon /= KRY_PREC_SSOR) &
            call check(abs(lgs%lin_iter - info1%iter) <= max(2, info1%iter/20), "iterations within 5% of LIS")

    end subroutine run_case

    subroutine build_matrix(kind,ptr,idx,val)
        ! 5-point stencil on nx x ny, row n = (j-1)*nx + i; b = A xtrue

        character(len=*),      intent(IN)  :: kind
        integer,  allocatable, intent(OUT) :: ptr(:), idx(:)
        real(dp), allocatable, intent(OUT) :: val(:)

        integer  :: i, j, n, r, k, c, nn
        real(dp) :: kx(0:nx,ny), ky(nx,0:ny), beta(nx,ny), ux(nx,ny), uy(nx,ny)
        real(dp) :: d, x, y
        logical  :: border

        n = nx*ny
        if (allocated(b)) deallocate(b, xtrue)
        allocate(ptr(n+1), idx(5*n), val(5*n), b(n), xtrue(n))

        ! Smooth, strongly varying coefficients (viscosity-like over 3 orders)
        do j = 1, ny
            do i = 0, nx
                x = real(i,dp)/nx; y = real(j,dp)/ny
                kx(i,j) = 10.0_dp**(1.5_dp*sin(6.0_dp*x)*cos(4.0_dp*y))
            end do
        end do
        do j = 0, ny
            do i = 1, nx
                x = real(i,dp)/nx; y = real(j,dp)/ny
                ky(i,j) = 10.0_dp**(1.5_dp*cos(5.0_dp*x)*sin(3.0_dp*y))
            end do
        end do
        do j = 1, ny
            do i = 1, nx
                x = real(i,dp)/nx; y = real(j,dp)/ny
                beta(i,j) = 1e-3_dp + 0.5_dp*(1.0_dp + tanh(10.0_dp*(x - 0.5_dp)))
                ux(i,j)   = 20.0_dp*cos(3.0_dp*y)
                uy(i,j)   = 15.0_dp*sin(2.0_dp*x)
                xtrue((j-1)*nx+i) = sin(7.0_dp*x)*cos(5.0_dp*y) + 0.3_dp*x
            end do
        end do

        k = 0
        ptr(1) = 1
        do j = 1, ny
            do i = 1, nx
                r = (j-1)*nx + i
                border = (i == 1 .or. i == nx .or. j == 1 .or. j == ny)

                if (kind == "negdef" .and. border) then
                    k = k+1; idx(k) = r; val(k) = 1.0_dp
                    ptr(r+1) = k+1
                    cycle
                end if

                ! Diffusion (Dirichlet zero outside), + drag
                d = beta(i,j)
                if (j > 1)  then; k = k+1; idx(k) = r-nx; val(k) = -ky(i,j-1); end if
                if (i > 1)  then; k = k+1; idx(k) = r-1;  val(k) = -kx(i-1,j); end if
                k = k+1; idx(k) = r; c = k
                if (i < nx) then; k = k+1; idx(k) = r+1;  val(k) = -kx(i,j);   end if
                if (j < ny) then; k = k+1; idx(k) = r+nx; val(k) = -ky(i,j);   end if
                d = d + kx(i-1,j) + kx(i,j) + ky(i,j-1) + ky(i,j)
                val(c) = d

                if (kind == "nonsym") then
                    ! + upwind advection u.grad
                    do nn = ptr(r), k
                        if (idx(nn) == r-1  .and. ux(i,j) > 0.0_dp) val(nn) = val(nn) - ux(i,j)
                        if (idx(nn) == r+1  .and. ux(i,j) < 0.0_dp) val(nn) = val(nn) + ux(i,j)
                        if (idx(nn) == r-nx .and. uy(i,j) > 0.0_dp) val(nn) = val(nn) - uy(i,j)
                        if (idx(nn) == r+nx .and. uy(i,j) < 0.0_dp) val(nn) = val(nn) + uy(i,j)
                    end do
                    val(c) = val(c) + abs(ux(i,j)) + abs(uy(i,j))
                end if

                if (kind == "negdef") then
                    ! Interior rows negated; they keep their couplings to the
                    ! identity border rows (not symmetric there, as in the SSA
                    ! residual matrix)
                    do nn = ptr(r), k
                        val(nn) = -val(nn)
                    end do
                end if

                ptr(r+1) = k+1
            end do
        end do

        ! b = A xtrue
        do r = 1, n
            b(r) = 0.0_dp
            do k = ptr(r), ptr(r+1)-1
                b(r) = b(r) + val(k)*xtrue(idx(k))
            end do
        end do

    end subroutine build_matrix

    subroutine check(ok,msg)
        logical,          intent(IN) :: ok
        character(len=*), intent(IN) :: msg
        if (.not. ok) then
            nfail = nfail + 1
            write(*,*) "  FAIL: ", msg
        end if
    end subroutine check

end program test_solver_krylov
