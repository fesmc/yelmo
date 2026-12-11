module solver_krylov
    ! Krylov solvers for sparse linear systems Ax=b in CSR storage, with
    ! results that do not depend on the number of OpenMP threads.
    !
    ! The algorithms follow LIS 2.1 (lis_cg, lis_minres, lis_bicgstab and the
    ! Jacobi and SSOR preconditioners), including its convergence test
    ! ||r_k||_2 <= tol*||r_0||_2 and return codes, so that a LIS option string
    ! ("-i cg -p jacobi -maxiter 100 -tol 1e-3 -initx_zeros false") gives the
    ! same method. What differs is the order of the floating-point sums:
    !
    !   - Inner products and norms sum fixed chunks of KRY_CHUNK rows, each in
    !     row order, then the chunk sums in chunk order. The partition does not
    !     depend on the threads, only on n.
    !   - SSOR is block SSOR on fixed blocks of KRY_SSOR_BLOCK rows (LIS uses
    !     one block per thread, so its preconditioner changes with the threads).
    !   - The matrix-vector product sums each row in storage order.
    !
    ! All other operations are element-wise and exact in any order.


    implicit none

    integer, parameter :: dp = kind(1.0d0)

    ! Fixed partition sizes [rows]: changing them changes results (not their
    ! independence of the thread count).
    integer, parameter :: KRY_CHUNK      = 1024
    integer, parameter :: KRY_SSOR_BLOCK = 4096

    ! Return status (same codes as LIS and solver_linear's LGS_*)
    integer, parameter :: KRY_SUCCESS   = 0
    integer, parameter :: KRY_BREAKDOWN = 2
    integer, parameter :: KRY_MAXITER   = 4

    integer, parameter :: KRY_CG       = 1
    integer, parameter :: KRY_MINRES   = 2
    integer, parameter :: KRY_BICGSTAB = 3

    integer, parameter :: KRY_PREC_NONE   = 0
    integer, parameter :: KRY_PREC_JACOBI = 1
    integer, parameter :: KRY_PREC_SSOR   = 2

    type krylov_opts
        integer  :: method      = KRY_CG        ! LIS default (-i cg)
        integer  :: precon      = KRY_PREC_NONE ! LIS default (-p none)
        integer  :: maxiter     = 1000          ! LIS default
        real(dp) :: tol         = 1.0e-12_dp    ! LIS default
        logical  :: initx_zeros = .TRUE.        ! LIS default
        real(dp) :: ssor_omega  = 1.0_dp        ! LIS default
    end type

    type krylov_info
        integer  :: iter   = 0
        integer  :: status = KRY_SUCCESS
        real(dp) :: resid  = 0.0_dp             ! Relative residual at exit (LIS convention)
        real(dp) :: time   = 0.0_dp             ! [s] Wall time of the solve
    end type

    ! CSR matrix (1-based) and the preconditioner built from it
    type kry_matrix
        integer :: n
        integer,  pointer, contiguous :: ptr(:) => null()
        integer,  pointer, contiguous :: idx(:) => null()
        real(dp), pointer, contiguous :: val(:) => null()
        integer  :: precon
        real(dp), allocatable :: wd(:)          ! Jacobi: 1/d; SSOR: 1/(omega*d)
    end type

    private
    public :: KRY_CHUNK, KRY_SSOR_BLOCK
    public :: KRY_SUCCESS, KRY_BREAKDOWN, KRY_MAXITER
    public :: KRY_CG, KRY_MINRES, KRY_BICGSTAB
    public :: KRY_PREC_NONE, KRY_PREC_JACOBI, KRY_PREC_SSOR
    public :: krylov_opts, krylov_info
    public :: krylov_parse_opts
    public :: krylov_solve
    public :: kry_dot

contains

    subroutine krylov_parse_opts(opts,settings)
        ! Read a LIS option string. Only the options the native solvers
        ! implement are accepted; any other token stops the run.

        implicit none

        type(krylov_opts), intent(OUT) :: opts
        character(len=*),  intent(IN)  :: settings

        integer :: i, ntok, ios
        character(len=64) :: tok(64)

        call split_tokens(settings,tok,ntok)

        i = 1
        do while (i <= ntok)

            if (i == ntok) call opt_error("option without a value: "//trim(tok(i)),settings)

            select case(trim(tok(i)))

                case("-i")
                    select case(trim(tok(i+1)))
                        case("cg");       opts%method = KRY_CG
                        case("minres");   opts%method = KRY_MINRES
                        case("bicgstab"); opts%method = KRY_BICGSTAB
                        case DEFAULT
                            call opt_error("solver '"//trim(tok(i+1))//"' is not implemented "// &
                                           "(native: cg, minres, bicgstab)",settings)
                    end select

                case("-p")
                    select case(trim(tok(i+1)))
                        case("none");   opts%precon = KRY_PREC_NONE
                        case("jacobi"); opts%precon = KRY_PREC_JACOBI
                        case("ssor");   opts%precon = KRY_PREC_SSOR
                        case DEFAULT
                            call opt_error("preconditioner '"//trim(tok(i+1))//"' is not implemented "// &
                                           "(native: none, jacobi, ssor)",settings)
                    end select

                case("-maxiter")
                    read(tok(i+1),*,iostat=ios) opts%maxiter
                    if (ios /= 0 .or. opts%maxiter < 1) call opt_error("bad -maxiter value",settings)

                case("-tol")
                    read(tok(i+1),*,iostat=ios) opts%tol
                    if (ios /= 0 .or. opts%tol <= 0.0_dp) call opt_error("bad -tol value",settings)

                case("-ssor_omega")
                    read(tok(i+1),*,iostat=ios) opts%ssor_omega
                    if (ios /= 0 .or. opts%ssor_omega <= 0.0_dp .or. opts%ssor_omega >= 2.0_dp) &
                        call opt_error("bad -ssor_omega value (0 < omega < 2)",settings)

                case("-initx_zeros")
                    select case(trim(tok(i+1)))
                        case("true","1");  opts%initx_zeros = .TRUE.
                        case("false","0"); opts%initx_zeros = .FALSE.
                        case DEFAULT; call opt_error("bad -initx_zeros value",settings)
                    end select

                case DEFAULT
                    call opt_error("option '"//trim(tok(i))//"' is not implemented",settings)

            end select

            i = i + 2
        end do

    end subroutine krylov_parse_opts

    subroutine krylov_solve(info,x,ptr,idx,val,b,opts)
        ! Solve Ax=b, A in CSR storage (1-based, ptr(n+1)-1 entries).
        ! x holds the initial guess (unless opts%initx_zeros) and the solution.

        implicit none

        type(krylov_info), intent(OUT)   :: info
        real(dp),          intent(INOUT) :: x(:)
        integer,  target,  intent(IN)    :: ptr(:)
        integer,  target,  intent(IN)    :: idx(:)
        real(dp), target,  intent(IN)    :: val(:)
        real(dp),          intent(IN)    :: b(:)
        type(krylov_opts), intent(IN)    :: opts

        type(kry_matrix) :: A
        integer  :: n
        integer(kind=8) :: c0, c1, crate

        call system_clock(c0,crate)

        n = size(b)
        A%n   =  n
        A%ptr => ptr(1:n+1)
        A%idx => idx(1:ptr(n+1)-1)
        A%val => val(1:ptr(n+1)-1)

        call precon_setup(A,opts)

        if (opts%initx_zeros) x(1:n) = 0.0_dp

        select case(opts%method)
            case(KRY_CG);       call solve_cg(info,A,x,b,opts)
            case(KRY_MINRES);   call solve_minres(info,A,x,b,opts)
            case(KRY_BICGSTAB); call solve_bicgstab(info,A,x,b,opts)
        end select

        call system_clock(c1)
        info%time = real(c1-c0,dp) / real(crate,dp)

    end subroutine krylov_solve

    ! ==== Solvers (LIS 2.1 algorithms) ====

    subroutine solve_cg(info,A,x,b,opts)
        ! Preconditioned conjugate gradient (lis_cg)

        implicit none

        type(krylov_info), intent(OUT)   :: info
        type(kry_matrix),  intent(IN)    :: A
        real(dp),          intent(INOUT) :: x(:)
        real(dp),          intent(IN)    :: b(:)
        type(krylov_opts), intent(IN)    :: opts

        real(dp), allocatable :: r(:), z(:), p(:), q(:)
        real(dp) :: bnrm, nrm2, rho, rho_old, beta, alpha, dot_pq
        integer  :: n, iter

        n = A%n
        allocate(r(n),z(n),p(n),q(n))

        if (initial_residual(info,A,x,b,r,bnrm,opts%tol)) return

        rho_old = 1.0_dp
        call vset(p,0.0_dp)
        nrm2 = 1.0_dp

        do iter = 1, opts%maxiter

            call psolve(A,r,z)
            rho  = kry_dot(r,z)
            beta = rho / rho_old
            call xpay(z,beta,p)                 ! p = z + beta*p
            call matvec(A,p,q)
            dot_pq = kry_dot(p,q)

            if (dot_pq == 0.0_dp) then
                call set_info(info,KRY_BREAKDOWN,iter,nrm2); return
            end if

            alpha = rho / dot_pq
            call axpy(alpha,p,x)
            call axpy(-alpha,q,r)

            nrm2 = sqrt(kry_dot(r,r)) * bnrm
            if (opts%tol >= nrm2) then
                call set_info(info,KRY_SUCCESS,iter,nrm2); return
            end if

            rho_old = rho
        end do

        call set_info(info,KRY_MAXITER,opts%maxiter+1,nrm2)

    end subroutine solve_cg

    subroutine solve_minres(info,A,x,b,opts)
        ! MINRES on the left-preconditioned system M^-1 A x = M^-1 b with the
        ! Euclidean inner product, convergence on the recurrence estimate of the
        ! preconditioned residual relative to its initial value (lis_minres).

        implicit none

        type(krylov_info), intent(OUT)   :: info
        type(kry_matrix),  intent(IN)    :: A
        real(dp),          intent(INOUT) :: x(:)
        real(dp),          intent(IN)    :: b(:)
        type(krylov_opts), intent(IN)    :: opts

        real(dp), allocatable :: v1(:), v2(:), v3(:), v4(:), w0(:), w1(:), w2(:)
        real(dp) :: nrm2, alpha, beta2, beta3, gamma1, gamma2, gamma3
        real(dp) :: delta, eta, sigma1, sigma2, sigma3, rho1, rho2, rho3
        real(dp) :: r0_euc, r_euc
        integer  :: n, iter

        n = A%n
        allocate(v1(n),v2(n),v3(n),v4(n),w0(n),w1(n),w2(n))

        ! v2 = M^-1 (b - A x)
        call matvec(A,x,v2)
        call xpay(b,-1.0_dp,v2)
        call psolve(A,v2,v3)
        call vcopy(v3,v2)

        r_euc = sqrt(kry_dot(v2,v2))

        if (r_euc == 0.0_dp) then
            ! x is the solution (LIS divides by zero here)
            call set_info(info,KRY_SUCCESS,0,0.0_dp); return
        end if

        eta    = r_euc
        beta2  = r_euc
        r0_euc = r_euc
        gamma1 = 1.0_dp; gamma2 = 1.0_dp
        sigma1 = 0.0_dp; sigma2 = 0.0_dp
        call vset(v1,0.0_dp)
        call vset(w0,0.0_dp)
        call vset(w1,0.0_dp)
        nrm2 = 1.0_dp

        do iter = 1, opts%maxiter

            ! Lanczos step
            call vscale(1.0_dp/beta2,v2)
            call matvec(A,v2,v3)
            call psolve(A,v3,v4)
            alpha = kry_dot(v2,v4)
            call axpy(-alpha,v2,v4)
            call axpy(-beta2,v1,v4)
            beta3 = sqrt(kry_dot(v4,v4))

            ! Givens rotation of the tridiagonal matrix
            delta  = gamma2*alpha - gamma1*sigma2*beta2
            rho1   = sqrt(delta*delta + beta3*beta3)
            rho2   = sigma2*alpha + gamma1*gamma2*beta2
            rho3   = sigma1*beta2
            gamma3 = delta / rho1
            sigma3 = beta3 / rho1

            call axpyz(-rho3,w0,v2,w2)          ! w2 = v2 - rho3*w0
            call axpy(-rho2,w1,w2)
            call vscale(1.0_dp/rho1,w2)
            call axpy(gamma3*eta,w2,x)

            r_euc = r_euc*abs(sigma3)
            nrm2  = r_euc / r0_euc
            if (nrm2 <= opts%tol) then
                call set_info(info,KRY_SUCCESS,iter,nrm2); return
            end if

            eta = -eta*sigma3
            call vcopy(v2,v1)
            call vcopy(v4,v2)
            call vcopy(w1,w0)
            call vcopy(w2,w1)
            beta2  = beta3
            gamma1 = gamma2; gamma2 = gamma3
            sigma1 = sigma2; sigma2 = sigma3
        end do

        call set_info(info,KRY_MAXITER,opts%maxiter+1,nrm2)

    end subroutine solve_minres

    subroutine solve_bicgstab(info,A,x,b,opts)
        ! Preconditioned BiCGSTAB, shadow residual = r0 (lis_bicgstab)

        implicit none

        type(krylov_info), intent(OUT)   :: info
        type(kry_matrix),  intent(IN)    :: A
        real(dp),          intent(INOUT) :: x(:)
        real(dp),          intent(IN)    :: b(:)
        type(krylov_opts), intent(IN)    :: opts

        real(dp), allocatable :: r(:), rtld(:), t(:), p(:), v(:), phat(:), shat(:)
        real(dp) :: bnrm, nrm2, alpha, beta, omega, rho, rho_old, tmpdot1, tmpdot2
        integer  :: n, iter

        n = A%n
        allocate(r(n),rtld(n),t(n),p(n),v(n),phat(n),shat(n))

        alpha   = 1.0_dp
        omega   = 1.0_dp
        rho_old = 1.0_dp
        call vset(p,0.0_dp)
        call vset(v,0.0_dp)
        call vset(phat,0.0_dp)
        call vset(shat,0.0_dp)

        if (initial_residual(info,A,x,b,r,bnrm,opts%tol)) return

        call vcopy(r,rtld)
        nrm2 = 1.0_dp

        do iter = 1, opts%maxiter

            rho = kry_dot(rtld,r)
            if (rho == 0.0_dp) then
                call set_info(info,KRY_BREAKDOWN,iter,nrm2); return
            end if

            if (iter == 1) then
                call vcopy(r,p)
            else
                beta = (rho/rho_old) * (alpha/omega)
                call axpy(-omega,v,p)
                call xpay(r,beta,p)             ! p = r + beta*(p - omega*v)
            end if

            call psolve(A,p,phat)
            call matvec(A,phat,v)
            tmpdot1 = kry_dot(rtld,v)
            alpha   = rho / tmpdot1

            call axpy(-alpha,v,r)               ! s = r - alpha*v (in r)

            nrm2 = sqrt(kry_dot(r,r)) * bnrm
            if (nrm2 <= opts%tol) then
                call axpy(alpha,phat,x)
                call set_info(info,KRY_SUCCESS,iter,nrm2); return
            end if

            call psolve(A,r,shat)
            call matvec(A,shat,t)
            tmpdot1 = kry_dot(t,r)
            tmpdot2 = kry_dot(t,t)
            omega   = tmpdot1 / tmpdot2

            call axpy(alpha,phat,x)
            call axpy(omega,shat,x)
            call axpy(-omega,t,r)               ! r = s - omega*t

            nrm2 = sqrt(kry_dot(r,r)) * bnrm
            if (opts%tol >= nrm2) then
                call set_info(info,KRY_SUCCESS,iter,nrm2); return
            end if

            if (omega == 0.0_dp) then
                call set_info(info,KRY_BREAKDOWN,iter,nrm2); return
            end if

            rho_old = rho
        end do

        call set_info(info,KRY_MAXITER,opts%maxiter+1,nrm2)

    end subroutine solve_bicgstab

    logical function initial_residual(info,A,x,b,r,bnrm,tol) result(done)
        ! r = b - A x and bnrm = 1/||r||_2 (lis_solver_get_initial_residual,
        ! conv_cond nrm2_r). done = .TRUE. if x already meets the tolerance.

        implicit none

        type(krylov_info), intent(OUT)   :: info
        type(kry_matrix),  intent(IN)    :: A
        real(dp),          intent(IN)    :: x(:)
        real(dp),          intent(IN)    :: b(:)
        real(dp),          intent(OUT)   :: r(:)
        real(dp),          intent(OUT)   :: bnrm
        real(dp),          intent(IN)    :: tol

        real(dp) :: nrm2

        call matvec(A,x,r)
        call xpay(b,-1.0_dp,r)                  ! r = b - A x

        nrm2 = sqrt(kry_dot(r,r))
        if (nrm2 == 0.0_dp) then
            bnrm = 1.0_dp
        else
            bnrm = 1.0_dp / nrm2
        end if
        nrm2 = nrm2*bnrm

        done = (nrm2 <= abs(tol))
        if (done) call set_info(info,KRY_SUCCESS,1,nrm2)

    end function initial_residual

    subroutine set_info(info,status,iter,resid)
        type(krylov_info), intent(INOUT) :: info
        integer,  intent(IN) :: status, iter
        real(dp), intent(IN) :: resid
        info%status = status
        info%iter   = iter
        info%resid  = resid
    end subroutine set_info

    ! ==== Preconditioners ====

    subroutine precon_setup(A,opts)

        implicit none

        type(kry_matrix),  intent(INOUT) :: A
        type(krylov_opts), intent(IN)    :: opts

        integer  :: i, k
        real(dp) :: d

        A%precon = opts%precon
        if (A%precon == KRY_PREC_NONE) return

        allocate(A%wd(A%n))

        !$omp parallel do private(i,k,d) schedule(static)
        do i = 1, A%n
            d = 0.0_dp
            do k = A%ptr(i), A%ptr(i+1)-1
                if (A%idx(k) == i) d = d + A%val(k)
            end do
            A%wd(i) = d
        end do
        !$omp end parallel do

        if (any(A%wd == 0.0_dp)) then
            write(*,*) "solver_krylov:: Error: zero diagonal entry, the "// &
                       "Jacobi/SSOR preconditioner is undefined. Rows: ", count(A%wd == 0.0_dp)
            stop "solver_krylov: zero diagonal"
        end if

        select case(A%precon)
            case(KRY_PREC_JACOBI)
                A%wd = 1.0_dp / A%wd
            case(KRY_PREC_SSOR)
                A%wd = 1.0_dp / (opts%ssor_omega*A%wd)
        end select

    end subroutine precon_setup

    subroutine psolve(A,r,z)
        ! z = M^-1 r

        implicit none

        type(kry_matrix), intent(IN)  :: A
        real(dp),         intent(IN)  :: r(:)
        real(dp),         intent(OUT) :: z(:)

        integer :: i

        select case(A%precon)

            case(KRY_PREC_NONE)
                call vcopy(r,z)

            case(KRY_PREC_JACOBI)
                !$omp parallel do private(i) schedule(static)
                do i = 1, A%n
                    z(i) = r(i)*A%wd(i)
                end do
                !$omp end parallel do

            case(KRY_PREC_SSOR)
                call ssor_block_solve(A,r,z)

        end select

    end subroutine psolve

    subroutine ssor_block_solve(A,r,z)
        ! Block SSOR, M = (D/w + L)(I + w D^-1 U) on each fixed block of
        ! KRY_SSOR_BLOCK rows, couplings to other blocks dropped (as LIS does
        ! per thread block in lis_matrix_solve_csr, LIS_MATRIX_SSOR).

        implicit none

        type(kry_matrix), intent(IN)  :: A
        real(dp),         intent(IN)  :: r(:)
        real(dp),         intent(OUT) :: z(:)

        integer  :: nblk, ib, is, ie, i, k, j
        real(dp) :: t

        nblk = (A%n + KRY_SSOR_BLOCK - 1) / KRY_SSOR_BLOCK

        !$omp parallel do private(ib,is,ie,i,k,j,t) schedule(static)
        do ib = 1, nblk
            is = (ib-1)*KRY_SSOR_BLOCK + 1
            ie = min(ib*KRY_SSOR_BLOCK,A%n)

            ! Forward sweep: (D/w + L) y = r
            do i = is, ie
                t = r(i)
                do k = A%ptr(i), A%ptr(i+1)-1
                    j = A%idx(k)
                    if (j >= is .and. j < i) t = t - A%val(k)*z(j)
                end do
                z(i) = t*A%wd(i)
            end do

            ! Backward sweep: (I + w D^-1 U) z = y
            do i = ie, is, -1
                t = 0.0_dp
                do k = A%ptr(i), A%ptr(i+1)-1
                    j = A%idx(k)
                    if (j > i .and. j <= ie) t = t + A%val(k)*z(j)
                end do
                z(i) = z(i) - t*A%wd(i)
            end do
        end do
        !$omp end parallel do

    end subroutine ssor_block_solve

    ! ==== Vector and matrix kernels ====

    function kry_dot(x,y) result(s)
        ! Inner product with a fixed summation order: chunks of KRY_CHUNK
        ! elements summed in index order, then the chunk sums in chunk order.

        implicit none

        real(dp), intent(IN) :: x(:)
        real(dp), intent(IN) :: y(:)
        real(dp) :: s

        integer  :: n, nchunk, c, i
        real(dp) :: acc
        real(dp), allocatable :: part(:)

        n      = size(x)
        nchunk = (n + KRY_CHUNK - 1) / KRY_CHUNK
        allocate(part(nchunk))

        !$omp parallel do private(c,i,acc) schedule(static)
        do c = 1, nchunk
            acc = 0.0_dp
            do i = (c-1)*KRY_CHUNK+1, min(c*KRY_CHUNK,n)
                acc = acc + x(i)*y(i)
            end do
            part(c) = acc
        end do
        !$omp end parallel do

        s = 0.0_dp
        do c = 1, nchunk
            s = s + part(c)
        end do

    end function kry_dot

    subroutine matvec(A,x,y)
        ! y = A x, each row summed in storage order

        implicit none

        type(kry_matrix), intent(IN)  :: A
        real(dp),         intent(IN)  :: x(:)
        real(dp),         intent(OUT) :: y(:)

        integer  :: i, k
        real(dp) :: t

        !$omp parallel do private(i,k,t) schedule(static)
        do i = 1, A%n
            t = 0.0_dp
            do k = A%ptr(i), A%ptr(i+1)-1
                t = t + A%val(k)*x(A%idx(k))
            end do
            y(i) = t
        end do
        !$omp end parallel do

    end subroutine matvec

    subroutine axpy(a,x,y)
        ! y = y + a*x
        real(dp), intent(IN)    :: a, x(:)
        real(dp), intent(INOUT) :: y(:)
        integer :: i
        !$omp parallel do private(i) schedule(static)
        do i = 1, size(y)
            y(i) = y(i) + a*x(i)
        end do
        !$omp end parallel do
    end subroutine axpy

    subroutine xpay(x,a,y)
        ! y = x + a*y
        real(dp), intent(IN)    :: x(:), a
        real(dp), intent(INOUT) :: y(:)
        integer :: i
        !$omp parallel do private(i) schedule(static)
        do i = 1, size(y)
            y(i) = x(i) + a*y(i)
        end do
        !$omp end parallel do
    end subroutine xpay

    subroutine axpyz(a,x,y,z)
        ! z = a*x + y
        real(dp), intent(IN)  :: a, x(:), y(:)
        real(dp), intent(OUT) :: z(:)
        integer :: i
        !$omp parallel do private(i) schedule(static)
        do i = 1, size(z)
            z(i) = a*x(i) + y(i)
        end do
        !$omp end parallel do
    end subroutine axpyz

    subroutine vscale(a,x)
        real(dp), intent(IN)    :: a
        real(dp), intent(INOUT) :: x(:)
        integer :: i
        !$omp parallel do private(i) schedule(static)
        do i = 1, size(x)
            x(i) = a*x(i)
        end do
        !$omp end parallel do
    end subroutine vscale

    subroutine vcopy(x,y)
        real(dp), intent(IN)  :: x(:)
        real(dp), intent(OUT) :: y(:)
        integer :: i
        !$omp parallel do private(i) schedule(static)
        do i = 1, size(y)
            y(i) = x(i)
        end do
        !$omp end parallel do
    end subroutine vcopy

    subroutine vset(x,a)
        real(dp), intent(OUT) :: x(:)
        real(dp), intent(IN)  :: a
        integer :: i
        !$omp parallel do private(i) schedule(static)
        do i = 1, size(x)
            x(i) = a
        end do
        !$omp end parallel do
    end subroutine vset

    ! ==== Option string helpers ====

    subroutine split_tokens(str,tok,ntok)
        character(len=*),  intent(IN)  :: str
        character(len=64), intent(OUT) :: tok(:)
        integer,           intent(OUT) :: ntok
        integer :: i, i0, n
        n = len_trim(str); ntok = 0; i = 1
        do while (i <= n)
            if (str(i:i) == " ") then
                i = i + 1; cycle
            end if
            i0 = i
            do while (i <= n)
                if (str(i:i) == " ") exit
                i = i + 1
            end do
            ntok = ntok + 1
            if (ntok > size(tok)) call opt_error("too many tokens",str)
            tok(ntok) = str(i0:i-1)
        end do
    end subroutine split_tokens

    subroutine opt_error(msg,settings)
        character(len=*), intent(IN) :: msg, settings
        write(*,*) "solver_krylov:: Error: ", trim(msg)
        write(*,*) "solver_krylov:: settings: ", trim(settings)
        stop "solver_krylov: bad solver options"
    end subroutine opt_error

end module solver_krylov
