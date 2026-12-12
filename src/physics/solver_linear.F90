module solver_linear

! Uncomment next line if petsc should be used
!#define USEPETSC 

    use ieee_arithmetic
    use yelmo_defs, only : sp, dp, wp, io_unit_err
    use fesm_linsolve, only : linsolve_opts, linsolve_info, linsolve_opts_parse, linsolve_csr

    implicit none 

    type linear_solver_class

        integer :: nmax
        integer :: n_terms
        integer :: n_sprs
        
        integer,  allocatable :: n2i(:)
        integer,  allocatable :: n2j(:)
        integer,  allocatable :: ij2n(:,:)
        integer,  allocatable :: copy_from(:)   ! Row whose solution a row takes after the solve (0: none)
        
        integer,  allocatable :: a_ptr(:)
        integer,  allocatable :: a_index(:)
        real(dp), allocatable :: a_value(:)
        real(dp), allocatable :: b_value(:)
        real(dp), allocatable :: x_value(:)

        real(dp), allocatable :: resid(:)
        real(dp) :: L1_norm, L2_norm, L2_rel_norm
        real(wp) :: solver_time
        integer  :: lin_iter 
        integer  :: status                      ! Solver return status (LGS_SUCCESS, LGS_BREAKDOWN, LGS_MAXITER, ...)

    end type

    ! Solver return status (LIS return codes)
    integer, parameter :: LGS_SUCCESS   = 0
    integer, parameter :: LGS_BREAKDOWN = 2
    integer, parameter :: LGS_MAXITER   = 4

    ! Linear solver backend of this process (yelmo.lin_solver, set in yelmo_init):
    ! "native" (fesm-utils fesm_linsolve: results independent of the OpenMP
    ! thread count) or "lis" (LIS library, only in builds with lis=1, USE_LIS)
    character(len=8), save :: lgs_backend     = "native"
    logical,          save :: lgs_backend_set = .FALSE.

    private 

    public :: linear_solver_class
    public :: LGS_SUCCESS, LGS_BREAKDOWN, LGS_MAXITER
    public :: linear_solver_status_str
    public :: linear_solver_init
    public :: linear_solver_set_backend
    public :: linear_solver_matrix_solve
    public :: linear_solver_csr_solve
    public :: linear_solver_print_summary

contains 

    function linear_solver_status_str(status) result(str)
        ! Short label of a linear solver return status (for logs)
        integer, intent(IN) :: status
        character(len=9) :: str
        select case(status)
            case(LGS_SUCCESS);   str = "ok"
            case(LGS_BREAKDOWN); str = "BREAKDOWN"
            case(LGS_MAXITER);   str = "MAXITER"
            case DEFAULT;        write(str,"(a,i0)") "ERR", status
        end select
    end function linear_solver_status_str
    
    subroutine linear_solver_init(lgs,nx,ny,nvar,n_terms)
        ! Initialize the lgs object that will hold
        ! arrays A, x and b needed to solve linear
        ! equation Ax=b. Arrays are populated in 
        ! another subroutine below - see
        ! linear_solver_matrix_ssa_ac_csr_2D. 

        implicit none

        type(linear_solver_class), intent(INOUT) :: lgs
        integer, intent(IN) :: nx
        integer, intent(IN) :: ny 
        integer, intent(IN) :: nvar 
        integer, intent(IN) :: n_terms 

        ! Local variables
        integer :: i, j, n 

        ! Define array sizes
        lgs%nmax    = nvar*nx*ny 
        lgs%n_terms = n_terms
        lgs%n_sprs  = nvar*n_terms*nx*ny 

        ! Ensure all object arrays are deallocated first
        if (allocated(lgs%n2i))     deallocate(lgs%n2i)
        if (allocated(lgs%n2j))     deallocate(lgs%n2j)
        if (allocated(lgs%ij2n))    deallocate(lgs%ij2n)
        if (allocated(lgs%copy_from)) deallocate(lgs%copy_from)
        if (allocated(lgs%a_ptr))   deallocate(lgs%a_ptr)
        if (allocated(lgs%a_index)) deallocate(lgs%a_index)
        if (allocated(lgs%a_value)) deallocate(lgs%a_value)
        if (allocated(lgs%b_value)) deallocate(lgs%b_value)
        if (allocated(lgs%x_value)) deallocate(lgs%x_value)
        
        ! Allocate arrays to proper size
        allocate(lgs%n2i(nx*ny))
        allocate(lgs%n2j(nx*ny))
        allocate(lgs%ij2n(nx,ny))
        allocate(lgs%copy_from(lgs%nmax))
        allocate(lgs%a_value(lgs%n_sprs))
        allocate(lgs%a_index(lgs%n_sprs))
        allocate(lgs%a_ptr(lgs%nmax+1))
        allocate(lgs%b_value(lgs%nmax))
        allocate(lgs%x_value(lgs%nmax))
        
        ! Initialize array values to zero
        !$omp parallel private(n)
        !$omp do
        do n = 1, lgs%n_sprs
            lgs%a_value(n) = 0.0
            lgs%a_index(n) = 0
        end do
        !$omp end do nowait
        !$omp do
        do n = 1, lgs%nmax
            lgs%a_ptr(n)     = 0
            lgs%b_value(n)   = 0.0
            lgs%x_value(n)   = 0.0
            lgs%copy_from(n) = 0
        end do
        !$omp end do
        !$omp end parallel
        lgs%a_ptr(lgs%nmax+1) = 0

        lgs%lin_iter  = 0
        lgs%status    = LGS_SUCCESS
        
        ! Define indices for reshaping of a 2-d array (with indices i, j)
        ! to a vector (with index n)

        n = 0

        do i = 1, nx
        do j = 1, ny
            n = n+1
            lgs%n2i(n)    = i
            lgs%n2j(n)    = j
            lgs%ij2n(i,j) = n
        end do
        end do

        return

    end subroutine linear_solver_init

    subroutine linear_solver_set_backend(backend)
        ! Set the linear solver backend of this process: "native" or "lis".
        ! All Yelmo domains of a process share it, so a second domain must ask
        ! for the same one.

        implicit none

        character(len=*), intent(IN) :: backend

        if (trim(backend) .ne. "native" .and. trim(backend) .ne. "lis") then
            write(io_unit_err,*) "linear_solver_set_backend:: Error: lin_solver must be 'native' or 'lis': ", trim(backend)
            stop "linear_solver_set_backend: unknown backend"
        end if

#ifndef USE_LIS
        if (trim(backend) .eq. "lis") then
            write(io_unit_err,*) "linear_solver_set_backend:: Error: lin_solver = 'lis', but Yelmo was "// &
                                 "built without LIS (build with lis=1 to use it)."
            stop "linear_solver_set_backend: LIS not available"
        end if
#endif

        if (lgs_backend_set .and. trim(backend) .ne. trim(lgs_backend)) then
            write(io_unit_err,*) "linear_solver_set_backend:: Error: all Yelmo domains of a run must use "// &
                                 "the same lin_solver: ", trim(lgs_backend), " vs ", trim(backend)
            stop "linear_solver_set_backend: conflicting backends"
        end if

        lgs_backend     = trim(backend)
        lgs_backend_set = .TRUE.

    end subroutine linear_solver_set_backend

! ==== GENERAL INTERFACE TO MATRIX SOLVE ROUTINES =====
    
    subroutine linear_solver_matrix_solve(lgs,lis_settings)
        ! Solve Ax=b with the A, x (initial guess) and b of the lgs object,
        ! return x to it. lis_settings is a LIS option string, read by both
        ! backends (see linear_solver_csr_solve).

        implicit none 

        type(linear_solver_class), intent(INOUT) :: lgs 
        character(len=*), intent(IN) :: lis_settings        ! LIS solver settings

        type(linsolve_info) :: info
        integer :: nmax

        if (all(lgs%b_value .eq. 0.0_dp)) then
            ! Homogeneous system Ax=0: the solution is x=0. Iterative solvers
            ! measure convergence relative to ||b||=0 and return NaN here.

            lgs%x_value     = 0.0_dp
            lgs%L2_rel_norm = 0.0_dp
            lgs%lin_iter    = 0
            lgs%solver_time = 0.0_wp
            lgs%status      = LGS_SUCCESS

            return

        end if

! ==== PETSC SPECIFIC CODE =====
#ifdef USEPETSC
    
        ! Solve matrix equation with PETSc
        call linear_solver_matrix_solve_petsc(lgs,rtol=1e-6_wp,atol=1e-6_wp,maxits=1000)

#else

        nmax = lgs%nmax
        call linear_solver_csr_solve(info,lgs%x_value(1:nmax),lgs%a_ptr(1:nmax+1),lgs%a_index, &
                                     lgs%a_value,lgs%b_value(1:nmax),lis_settings)

        lgs%lin_iter    = info%iter
        lgs%solver_time = real(info%time,wp)
        lgs%status      = info%status
        lgs%L2_rel_norm = info%resid
#endif

        return

    end subroutine linear_solver_matrix_solve

    subroutine linear_solver_csr_solve(info,x,ptr,idx,val,b,lis_settings)
        ! Solve Ax=b, A in CSR storage (1-based, n = size(b) rows), with the
        ! backend of this process. x holds the initial guess (unless
        ! -initx_zeros true) and the solution. lis_settings is a LIS option
        ! string; the native backend (fesm_linsolve) reads the same options.

        implicit none

        type(linsolve_info), intent(OUT)   :: info
        real(dp),            intent(INOUT) :: x(:)
        integer,             intent(IN)    :: ptr(:)
        integer,             intent(IN)    :: idx(:)
        real(dp),            intent(IN)    :: val(:)
        real(dp),            intent(IN)    :: b(:)
        character(len=*),    intent(IN)    :: lis_settings

        type(linsolve_opts) :: opts

        select case(trim(lgs_backend))
            case("native")
                call linsolve_opts_parse(opts,lis_settings)
                call linsolve_csr(info,x,ptr,idx,val,b,opts)
#ifdef USE_LIS
            case("lis")
                call csr_solve_lis(info,x,ptr,idx,val,b,lis_settings)
#endif
        end select

        return

    end subroutine linear_solver_csr_solve

! ==== LIS SPECIFIC CODE (build with lis=1) =====

#ifdef USE_LIS
    subroutine csr_solve_lis(info,x,ptr,idx,val,b,lis_settings)
        ! Solve Ax=b with LIS (1-based CSR as linear_solver_csr_solve)

        implicit none 

        type(linsolve_info), intent(OUT)   :: info
        real(dp),            intent(INOUT) :: x(:)
        integer,             intent(IN)    :: ptr(:)
        integer,             intent(IN)    :: idx(:)
        real(dp),            intent(IN)    :: val(:)
        real(dp),            intent(IN)    :: b(:)
        character(len=*),    intent(IN)    :: lis_settings

#include "lisf.h"

        LIS_INTEGER :: ierr, n, nnz, iter, status
        LIS_REAL    :: resid, time
        LIS_MATRIX  :: lgs_a
        LIS_VECTOR  :: lgs_b, lgs_x
        LIS_SOLVER  :: solver
        LIS_INTEGER, allocatable :: a_ptr(:), a_index(:)
        LIS_SCALAR,  allocatable :: a_value(:)

        n   = size(b)
        nnz = ptr(n+1)-1

        ! 0-based copies; LIS takes them over (freed by lis_matrix_destroy)
        allocate(a_ptr(n+1), a_index(nnz), a_value(nnz))
        a_ptr   = ptr(1:n+1) - 1
        a_index = idx(1:nnz) - 1
        a_value = val(1:nnz)

        call lis_initialize(ierr)           ! Important for parallel computing environments
        call CHKERR(ierr)

        call lis_matrix_create(LIS_COMM_WORLD, lgs_a, ierr)
        call CHKERR(ierr)
        call lis_matrix_set_size(lgs_a, 0, n, ierr)
        call CHKERR(ierr)
        call lis_matrix_set_csr(nnz, a_ptr, a_index, a_value, lgs_a, ierr)
        call CHKERR(ierr)
        call lis_matrix_assemble(lgs_a, ierr)
        call CHKERR(ierr)

        call lis_vector_create(LIS_COMM_WORLD, lgs_b, ierr)
        call lis_vector_create(LIS_COMM_WORLD, lgs_x, ierr)
        call lis_vector_set_size(lgs_b, 0, n, ierr)
        call lis_vector_set_size(lgs_x, 0, n, ierr)
        call lis_vector_scatter(b(1:n), lgs_b, ierr)
        call CHKERR(ierr)
        call lis_vector_scatter(x(1:n), lgs_x, ierr)
        call CHKERR(ierr)

        call lis_solver_create(solver, ierr)
        call CHKERR(ierr)
        call lis_solver_set_option(trim(lis_settings), solver, ierr)
        call CHKERR(ierr)
        call lis_solve(lgs_a, lgs_b, lgs_x, solver, ierr)
        call CHKERR(ierr)

        call lis_solver_get_iter(solver, iter, ierr)
        call lis_solver_get_time(solver, time, ierr)
        call lis_solver_get_status(solver, status, ierr)
        call lis_solver_get_residualnorm(solver, resid, ierr)
        info%iter   = iter
        info%time   = time
        info%status = status
        info%resid  = resid

        call lis_vector_gather(lgs_x, x(1:n), ierr)
        call CHKERR(ierr)

        call lis_matrix_destroy(lgs_a, ierr)
        call CHKERR(ierr)
        call lis_vector_destroy(lgs_b, ierr)
        call lis_vector_destroy(lgs_x, ierr)
        call lis_solver_destroy(solver, ierr)
        call CHKERR(ierr)

        call lis_finalize(ierr)             ! Important for parallel computing environments
        call CHKERR(ierr)

        return

    end subroutine csr_solve_lis
#endif

    subroutine linear_solver_print_summary(lgs,io)

        implicit none

        type(linear_solver_class), intent(IN) :: lgs 
        integer, intent(IN) :: io 

        write(io,*) "linear_solver ("//trim(lgs_backend)//"): [time (s), iter, L2_rel_norm, status] = ", &
                                        lgs%solver_time, lgs%lin_iter, lgs%L2_rel_norm, lgs%status

        return
        
    end subroutine linear_solver_print_summary

! ==== PETSC SPECIFIC CODE =====
#ifdef USEPETSC

    subroutine linear_solver_matrix_solve_petsc(lgs,rtol,atol,maxits)
        ! Use PETSC Krylov solver to solve matrix equation Ax=b. Take
        ! predefined A, x and b arrays from the lgs object,
        ! and pass them to lis-specific variables, solve
        ! for new x and return to lgs object.

#include <petsc/finclude/petscksp.h>

        use petscksp
        use mpi

        implicit none 

        type(linear_solver_class), intent(INOUT) :: lgs 
        real(wp) :: rtol                    ! Input tolerance parameter
        real(wp) :: atol                    ! Input tolerance parameter
        integer  :: maxits                  ! Input iteration parameter 

        ! Local variables
        
        type(PetscErrorCode) :: perr
        type(PetscInt)       :: lin_iter
        type(tMat)           :: A
        type(tVec)           :: b
        type(tVec)           :: x
        type(tKSP)           :: KSP_solver
        type(PetscReal)      :: PETSc_rtol
        type(PetscReal)      :: PETSc_atol
        type(PetscInt)       :: PETSc_maxits
        
        ! Initialise PETSc MPI stuff
        call initialise_petsc()
        
        ! Convert the CSR matrix from the lgs storage structure to a PETSc matrix
        call convert_lgs_to_petsc( A, b, x, lgs)
        
        ! Set up the KSP solver
        call KSPcreate( PETSC_COMM_WORLD, KSP_solver, perr)
        call handle_error( 'KSPcreate', perr)
      
        ! Set operators. Here the matrix that defines the linear system
        ! also serves as the preconditioning matrix.
        call KSPSetOperators( KSP_solver, A, A, perr)
        call handle_error( 'KSPSetOperators', perr)

        ! Iterative solver tolerances
        PETSc_rtol   = rtol         ! The relative convergence tolerance; relative decrease in the (possibly preconditioned) residual norm
        PETSc_atol   = atol         ! The absolute convergence tolerance; absolute size of the (possibly preconditioned) residual norm 
        PETSc_maxits = maxits       ! Maximum allowed iterations
        call KSPSetTolerances( KSP_solver, PETSc_rtol, PETSc_atol, PETSC_DEFAULT_REAL, PETSc_maxits, perr)
        call handle_error( 'KSPSetTolerances', perr)
        
        ! To start from nonzero guess
        !call KSPSetInitialGuessNonzero( KSP_solver,PetscBool flg);

        ! Set runtime options, e.g.,
        !     -ksp_type <type> -pc_type <type> -ksp_monitor -ksp_rtol <rtol>
        ! These options will override those specified above as long as
        ! KSPSetFromOptions() is called _after_ any other customization routines.
        call KSPSetFromOptions( KSP_solver, perr)
        call handle_error( 'KSPSetFromOptions', perr)
        
        ! Solve the linear system
        call KSPSolve( KSP_solver, b, x, perr)
        call handle_error( 'KSPSolve', perr)
        
        ! Check convergence information
        !call KSPSetConvergenceTest( KSP_solver, PetscErrorCode (*test)(KSP ksp,PetscInt it,PetscReal rnorm, KSPConvergedReason *reason,void *ctx),void *ctx,PetscErrorCode (*destroy)(void *ctx));

        ! Find out how many iterations it took
        call KSPGetIterationNumber( KSP_solver, lin_iter, perr)
        call handle_error( 'KSPGetIterationNumber', perr)
        write(*,*) "  PETSc solved Ax=b in ", lin_iter, " iterations"
        
        ! Get the solution back to the lgs storage structure
        call convert_petsc_solution_to_lgs( lgs, x)
        call sync
        
        ! Clean up after yourself
        call KSPDestroy( KSP_solver, perr)
        call handle_error( 'KSPDestroy', perr)
        call VecDestroy( x, perr)
        call handle_error( 'VecDestroy', perr)
        call VecDestroy( b, perr)
        call handle_error( 'VecDestroy', perr)
        call MatDestroy( A, perr)
        call handle_error( 'MatDestroy', perr)
        
        ! Finalise PETSc MPI stuff
        call finalise_petsc()

        return

        contains
            ! Petsc specific routines 
            
            ! subroutine parse_solver_settings_petsc(rtol,atol,dtol,maxits,settings)
            !     -ksp_rtol <rtol> -ksp_atol <atol> -ksp_divtol <dtol> -ksp_max_it <its>

            !     implicit none

            !     real(wp), intent(OUT) :: rtol 
            !     real(wp), intent(OUT) :: atol 
            !     real(wp), intent(OUT) :: dtol 
            !     integer,  intent(OUT) :: matits 
            !     character(len=*), intent(IN) :: settings 

            !     return

            ! end subroutine parse_solver_settings_petsc

            subroutine convert_lgs_to_petsc(A,b,x,lgs)
                ! Convert lgs storage object to PETSc matrices A, b and x.
                ! Adapted from IMAU-ICE petsc_module.F90, which was
                ! mostly copied from: https://petsc.org/release/documentation/manual/getting_started/#parallel-programming
                  
                implicit none
                
                ! In- and output variables:
                type(tMat), intent(INOUT) :: A
                type(tVec), intent(INOUT) :: b
                type(tVec), intent(INOUT) :: x
                type(linear_solver_class), intent(IN) :: lgs
                
                ! Local variables
                type(PetscErrorCode) :: perr
                integer              :: k, i, j, istart, iend
                type(PetscReal)      :: v
            
                ! == Matrix A ==
                ! ==============
            
                ! Initialise the matrix object
                call MatCreate( PETSC_COMM_WORLD, A, perr)
                call handle_error( 'MatCreate', perr)
                
                ! Set the matrix type to parallel (MPI) Aij
                call MatSetType( A, 'mpiaij', perr)
                call handle_error( 'MatSetType', perr)
                
                ! Set the size, let PETSc automatically determine parallelisation domains
                !call MatSetSizes( A, PETSC_DECIDE, PETSC_DECIDE, CSR%m, CSR%n, perr)
                call MatSetSizes( A, PETSC_DECIDE, PETSC_DECIDE, lgs%nmax, lgs%nmax, perr)
                call handle_error( 'MatSetSizes', perr)
                
                ! Not entirely sure what this one does, but apparently it's really important
                call MatSetFromOptions( A, perr)
                call handle_error( 'MatSetFromOptions', perr)
                
                ! Tell PETSc how much memory needs to be allocated
                !call MatMPIAIJSetPreallocation( A, CSR%nnz_per_row_max+1, PETSC_NULL_INTEGER, CSR%nnz_per_row_max+1, PETSC_NULL_INTEGER, perr)
                call MatMPIAIJSetPreallocation( A, lgs%n_terms+1, PETSC_NULL_INTEGER, lgs%n_terms+1, PETSC_NULL_INTEGER, perr)
                call handle_error( 'MatMPIAIJSetPreallocation', perr)
                
                ! Get parallelisation domains ("ownership ranges")
                call MatGetOwnershipRange( A, istart, iend, perr)
                call handle_error( 'MatGetOwnershipRange', perr)
            
                ! Fill in matrix values
                do i = istart+1, iend ! +1 because PETSc indexes from 0
                    do k = lgs%a_ptr(i), lgs%a_ptr(i+1)-1

                        j = lgs%a_index(k)
                        v = lgs%a_value(k)

                        call MatSetValues( A, 1, i-1, 1, j-1, v, INSERT_VALUES, perr)
                        call handle_error( 'MatSetValues', perr)

                    end do
                end do
                call sync
            
                ! == Vectors b,x ==
                ! =================

                ! Create parallel vectors.
                call VecCreate( PETSC_COMM_WORLD, x, perr)
                call handle_error( 'VecCreate', perr)
                !call VecSetSizes( x, PETSC_DECIDE, CSR%n, perr)
                call VecSetSizes( x, PETSC_DECIDE, lgs%nmax, perr)
                call handle_error( 'VecSetSizes', perr)
                call VecSetFromOptions( x, perr)
                call handle_error( 'VecSetFromOptions', perr)
                
                call VecCreate( PETSC_COMM_WORLD, b, perr)
                call handle_error( 'VecCreate', perr)
                !call VecSetSizes( b, PETSC_DECIDE, CSR%m, perr)
                call VecSetSizes( b, PETSC_DECIDE, lgs%nmax, perr)
                call handle_error( 'VecSetSizes', perr)
                call VecSetFromOptions( b, perr)
                call handle_error( 'VecSetFromOptions', perr)
            
                ! Fill in vector values
                do i = istart+1, iend ! +1 because PETSc indexes from 0

                    v = lgs%b_value( i)
                    call VecSetValues( b, 1, i-1, v, INSERT_VALUES, perr)
                    call handle_error( 'VecSetValues', perr)

                    v = lgs%x_value( i)
                    call VecSetValues( x, 1, i-1, v, INSERT_VALUES, perr)
                    call handle_error( 'VecSetValues', perr)

                end do
                call sync
            
                ! Assemble matrix and vectors, using the 2-step process:
                !   MatAssemblyBegin(), MatAssemblyEnd()
                ! Computations can be done while messages are in transition
                ! by placing code between these two statements.
                
                call MatAssemblyBegin( A, MAT_FINAL_ASSEMBLY, perr)
                call handle_error( 'MatAssemblyBegin', perr)
                call VecAssemblyBegin( b, perr)
                call handle_error( 'VecAssemblyBegin', perr)
                call VecAssemblyBegin( x, perr)
                call handle_error( 'VecAssemblyBegin', perr)
                
                call MatAssemblyEnd(   A, MAT_FINAL_ASSEMBLY, perr)
                call handle_error( 'MatAssemblyEnd', perr)
                call VecAssemblyEnd(   b, perr)
                call handle_error( 'VecAssemblyEnd', perr)
                call VecAssemblyEnd(   x, perr)
                call handle_error( 'VecAssemblyEnd', perr)
                
                return

            end subroutine convert_lgs_to_petsc
        
            subroutine convert_petsc_solution_to_lgs(lgs,x)
      
                implicit none
                
                ! In- and output variables:
                type(linear_solver_class), intent(INOUT) :: lgs
                type(tVec), intent(IN) :: x
                
                ! Local variables
                type(PetscErrorCode) :: perr
                type(PetscInt)       :: istart, iend, i
                type(PetscInt)       :: ix(1)
                type(PetscScalar)    :: v(1)
                
                ! Get parallelisation domains ("ownership ranges")
                call VecGetOwnershipRange( x, istart, iend, perr)
                call handle_error( 'VecGetOwnershipRange', perr)
                
                ! Get values
                do i = istart+1,iend
                    ix(1) = i-1
                    call VecGetValues( x, 1, ix, v, perr)
                    call handle_error( 'VecGetValues', perr)
                    lgs%x_value(i) = v(1)
                end do
                call sync
                
                return

            end subroutine convert_petsc_solution_to_lgs
  
            ! == General PETSc initialisation and finalisation
            subroutine initialise_petsc()
                ! Initialise PETSc

                implicit none

                type(PetscErrorCode) :: perr

                ! Initialise PETSc MPI stuff
                call PetscInitialize( PETSC_NULL_CHARACTER, perr)
                call handle_error( 'PetscInitialize', perr)
                
                return

            end subroutine initialise_petsc

            subroutine finalise_petsc()
                ! Finalise PETSc

                implicit none

                type(PetscErrorCode) :: perr

                ! Finalise PETSc MPI stuff
                call PetscFinalize( perr)
                call handle_error( 'PetscFinalize', perr)
                
                return

            end subroutine finalise_petsc
  
            ! == Error handler
            subroutine handle_error( routine_name, perr)

                implicit none 

                ! In/output variables:
                character(LEN=*),     intent(IN) :: routine_Name
                type(PetscErrorCode), intent(IN) :: perr

                ! Local variables
                integer :: cerr, ierr 

                if (perr /= 0) THEN
                  write(io_unit_err,*) '    PETSc routine "', routine_name, '" returned error flag ', perr
                  call MPI_ABORT( MPI_COMM_WORLD, cerr, ierr)
                  error stop 1
                end if

                return 

            end subroutine handle_error

            ! Synchronise the different processes
            subroutine sync
                ! Use MPI_BARRIER to synchronise all the processes         

                implicit none

                integer :: ierr

                call MPI_BARRIER( MPI_COMM_WORLD, ierr)

                return

            end subroutine sync

    end subroutine linear_solver_matrix_solve_petsc

#endif

end module solver_linear
