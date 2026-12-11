

module yelmo_ice
    
    use nml 
    use ncio 
    
    use yelmo_defs
    use yelmo_grid, only : yelmo_init_grid, calc_zeta
    use yelmo_timesteps, only : ytime_init, set_pc_beta_coefficients, set_adaptive_timestep, set_adaptive_timestep_pc,   &
                                set_pc_mask, calc_pc_eta, calc_pc_tau_fe_sbe,calc_pc_tau_ab_sam, calc_pc_tau_heun,  &
                                yelmo_timestep_write_init, yelmo_timestep_write
    use yelmo_tools, only : smooth_gauss_2D, adjust_topography_gradients, is_finite
    use yelmo_io 

    use yelmo_topography
    use lsf_module, only : LSFinit
    use yelmo_dynamics
    use yelmo_material
    use yelmo_tracers
    use yelmo_thermodynamics
    use yelmo_hydrology, only : yhyd_par_load, yhyd_init_state, calc_yhyd
    use yelmo_boundaries
    use yelmo_data 
    use yelmo_regions 
    use regions, only : regions_class, region_mask_class

    use topography, only : remove_englacial_lakes
    use mass_conservation, only : calc_G_boundaries, apply_tendency
    use variable_io, only : load_var_io_table
    use solver_linear, only : linear_solver_set_backend
    !$  use omp_lib

    implicit none 

    private
    public :: yelmo_init, yelmo_init_topo, yelmo_init_state, yelmo_restart_init
    public :: yelmo_update, yelmo_update_equil, yelmo_end
    public :: yelmo_print_bound, yelmo_set_time

contains
    
    subroutine yelmo_update(dom,time)
        ! Advance yelmo by calling yelmo_step n-times until new time is reached,
        ! using the predictor-corrector method (Cheng et al., 2017) 

        type(yelmo_class), intent(INOUT) :: dom
        real(dp),          intent(IN)    :: time

        ! Local variables 
        type(ytopo_class)  :: tpo_ref                   ! Topography, dynamics and hydrology at the start
        type(ydyn_class)   :: dyn_ref                   ! of the step, restored when the step is redone
        type(hydro_class)  :: hyd_ref

        real(wp) :: dt_now, dt_max, dt_max_0
        real(dp) :: time_now                            ! Model time (dp: steps stay exact at large |time|)
        integer  :: n, n_now, n_dtmin 
        integer  :: nstep_dtmin                         ! Steps this call would need at dt_min
        integer  :: n_dtmin_run                         ! Consecutive steps at dt_min
        integer  :: n_lim 
        real(dp), parameter :: time_tol = 1e-5_dp

        real(8)  :: cpu_time0, cpu_time1 
        real(dp) :: model_time0 
        real(wp) :: speed  

        real(wp) :: H_mean, T_mean 
        real(wp) :: dt_adv_min, dt_pi
        real(wp) :: eta_now, rho_now 
        integer  :: iter_redo, iter_redo_tot 
        integer  :: n_ssa_fail, n_adv_fail             ! Linear solves at breakdown or the iteration limit (this call)
        integer  :: n_lim_steps, n_lim_max             ! Steps with faces at the velocity limit, and max faces (this call)
        logical, allocatable :: pc_mask(:,:) 
        real(wp), allocatable :: ux_t(:,:), uy_t(:,:)   ! Transport velocity for the Courant cap

        character(len=1012) :: kill_txt

        real(wp) :: max_dt_used 
        real(wp) :: min_dt_used 

        ! Safety: check status of model object, 
        ! Has it been initialized?
        if (.not. allocated(dom%tpo%now%H_ice)) then 
            write(io_unit_err,*) 
            write(io_unit_err,*) "yelmo_update:: Error: Yelmo object does not appear to be initialized/allocated."
            write(io_unit_err,*) "is_allocated(dom%tpo%now%H_ice) = ", allocated(dom%tpo%now%H_ice)
            error stop 1
        end if 

        ! Assume ratio zeta=dt_n/dt_nm1=1.0 to start
        dom%tpo%par%dt_zeta  = 1.0_wp
        dom%thrm%par%dt_zeta = dom%tpo%par%dt_zeta

        ! Determine which predictor-corrector (pc) method we are using for timestepping,
        ! assign scheme order and weights 
        call set_pc_beta_coefficients(dom%tpo%par%dt_beta,dom%tpo%par%pc_k, &
                                            dom%tpo%par%dt_zeta,dom%par%pc_method)

        ! Calculate timestepping factors for thermodynamics horizontal advection term too 
        call set_pc_beta_coefficients(dom%thrm%par%dt_beta,dom%thrm%par%pc_k, &
                                            dom%thrm%par%dt_zeta,dom%thrm%par%dt_method)

        ! Load last model time (from dom%tpo, should be equal to dom%thrm)
        time_now = dom%tpo%par%time

        ! Number of timesteps this call would need at dt_min (at least one), 
        ! used by the dt_min check below. It does not bound the time loop: 
        ! steps can be shorter than dt_min (eg, the last steps to reach time,
        ! or dt_min rounded down in limit_adaptive_timestep).
        nstep_dtmin = ceiling( (time-time_now) / dom%par%dt_min )
        nstep_dtmin = max(nstep_dtmin,1)  
        n_now       = 0  ! Number of timesteps done
        n_dtmin     = 0  ! Number of timesteps at dt_min
        n_dtmin_run = 0  ! Number of consecutive timesteps at dt_min (up to the current one)
        max_dt_used = 0.0_wp 
        min_dt_used = 0.0_wp 

        ! Get initial estimate of maximum timestep
        dt_max_0 = real(max(time-time_now,0.0_dp),wp)

        iter_redo_tot = 0   ! Number of times total this loop 
        n_ssa_fail    = 0
        n_adv_fail    = 0
        n_lim_steps   = 0
        n_lim_max     = 0

        dom%time%eta_avg      = missing_value
        dom%time%ssa_iter_avg = missing_value

        ! Initialize rate averages
        call calc_ytopo_rates(dom%tpo,dom%bnd,time,dt=0.0_wp,step="init",check_mb=dom%par%log_mb_check)

        allocate(pc_mask(dom%grd%G%nx,dom%grd%G%ny))
        allocate(ux_t(dom%grd%G%nx,dom%grd%G%ny),uy_t(dom%grd%G%nx,dom%grd%G%ny))
        
        ! Stop on non-finite forcing (under -Ofast it would otherwise be
        ! turned into finite values without triggering a kill)
        call yelmo_check_forcing(dom,time_now)

        ! Rates of bedrock elevation and sea level since the previous call
        ! (kinematic boundary conditions of the vertical velocity)
        call ybound_update_rates(dom%bnd,time)

        ! Calculate filtered bedrock elevations adjusted for sea level on top (ie, water depth)
        dom%tpo%now%z_bed_filt = dom%bnd%z_bed - dom%bnd%z_sl
        if (dom%tpo%par%zb_sigma .gt. 0.0) then 
          call smooth_gauss_2D(dom%tpo%now%z_bed_filt,dom%tpo%par%dx, &
                               dom%tpo%par%zb_sigma / dom%tpo%par%dx)
        end if
        
        ! ajr restart check:
        !call yelmo_restart_write(dom,"./yelmo_restart_init_loop.nc",time)

        ! Iteration of yelmo component updates until external timestep is reached
        ! (at least one step is performed, so that even if the time is already
        ! up-to-date, masks etc can be calculated if desired)
        n = 0
        do 
            n = n + 1

            ! Initialize cpu timing for this iteration
            call yelmo_cpu_time(cpu_time0) 
            model_time0 = time_now 

            ! Store the state modified by the predictor-corrector (topography,
            ! dynamics and the hydrology N set inside the velocity solve by the
            ! N(u_b) hook) in case the step is redone. The other components are
            ! only updated after the step is accepted.
            if (dom%par%pc_n_redo .gt. 1) then
                tpo_ref = dom%tpo
                dyn_ref = dom%dyn
                hyd_ref = dom%hyd
            end if

            ! Update dt_max as a function of the total timestep 
            dt_max = real(max(time-time_now,0.0_dp),wp)

            ! === Diagnose different adaptive timestep limits ===

            ! Courant limits on the velocity that transports ice in the predictor
            ! (closed faces at partial front cells excluded; filtered with pc_filter_vel)
            call calc_transport_velocity(ux_t,uy_t,dom%tpo,dom%dyn,dom%bnd,dom%par%pc_filter_vel)

            ! Calculate adaptive time step from CFL constraints 
            call set_adaptive_timestep(dt_adv_min,dom%time%dt_adv, &
                                ux_t,uy_t,dom%tpo%now%dHidt, &
                                dom%tpo%par%dx,dom%par%dt_min,dt_max,dom%par%cfl_max,dom%tpo%par%boundaries)
            
            ! Calculate adaptive timestep using proportional-integral (PI) methods
            call set_adaptive_timestep_pc(dt_pi,dom%time%pc_dt,dom%time%pc_eta,dom%par%pc_eps,dom%par%dt_min,dt_max, &
                                    ux_t,uy_t,dom%tpo%par%dx,dom%tpo%par%pc_k,dom%par%pc_controller, &
                                    dom%par%pc_cfl_max,dom%par%pc_rho_max,dom%tpo%par%boundaries)

            ! ajr restart check:
            ! write(*,*) "Set timestep: ", n, time_now, dt_pi, dt_max
            ! write(*,*) "    ", dom%time%pc_dt
            ! write(*,*) "    ", dom%time%pc_eta
            ! write(*,*) "    ", dom%par%pc_eps

            ! Determine current time step to be used based on method of choice 
            select case(dom%par%dt_method) 

                case(0) 
                    ! No internal timestep, so nstep=1 
                    
                    dt_now = dt_max 

                case(1) 
                    ! Use CFL-based adaptive timestep

                    dt_now = dt_adv_min 

                case(2) 
                    ! Use minimum of PI adaptive timestep

                    dt_now = dt_pi

                case DEFAULT 

                    write(io_unit_err,*) "yelmo_update:: Error: dt_method not recognized."
                    write(io_unit_err,*) "dt_method = ", dom%par%dt_method 
                    error stop 1

            end select 

            if (.not. dom%time%pc_active) then 
                ! Override timestep choice and simply use a very small value for 
                ! first timestep. 

                dt_now = dom%par%dt_min

            end if 

            ! Finally, override all cases if time is already up-to-date.
            ! This is done here, to let all PC timestepping algorithms etc.
            ! update themselves while dt_now>0.
            if (dt_max .eq. 0.0) then

                dt_now = 0.0_wp

            end if

            ! Skip a zero-length step on an already-active trajectory. dt_now == 0
            ! when yelmo_update is called at the current model time, e.g. by a
            ! host model at its restart time or twice at the same time (the in-repo
            ! drivers no longer do this: fesm-utils tstep_update advances on every
            ! call). Re-running the predictor/corrector, velocity solve and pc-error
            ! machinery at dt == 0 would perturb the restored state (pc_dt/pc_eta
            ! history, pc_tau, re-solved velocities) and break restart continuity,
            ! so such a call leaves the state unchanged. A call at dt == 0 before the
            ! pc is active (pc_active == .FALSE., e.g. right after a cold start) still
            ! runs. The post-loop rate finalization is guarded by dt_max_0 > 0.
            if (dt_now .eq. 0.0_wp .and. dom%time%pc_active) exit

            do iter_redo=1, dom%par%pc_n_redo
                ! Prepare to potentially perform several iterations of the same timestep.
                ! If at the end of one iteration, the truncation error is too high, then 
                ! redo the timestep with a lower dt. 
                ! Repeat n_redo times or until error is reduced. 
                ! Note: with eg, n_redo=5, iter_redo=n_redo is rarely met, 
                ! so it is a good choice (not too high either allowing too many iterations).

                ! Advance the local time variable
                time_now = time_now + dble(dt_now)
                if (abs(time-time_now) .lt. time_tol) time_now = time

                ! Fail-safe: a positive step must advance the model time,
                ! otherwise the time loop would not terminate
                if (dt_now .gt. 0.0_wp .and. time_now .le. model_time0) then
                    write(io_unit_err,*) "yelmo_update:: Error: the timestep did not advance the model time."
                    write(io_unit_err,*) "time_now, dt_now, time = ", time_now, dt_now, time
                    error stop 1
                end if
                
                ! Calculate dt_zeta (ratio of current to previous timestep)
                dom%tpo%par%dt_zeta  = dt_now / dom%time%pc_dt(1) 
                dom%thrm%par%dt_zeta = dom%tpo%par%dt_zeta


                if (trim(dom%par%pc_method) .eq. "AB-SAM") then
                    ! Update the predictor weights, since they depend on the timestep 

                    if (.not. dom%time%pc_active) then 
                        ! Only FE-SBE is available 

                        call set_pc_beta_coefficients(dom%tpo%par%dt_beta,dom%tpo%par%pc_k, &
                                                            dom%tpo%par%dt_zeta,"FE-SBE")

                    else 

                        call set_pc_beta_coefficients(dom%tpo%par%dt_beta,dom%tpo%par%pc_k, &
                                                            dom%tpo%par%dt_zeta,dom%par%pc_method)

                    end if 

                end if 

                if (trim(dom%thrm%par%dt_method) .eq. "AB") then 
                    ! Update the predictor weights, since they depend on the timestep 

                    if (.not. dom%time%pc_active) then 
                        ! Only FE is available 

                        call set_pc_beta_coefficients(dom%thrm%par%dt_beta,dom%thrm%par%pc_k, &
                                                                dom%thrm%par%dt_zeta,"FE")

                    else 
                        ! Update the weights like normal
                        
                        call set_pc_beta_coefficients(dom%thrm%par%dt_beta,dom%thrm%par%pc_k, &
                                                    dom%thrm%par%dt_zeta,dom%thrm%par%dt_method)
                        
                    end if 

                end if 

                ! Step 1: Perform predictor step for topography
                ! Get predicted new ice thickness and store it for later use
                call calc_ytopo_pc(dom%tpo,dom%dyn,dom%mat,dom%thrm,dom%bnd,time_now,dom%tpo%par%topo_fixed,"predictor", &
                                                                                        filter_vel=dom%par%pc_filter_vel)

                ! Step 2: Calculate dynamics for predicted ice thickness 

                call calc_ydyn(dom%dyn,dom%tpo,dom%mat,dom%thrm,dom%bnd,dom%hyd,time_now)

                ! Step 3: Perform corrector step for topography
                ! Get corrected ice thickness and store it for later use
                
                ! Call corrector step for topography
                call calc_ytopo_pc(dom%tpo,dom%dyn,dom%mat,dom%thrm,dom%bnd,time_now,dom%tpo%par%topo_fixed,"corrector", &
                                                                                        filter_vel=dom%par%pc_filter_vel)

                ! Step 4: Determine truncation error for ice thickness


                if (.not. dom%tpo%par%advanced) then
                    ! Ice thickness not advanced this step (topo_fixed or dt = 0):
                    ! pred/corr were not refreshed, so there is no pc error
                    ! (eta is then the eta_tol floor of calc_pc_eta)
                    dom%time%pc_tau = 0.0_wp

                else

                    select case(trim(dom%par%pc_method))
                        ! No default case necessary, handled earlier 

                        case("FE-SBE")
                        
                            ! FE-SBE truncation error 
                            call calc_pc_tau_fe_sbe(dom%time%pc_tau,dom%tpo%now%corr%H_ice,dom%tpo%now%pred%H_ice,dt_now)

                        case("AB-SAM")

                            if (.not. dom%time%pc_active) then
                                ! Only FE-SBE is available (matches the FE-SBE
                                ! fallback used for the beta coefficients above)
                                call calc_pc_tau_fe_sbe(dom%time%pc_tau,dom%tpo%now%corr%H_ice,dom%tpo%now%pred%H_ice,dt_now)
                            else
                                ! AB-SAM truncation error
                                call calc_pc_tau_ab_sam(dom%time%pc_tau,dom%tpo%now%corr%H_ice,dom%tpo%now%pred%H_ice,dt_now, &
                                                                                                    dom%tpo%par%dt_zeta)
                            end if

                        case("HEUN")

                            ! HEUN truncation error (same as FE-SBE)
                            call calc_pc_tau_heun(dom%time%pc_tau,dom%tpo%now%corr%H_ice,dom%tpo%now%pred%H_ice,dt_now)

                    end select 

                end if 

                ! Calculate eta for this timestep 
                call set_pc_mask(pc_mask,dom%time%pc_tau,dom%tpo%now%corr%H_ice,dom%tpo%now%pred%H_ice,dom%dyn%now%uxy_bar, &
                                dom%bnd%z_bed,dom%bnd%z_sl,dom%bnd%c%rho_ice,dom%bnd%c%rho_sw,dom%par%pc_eps, &
                                dom%par%pc_eta_H_min,dom%par%pc_eta_u_min,dom%tpo%par%boundaries, &
                                dom%tpo%par%front_subgrid,dom%tpo%par%front_H_eff_min,dom%tpo%par%front_dHdx,dom%tpo%par%dx)
                eta_now = calc_pc_eta(dom%time%pc_tau,H_ice=dom%tpo%now%corr%H_ice,mask=pc_mask,frac_trim=dom%par%pc_eta_trim)

                ! Save masked pc_tau for output too 
                dom%time%pc_tau_masked = dom%time%pc_tau 
                where( .not. pc_mask) dom%time%pc_tau_masked = 0.0_wp 

                ! Check if this timestep should be rejected:
                ! If the redo iteration is not the last allowed and the timestep is still larger  
                ! than the minimum, then if eta > tolerance or checkerboard found in tau,
                ! then redo iteration: reject this timestep and try again with a smaller timestep
                if ( (iter_redo .lt. dom%par%pc_n_redo .and. dt_now .gt. dom%par%dt_min) &
                     .and. eta_now .gt. dom%par%pc_tol ) then

                    ! Calculate timestep reduction to apply
                    !rho_now = 0.7_wp
                    !rho_now = (dom%par%pc_tol / eta_now)
                    rho_now = 0.7_wp*(1.0_wp+(eta_now-dom%par%pc_tol)/10.0_wp)**(-1.0_wp) 

                    ! Reset yelmo and time variables to beginning of timestep
                    dom%tpo  = tpo_ref
                    dom%dyn  = dyn_ref
                    dom%hyd  = hyd_ref
                    time_now = tpo_ref%par%time
                    dt_now   = max(dt_now*rho_now,dom%par%dt_min)
                    
                else
                    ! Timestep converged properly or total redo iterations completed,
                    ! or no further timestep reduction is possible:
                    ! Exit the iteration loop for this timestep (ie, move on)

                    exit 
                
                end if 

            end do   ! End iteration loop 
            

            ! === Predictor-corrector completed successfully ===

            ! Now, using old topography still, update additional fields.

            ! Calculate material (ice properties, viscosity, etc.)
            call calc_ymat(dom%mat,dom%tpo,dom%dyn,dom%thrm,dom%bnd,time_now)

            ! Update passive tracers (euler/tracer/elsa age tracing)
            call calc_ytrc(dom%trc,dom%tpo,dom%dyn,dom%thrm,dom%bnd,dom%grd,time_now)

            ! Calculate thermodynamics (temperatures and enthalpy)
            call calc_ytherm(dom%thrm,dom%tpo,dom%dyn,dom%mat,dom%bnd,dom%hyd,time_now)

            ! Update basal hydrology (fasthydrology) on the same step.
            call calc_yhyd(dom%hyd,dom%tpo,dom%dyn,dom%mat,dom%thrm,dom%bnd,time_now)

            ! Update topography accounting for advective changes
            ! and mass balance changes and calving.

            call calc_ytopo_pc(dom%tpo,dom%dyn,dom%mat,dom%thrm,dom%bnd,time_now,dom%tpo%par%topo_fixed,"advance",use_H_pred=dom%par%pc_use_H_pred)

            ! Update time averaging of instantaneous rates
            call calc_ytopo_rates(dom%tpo,dom%bnd,time_now,dt_now,step="step",check_mb=dom%par%log_mb_check)

            ! if (time_now .ge. 10.0) then 
            !     write(*,*) time_now
            !     write(*,*) maxval(dom%tpo%now%pred%H_ice)
            !     write(*,*) maxval(dom%tpo%now%corr%H_ice)
            !     write(*,*) maxval(dom%tpo%now%H_ice)
            !     stop 
            ! end if 
                
            ! === Done, Yelmo fields are fully consistent with time=time_now 

            ! Calculate model speed for this iteration
            call yelmo_cpu_time(cpu_time1)
            call yelmo_calc_speed(speed,model_time0,time_now,cpu_time0,cpu_time1)

            ! Collect how many times the redo-iteration loop had to run 
            ! (not counting the first pass, which is not a redo)
            iter_redo_tot = iter_redo_tot + (iter_redo-1) 
            
            ! Update dt and eta vectors for last N timesteps (first index becomes latest value)
            dom%time%pc_dt = cshift(dom%time%pc_dt,shift=-1)
            dom%time%pc_dt(1) = max(dt_now,dom%par%dt_min)

            dom%time%pc_eta = cshift(dom%time%pc_eta,shift=-1)
            dom%time%pc_eta(1) = eta_now
            
            ! Activate pc method if not already active
            if (.not. dom%time%pc_active) dom%time%pc_active = .TRUE. 

            ! Save the current timestep and other data for log and for running mean 
            n_now = n_now + 1 
            if (n_now .eq. 1) then 
                max_dt_used = dt_now 
                min_dt_used = dt_now 
            else 
                max_dt_used = max(max_dt_used,dt_now)
                min_dt_used = min(min_dt_used,dt_now)
            end if 
            if (abs(dt_now-dom%par%dt_min) .lt. dom%par%dt_min*1e-3) then 
                n_dtmin     = n_dtmin + 1 
                n_dtmin_run = n_dtmin_run + 1 
            else 
                n_dtmin_run = 0 
            end if 
            call yelmo_calc_running_stats(dom%time%dt_avg,dom%time%dts,dt_now,stat="mean")
            
            call yelmo_calc_running_stats(dom%time%model_speed,dom%time%model_speeds,speed,stat="mean")
            call yelmo_calc_running_stats(dom%time%eta_avg,dom%time%etas,dom%time%pc_eta(1),stat="mean")
            call yelmo_calc_running_stats(dom%time%ssa_iter_avg,dom%time%ssa_iters,real(dom%dyn%par%ssa_iter_now,prec),stat="mean")

            n_ssa_fail = n_ssa_fail + dom%dyn%par%ssa_lin_fail
            n_adv_fail = n_adv_fail + dom%tpo%par%adv_lin_fail
            if (dom%dyn%par%ssa_lim_n .gt. 0) n_lim_steps = n_lim_steps + 1
            n_lim_max  = max(n_lim_max,dom%dyn%par%ssa_lim_n)
            
            ! Extra diagnostic field, not necessary for normal runs
            call yelmo_calc_running_stats_2D(dom%time%pc_tau_max,dom%time%pc_taus,dom%time%pc_tau_masked,stat="max")

            if (dom%par%log_timestep) then 
                ! Write timestep file if desired

                call yelmo_timestep_write(dom%time%log_timestep_file,time_now,dt_now,dt_adv_min,dt_pi, &
                            dom%time%pc_eta(1),dom%time%pc_tau_masked,speed,dom%tpo%par%speed,dom%dyn%par%speed, &
                            dom%dyn%par%ssa_iter_now,iter_redo-1,dom%dyn%par%ssa_lin_iter,dom%dyn%par%ssa_lin_fail, &
                            dom%dyn%par%ssa_lim_n,dom%tpo%par%adv_lin_iter,dom%tpo%par%adv_lin_fail)
            
            end if 

            ! Make sure model is still running well
            call yelmo_check_kill(dom,time_now)

            ! Additionally check if minimum timestep is reached continuously
            ! when the minimum is set to a very small value.

            ! Set limit for check to be the last 50 timesteps or, if it is smaller,
            ! the number of timesteps this call of yelmo_update would need at dt_min
            n_lim = min(50,nstep_dtmin)

            if (n_dtmin_run .ge. n_lim .and. dom%par%dt_min .le. 1e-2) then
                ! The last n_lim timesteps were all at dt_min and the dt_min 
                ! value is quite low. So the model may be stuck advancing in time:
                ! kill program
                    
                write(kill_txt,"(a,i10,a,i10)") &
                    "Too many iterations of dt_min called continuously for this timestep.", &
                                        n_dtmin_run, " of ", n 

                call yelmo_check_kill(dom,time_now,kill_request=kill_txt)

            end if 

            ! Check if it is time to exit adaptive iterations
            ! (if current outer time step has been reached; also exits after
            ! one step if time is earlier than the model time)
            if (time_now .ge. time - time_tol) exit 

        end do 

        if (dt_max_0 .gt. 0.0_wp) then
            ! Finalize averaging of instantaneous rates 
            ! (only if a timestep was calculated, otherwise maintain rates that were there)
            call calc_ytopo_rates(dom%tpo,dom%bnd,time,dt_max_0,step="final",overwrite=.TRUE.,check_mb=dom%par%log_mb_check)
        end if

        ! Update regional calculations (for entire domain and subdomains)
        call yelmo_regions_update(dom)

        ! Compare with data 
        call ydata_compare(dom%dta,dom%tpo,dom%dyn,dom%trc,dom%thrm,dom%bnd,dom%par%domain)

        ! Write some diagnostics to make sure something useful is happening 
        if (yelmo_log) then

            n = count(dom%tpo%now%H_ice.gt.0.0)
            if (n .gt. 0.0) then 
                H_mean = sum(dom%tpo%now%H_ice,mask=dom%tpo%now%H_ice.gt.0.0)/real(n)
                T_mean = sum(dom%thrm%now%T_ice(:,:,dom%thrm%par%nz_aa),mask=dom%tpo%now%H_ice.gt.0.0)/real(n)
            else 
                H_mean = 0.0_wp 
                T_mean = 0.0_wp
            end if 

            write(*,"(a,f13.2,f10.2,f10.1,f8.1,2G10.3,1i6)") &
                        "yelmo:: timelog:", &
                            time_now, dom%time%model_speed, H_mean, T_mean,  &
                                            max_dt_used, min_dt_used, n_dtmin
            

            ! write(*,*) "time2: ", time, time_now, dom%tpo%par%time, &
            !                                     dom%thrm%par%time, dom%mat%par%time, dom%dyn%par%time

        end if 


        ! Linear solves that stopped at breakdown or the iteration limit in accepted steps
        ! (ssa: last velocity solve of each step; advection: predictor and corrector)
        if (n_ssa_fail + n_adv_fail .gt. 0) then
            write(*,"(a,f15.3,a,i0,a,i0,a,i0,a)") "yelmo_update: time = ", time_now, &
                ": linear solves not converged (breakdown or iteration limit): ssa ", n_ssa_fail, &
                ", advection ", n_adv_fail, " in ", n_now, " steps"
        end if

        ! Accepted steps whose velocity solution is at the velocity limit (ssa_vel_max)
        if (n_lim_steps .gt. 0) then
            write(*,"(a,f15.3,a,i0,a,i0,a,i0,a)") "yelmo_update: time = ", time_now, &
                ": velocity limit active in ", n_lim_steps, " of ", n_now, " steps (max ", n_lim_max, " faces)"
        end if

        ! Finally, update z_bed relaxation rate to high resolution bedrock topography
        ! This rate should be passed to the isostasy module as needed.
        call yelmo_update_z_bed_restart_rate(dom,time)

        ! Write the numerics/speed metrics file (no-op unless write_metrics=.TRUE.;
        ! self-gated to the write_metrics_dt cadence). Suppressed during
        ! equilibration by yelmo_update_equil, where model time is inconsistent.
        call yelmo_write_metrics(dom,time_now)

        ! ! ajr: diagnostics 
        ! if (time .gt. 100.0 .and. dom%dyn%par%ssa_iter_now .ge. 5) then 
        !     stop 
        ! end if 

        return

    end subroutine yelmo_update

    subroutine yelmo_update_equil(dom,time,time_tot,dt,topo_fixed,tpo_solver,dyn_solver)
        ! Iterate yelmo solutions to equilibrate without updating boundary conditions

        type(yelmo_class), intent(INOUT) :: dom
        real(dp),          intent(IN)    :: time              ! [yr] Current time
        real(wp),          intent(IN)    :: time_tot          ! [yr] Equilibration time 
        real(wp),          intent(IN)    :: dt                ! Local dt to be used for all modules
        logical,           intent(IN)    :: topo_fixed        ! Should topography be fixed? 
        character(len=*),  intent(IN), optional :: tpo_solver
        character(len=*),  intent(IN), optional :: dyn_solver
        
        ! Local variables 
        type(yelmo_param_class) :: par_ref              ! Original parameters, restored after the equilibration
        type(ytopo_param_class) :: tpo_par_ref
        type(ydyn_param_class)  :: dyn_par_ref
        type(ytherm_param_class):: thrm_par_ref
        real(dp) :: time_now  
        integer  :: n 
        
        ! Only run equilibration if time_tot > 0 

        if (time_tot .gt. 0.0) then 

            ! Save original model configuration 
            par_ref      = dom%par
            tpo_par_ref  = dom%tpo%par
            dyn_par_ref  = dom%dyn%par
            thrm_par_ref = dom%thrm%par

            ! Set new, temporary parameter values from arguments
            dom%tpo%par%topo_fixed = topo_fixed 

            if (present(tpo_solver)) dom%tpo%par%solver = tpo_solver 
            if (present(dyn_solver)) dom%dyn%par%solver = dyn_solver 

            ! Ensure during equilibration that at least 5 ssa iterations
            ! are allowed, for solvers that depend on ssa. Not strictly
            ! necessary, but potentially helps to get things going safely. 
            dom%dyn%par%ssa_iter_max = max(dyn_par_ref%ssa_iter_max,5)
            
            ! Do not log timesteps or write the metrics file for the
            ! equilibration period, since time will be inconsistent.
            ! (Both are restored by dom%par = par_ref after the loop.)
            dom%par%log_timestep     = .FALSE.
            dom%par%write_metrics    = .FALSE.

            ! Allow at least n=10 timestep redo iterations. Not strictly
            ! necessary, but potentially helps to get things going safely. 
            dom%par%pc_n_redo  = max(10,par_ref%pc_n_redo)

            ! Set model time to input time 
            call yelmo_set_time(dom,time)

            write(*,*) 
            write(*,*) "Starting equilibration steps, time to run [yrs]: ", time_tot 

            do n = 1, ceiling(time_tot/dt)

                time_now = time + real(n*dt,dp)
                call yelmo_update(dom,time_now)

            end do

            ! Restore original model choices
            dom%par      = par_ref
            dom%tpo%par  = tpo_par_ref
            dom%dyn%par  = dyn_par_ref
            dom%thrm%par = thrm_par_ref
            
            write(*,*) 
            write(*,*) "Equilibration complete."
            write(*,*) 

        end if 

        ! Reset model time back to input time 
        call yelmo_set_time(dom,time)

        return

    end subroutine yelmo_update_equil
    
    subroutine yelmo_init(dom,filename,grid_def,time,load_topo,domain,grid_name,group,outfldr,cnst, &
                          reg,mask_ice,topo_pd,topo_init,prepared,restart)
        ! Initialize a yelmo domain, including the grid itself,
        ! and all sub-components (topo,dyn,mat,therm,bound,data)

        !$ use omp_lib

        implicit none

        type(yelmo_class) :: dom
        character(len=*),  intent(IN) :: filename
        character(len=*),  intent(IN) :: grid_def
        real(dp),          intent(IN) :: time
        logical, optional, intent(IN) :: load_topo
        character(len=*),  intent(IN), optional :: domain
        character(len=*),  intent(IN), optional :: grid_name
        character(len=*),  intent(IN), optional :: group
        character(len=*),  intent(IN), optional :: outfldr   ! Output folder for yelmo-internal files (regions, metrics, timesteps, killed)

        ! Physical constants supplied by the driver. When absent, Yelmo loads its
        ! own from input/yelmo_phys_const.nml as before, which is what the
        ! standalone drivers and the C API rely on. A coupled driver passes its
        ! own record so that every component works from one set of constants.
        type(phys_const_class), intent(IN), optional :: cnst

        ! Boundary fields supplied by a coupled driver that owns the domain
        ! definition. Each one, when present, replaces the matching file read
        ! (reg: the regions of yelmo_masks.regions_group; topo_pd: yelmo_data
        ! pd_topo_*; topo_init: yelmo_init_topo init_topo_*); the processing
        ! that follows is the same. mask_ice is where ice is allowed in the
        ! domain, instead of the mask_ice expressions of yelmo_masks;
        ! yelmo.mask_border is applied on top of it. All on the Yelmo grid.
        type(regions_class), intent(IN), optional :: reg
        integer,  intent(IN), optional :: mask_ice(:,:)
        type(ytopo_input_class), intent(IN), optional :: topo_pd
        type(ytopo_input_class), intent(IN), optional :: topo_init

        ! prepared: the driver's topo_pd and topo_init are already prepared (gaps
        ! filled, englacial lakes removed, thin ice cleaned, bed gradients limited)
        ! and are used as given, without Yelmo's own cleaning. Default .FALSE.
        ! (unchanged behavior). Applies only to the fields supplied by the driver;
        ! a field read from file is still cleaned.
        logical, intent(IN), optional :: prepared

        ! restart: the restart file, in place of yelmo.restart of the par file (a
        ! driver that keeps its own restart sets). "None" starts without one.
        character(len=*), intent(IN), optional :: restart

        ! Local variables
        type(region_mask_class), allocatable :: masks(:)
        integer :: n_threads, k
        character(len=10) :: n_threads_str 
        character(len=32) :: nml_group
        
        ! Make sure we know the namelist group for the yelmo block
        if (present(group)) then
            nml_group = trim(group)
        else
            nml_group = "yelmo"         ! Default parameter block name
        end if

        ! Output folder for files yelmo writes internally (regions, metrics,
        ! timesteps.nc, yelmo_killed.nc).
        ! Defaults to the current working directory; the driver may override it.
        dom%outfldr = ""
        if (present(outfldr)) dom%outfldr = trim(outfldr)

        ! ==== GLOBAL INIT CHECKS ============================================
        
        ! Check openmp status - set global variable to use as a switch 
        yelmo_use_omp = .FALSE. 
        !$ yelmo_use_omp = .TRUE.

        ! Output some information about openmp status 
        if (yelmo_use_omp) then 
            
            n_threads = 1
            !$ n_threads = omp_get_max_threads() 

            write(n_threads_str,"(i10)") n_threads 
            n_threads_str = adjustl(n_threads_str)

            write(*,*) "yelmo_global_init:: openmp is active, Yelmo will run on "//trim(n_threads_str)//" thread(s)."
            
        else 
            
            n_threads = 1
            write(*,*) "yelmo_global_init:: openmp is not active, Yelmo will run on 1 thread."

        end if 

        write(*,*) "yelmo_global_init:: yelmo_log = ", yelmo_log

        ! ==== END GLOBAL INIT CHECKS ============================================


        ! == yelmo == 

        ! Load the default yelmo parameters, then the domain specific parameters
        call yelmo_par_load(dom%par,filename,nml_group,domain,grid_name,restart)

        ! Linear solver backend of the process (all domains must agree)
        call linear_solver_set_backend(dom%par%lin_solver)
        
        ! Define physical constants
        call ybound_define_physical_constants(dom%bnd%c,dom%par%phys_const,domain,grid_name, &
                                             cnst=cnst,cnst_out=dom%bnd%cnst)

        ! Define the grid for the current domain 
        select case(grid_def)

            case("none")
                ! Do nothing - grid has already been defined externally 

            case("name")
                ! Use grid_name to load grid parameters 

                call yelmo_init_grid(dom%grd,dom%par%grid_name)

            case("file")
                ! Load grid information from netcdf file 

                call yelmo_init_grid(dom%grd,dom%par%grid_path,dom%par%grid_name)

            case DEFAULT 

                write(io_unit_err,*) "yelmo_init:: Error: parameter grid_def not recognized: "//trim(grid_def)
                error stop 1

        end select 

        ! Check that grid has been defined properly 
        if (.not. allocated(dom%grd%x)) then 
            write(io_unit_err,*) "yelmo_init:: Error: ygrid has not been properly defined yet."
            write(io_unit_err,*) "(Either use yelmo_init_grid externally with desired grid parameters &
                       &or set grid_def=['name','file'])"
            error stop 1
        end if 

        ! Check that the supplied boundary fields are on the Yelmo grid
        if (present(reg))       call check_input_shape(dom%grd%G%nx,dom%grd%G%ny,"reg",[reg%nx,reg%ny])
        if (present(mask_ice))  call check_input_shape(dom%grd%G%nx,dom%grd%G%ny,"mask_ice",shape(mask_ice))
        if (present(topo_pd))   call check_topo_input(dom%grd%G%nx,dom%grd%G%ny,"topo_pd",topo_pd,need_z_srf=.TRUE.)
        if (present(topo_init)) call check_topo_input(dom%grd%G%nx,dom%grd%G%ny,"topo_init",topo_init,need_z_srf=.FALSE.)

        ! Calculate zeta_aa and zeta_ac 
        call calc_zeta(dom%par%zeta_aa,dom%par%zeta_ac,dom%par%nz_ac,dom%par%nz_aa, &
                                                    dom%par%zeta_scale,dom%par%zeta_exp)

        ! Initialize ytime information here too 
        call ytime_init(dom%time,dom%grd%G%nx,dom%grd%G%ny,dom%par%dt_min,dom%par%pc_eps,dom%outfldr)

        write(*,*) "yelmo_init:: yelmo initialized."
        
        ! == topography ==

        call ytopo_par_load(dom%tpo%par,filename,dom%par%nml_ytopo,dom%par%nml_ycalv,dom%grd%G%nx,dom%grd%G%ny,real(dom%grd%G%dx,wp),init=.TRUE.)

        call ytopo_alloc(dom%tpo%now,dom%tpo%par%nx,dom%tpo%par%ny)
        
        write(*,*) "yelmo_init:: topography initialized."
        
        ! == dynamics == 

        call ydyn_par_load(dom%dyn%par,filename,dom%par%nml_ydyn,dom%par%nml_ytill, &
                            dom%par%zeta_aa,dom%par%zeta_ac,dom%grd%G%nx,dom%grd%G%ny,real(dom%grd%G%dx,wp),init=.TRUE.)

        call ydyn_alloc(dom%dyn%now,dom%dyn%par%nx,dom%dyn%par%ny,dom%dyn%par%nz_aa,dom%dyn%par%nz_ac)
        dom%dyn%par%init_state_set = .FALSE. 

        write(*,*) "yelmo_init:: dynamics initialized."
        
        ! == material == 

        call ymat_par_load(dom%mat%par,filename,dom%par%nml_ymat,dom%par%zeta_aa,dom%par%zeta_ac,dom%grd%G%nx,dom%grd%G%ny,real(dom%grd%G%dx,wp),init=.TRUE.)

        call ymat_alloc(dom%mat%now,dom%mat%par%nx,dom%mat%par%ny,dom%mat%par%nz_aa,dom%mat%par%nz_ac)

        write(*,*) "yelmo_init:: material initialized."

        ! == passive tracers (euler/tracer/elsa) ==

        call ytrc_par_load(dom%trc%par,filename,dom%par%nml_ytrc,dom%par%zeta_aa,dom%par%zeta_ac,dom%grd%G%nx,dom%grd%G%ny,real(dom%grd%G%dx,wp),init=.TRUE.)

        call ytrc_alloc(dom%trc%now,dom%trc%par%nx,dom%trc%par%ny,dom%trc%par%nz_aa,dom%trc%par%n_iso)

        write(*,*) "yelmo_init:: passive tracers initialized."

        ! == thermodynamics == 
        
        call ytherm_par_load(dom%thrm%par,filename,dom%par%nml_ytherm,dom%par%zeta_aa,dom%par%zeta_ac,dom%grd%G%nx,dom%grd%G%ny,real(dom%grd%G%dx,wp),init=.TRUE.)

        call ytherm_alloc(dom%thrm%now,dom%thrm%par%nx,dom%thrm%par%ny,dom%thrm%par%nz_aa,dom%thrm%par%nz_ac,dom%thrm%par%nzr_aa)

        write(*,*) "yelmo_init:: thermodynamics initialized."

        ! === Yelmo IO tables ===
        
        ! Load variable io tables
        call load_var_io_table(dom%io%tpo,"input/yelmo-variables-ytopo.md")
        call load_var_io_table(dom%io%dyn,"input/yelmo-variables-ydyn.md")
        call load_var_io_table(dom%io%mat,"input/yelmo-variables-ymat.md")
        call load_var_io_table(dom%io%trc,"input/yelmo-variables-ytrc.md")
        call load_var_io_table(dom%io%thrm,"input/yelmo-variables-ytherm.md")
        call load_var_io_table(dom%io%hyd,"input/yelmo-variables-yhyd.md")
        call load_var_io_table(dom%io%bnd,"input/yelmo-variables-ybound.md")
        call load_var_io_table(dom%io%dta,"input/yelmo-variables-ydata.md")

        write(*,*) "yelmo_init:: variable io tables loaded."
        
        ! === Ensure consistency with specific parameters ===

        ! For particular case related to eismint,
        ! ensure that bmb is not used in mass conservation or vertical velocity 
        dom%dyn%par%use_bmb = dom%tpo%par%use_bmb

        ! Modify grid boundary treatment according to the experiment parameter 
        select case(trim(dom%par%experiment))

            case("EISMINT")

                dom%tpo%par%boundaries  = "zeros"
                dom%dyn%par%boundaries  = "zeros"
                dom%thrm%par%boundaries = "zeros"

            case("MISMIP3D","MISMIP+") 

                dom%tpo%par%boundaries  = "MISMIP3D"
                dom%dyn%par%boundaries  = "MISMIP3D"
                dom%thrm%par%boundaries = "MISMIP3D"

                ! Consistency check 
                if (trim(dom%tpo%par%solver) .ne. "impl-lis") then 
                    write(io_unit_err,*) "yelmo_init:: Error: the mass conservation solver for MISMIP3D experiments &
                    &must be 'impl-lis' for stability. The 'expl' solver has not yet been designed to &
                    &handle ice advected at the border point nx-1, and thus oscillations can be produced. &
                    &Please set 'solver=impl-lis'."
                    error stop 1
                end if 
            
            case("TROUGH-F17")

                dom%tpo%par%boundaries  = "TROUGH"
                dom%dyn%par%boundaries  = "TROUGH"
                dom%thrm%par%boundaries = "TROUGH"

            case("SLAB","ISMIPHOM","slab","periodic","periodic-xy") 
                ! Periodic boundary conditions in x and y: true wrap with period n,
                ! i.e., X_0 == X_n and X_n+1 == X_1 (no halo/ghost cells)

                dom%tpo%par%boundaries  = "periodic"
                dom%dyn%par%boundaries  = "periodic"
                dom%thrm%par%boundaries = "periodic"
            
            case("periodic-x") 
                ! Periodic boundary conditions in x-direction (true wrap, period nx),
                ! infinite in y-direction
                dom%tpo%par%boundaries  = "periodic-x"
                dom%dyn%par%boundaries  = "periodic-x"
                dom%thrm%par%boundaries = "periodic-x"

            case("periodic-y") 
                ! Periodic boundary conditions in y-direction (true wrap, period ny),
                ! infinite in x-direction
                dom%tpo%par%boundaries  = "periodic-y"
                dom%dyn%par%boundaries  = "periodic-y"
                dom%thrm%par%boundaries = "periodic-y"

            case("infinite")
                ! Set border points equal to interior neighbors

                dom%tpo%par%boundaries  = "infinite"
                dom%dyn%par%boundaries  = "infinite"
                dom%thrm%par%boundaries = "infinite"

            case("MASK_ICE")
                ! Border treatment is driven by bnd%mask_ice; solvers use
                ! "infinite"-style neighbor stencils.

                dom%tpo%par%boundaries  = "mask"
                dom%dyn%par%boundaries  = "mask"
                dom%thrm%par%boundaries = "mask"

            case DEFAULT
                ! zeros by default - safest option

                dom%tpo%par%boundaries  = "zeros"
                dom%dyn%par%boundaries  = "zeros"
                dom%thrm%par%boundaries = "zeros"

        end select 

        ! == hydrology (fasthydrology) ==
        ! (after the boundary treatment is set: its periodic directions are passed on)

        call yhyd_par_load(dom%hyd,filename,dom%par%nml_yhyd,dom%grd%G%nx,dom%grd%G%ny,real(dom%grd%G%dx,wp),real(dom%grd%G%dy,wp),dom%bnd%c, &
                           dom%bnd%cnst,dom%tpo%par%boundaries)

        write(*,*) "yelmo_init:: hydrology initialized."

        ! == boundary == 
        
        ! Allocate the yelmo data objects (arrays, etc)
        call ybound_alloc(dom%bnd,dom%grd%G%nx,dom%grd%G%ny)

        ! Load region/basin masks
        call ybound_load_masks(dom%bnd,filename,dom%par%nml_masks,dom%par%domain,dom%par%grid_name, &
                               dom%grd,dom%tpo%par%boundaries,reg=reg,mask_ice=mask_ice,masks=masks)
        
        ! Treatment of the domain border in mask_ice
        call ybound_define_mask_ice(dom%bnd,dom%par%domain,dom%tpo%par%boundaries,dom%par%mask_border)


        write(*,*) "yelmo_init:: boundary initialized (loaded masks, set ref. topography)."
        
        ! == regions ==

        ! Initialize region: global domain
        ! Writing to file will only take place if user-program calls yelmo_regions_write(),
        ! which uses the flag specified below. The output path comes from dom%outfldr.
        ! The global region covers the whole domain: cells with MASK_ICE_NONE hold no
        ! ice, but the ice removed there (mb_resid) belongs to the mass budget.
        call yelmo_region_init(dom%reg,"global",mask=spread(spread(.TRUE.,1,size(dom%bnd%mask_ice,1)),2,size(dom%bnd%mask_ice,2)), &
                               write_to_file=.TRUE.,outfldr=dom%outfldr)

        ! Regional averaging domains: the named masks of the regions (masks,
        ! mask_<name> of the regions group). A driver may also define them
        ! itself afterwards, e.g.
        ! call yelmo_regions_init(dom,n=2)
        ! call yelmo_region_init(dom%reg(1),"Region1",mask1)
        ! call yelmo_region_init(dom%reg(2),"Region2",mask2)

        call yelmo_regions_init(dom,n=size(masks))
        do k = 1, size(masks)
            call yelmo_region_init(dom%regs(k),trim(masks(k)%name),mask=masks(k)%mask, &
                                   write_to_file=.TRUE.,outfldr=dom%outfldr)
        end do

        
        write(*,*) "yelmo_init:: regions initialized."
        
        ! == data == 
        
        call ydata_par_load(dom%dta%par,filename,dom%par%nml_data,dom%par%domain,dom%par%grid_name,init=.TRUE.)
        call ydata_alloc(dom%dta%pd,dom%grd%G%nx,dom%grd%G%ny,dom%par%nz_aa,dom%dta%par%pd_age_n_iso)

        ! Load data objects (present-day topography as read: yelmo_init_topo
        ! applies mask_ice to it and sets the reference topography)
        call ydata_load(dom%dta,dom%bnd,filename,dom%tpo%par%grad_lim_zb,real(dom%grd%G%dx,wp),dom%tpo%par%boundaries,group=dom%par%nml_init_topo, &
                        topo_pd=topo_pd,prepared=prepared)

        write(*,*) "yelmo_init:: data intialized (loaded data if desired)."
        
        ! == topography ==

        ! Determine how to manage initial topography (H_ice,z_bed)
        call yelmo_init_topo(dom,filename,dom%par%nml_init_topo,time,load_topo,topo_init=topo_init,prepared=prepared)

        write(*,*) "yelmo_init:: topo intialized (loaded data if desired)."

        ! Static till fields, from the final reference bed and basins
        ! (cf_ref = ytill.cf_ref; a driver may set its own after yelmo_init)
        call ydyn_till_init(dom%dyn,dom%bnd)
        
        write(*,*) 
        write(*,*) "yelmo_init:: Initialization complete for domain: "// &
                   trim(dom%par%domain) 

        if (dom%par%log_timestep) then 
            ! Timestep file 
            call yelmo_timestep_write_init(dom%time%log_timestep_file,time,real(dom%grd%G%x,wp),real(dom%grd%G%y,wp),dom%par%pc_eps)
            call yelmo_timestep_write(dom%time%log_timestep_file,time,0.0_wp,0.0_wp,dom%time%pc_dt(1), &
                            dom%time%pc_eta(1),dom%time%pc_tau_masked,0.0_wp,0.0_wp,0.0_wp,dom%dyn%par%ssa_iter_now,0, &
                            0,0,dom%dyn%par%ssa_lim_n,0,0)
        end if 

        return

    end subroutine yelmo_init

    subroutine yelmo_init_topo(dom,filename,group,time,load_topo,topo_init,prepared)
        ! This subroutine is the first step to intializing 
        ! the state variables. It initializes only the topography
        ! to facilitate calculation of boundary variables (eg, T_srf),
        ! which should be initialized externally afterwards.
        ! The state variables are either calculated directly or
        ! loaded from a restart file. 
            
        implicit none 

        type(yelmo_class), intent(INOUT) :: dom
        character(len=*),  intent(IN)    :: filename
        character(len=*),  intent(IN)    :: group       ! Usually "yelmo_init_topo"
        real(dp),          intent(IN)    :: time 
        logical, optional, intent(IN)    :: load_topo 
        type(ytopo_input_class), optional, intent(IN) :: topo_init  ! Supplied by the driver (replaces init_topo_path)
        logical,                 optional, intent(IN) :: prepared   ! topo_init is already prepared: use as given, skip the cleaning

        ! Local variables 
        logical :: init_topo_load 
        logical :: skip_clean
        character(len=1028) :: init_topo_path
        character(len=56)   :: init_topo_names(4)
        integer             :: init_topo_state
        real(wp)            :: z_bed_f_sd 
        real(wp)            :: smooth_H_ice
        real(wp)            :: smooth_z_bed
        logical             :: has_sd, has_srf

        real(wp), allocatable :: H_ice(:,:) 
        real(wp), allocatable :: z_bed(:,:) 
        real(wp), allocatable :: z_bed_sd(:,:) 
        real(wp), allocatable :: z_srf(:,:) 

        real(wp), allocatable :: dzb(:,:)
        real(wp), allocatable :: dzb_restart(:,:)
        logical,  allocatable :: mask_cf(:,:)
        
        ! Local copies of tpo and bnd and tme
        type(ytopo_class)  :: tpo_restart 
        type(ybound_class) :: bnd_restart 
        type(ytime_class)  :: tme_restart 

        ! Allocate local arrays
        allocate(H_ice(dom%grd%G%nx,dom%grd%G%ny))
        allocate(z_bed(dom%grd%G%nx,dom%grd%G%ny))
        allocate(z_bed_sd(dom%grd%G%nx,dom%grd%G%ny))
        allocate(z_srf(dom%grd%G%nx,dom%grd%G%ny))
        allocate(dzb(dom%grd%G%nx,dom%grd%G%ny))
        allocate(dzb_restart(dom%grd%G%nx,dom%grd%G%ny))
        allocate(mask_cf(dom%grd%G%nx,dom%grd%G%ny))
        
        ! Set to zero to start 
        H_ice    = 0.0_wp 
        z_bed    = 0.0_wp 
        z_bed_sd = 0.0_wp 
        z_srf    = 0.0_wp 

        ! Step 1: load topography variables from a file, if desired.
        ! Manipulate in local arrays, then store in the main dom object. 

        ! Load parameters related to topography initiaization
        block
            character(len=*), parameter :: def_file       = "input/yelmo_defaults.nml"
            character(len=*), parameter :: def_init_topo  = "yelmo_init_topo"

            call nml_validate(filename,def_file,group,defaults_group=def_init_topo)

            call nml_read(filename,group,"init_topo_load",  init_topo_load,  defaults_file=def_file,defaults_group=def_init_topo)
            call nml_read(filename,group,"init_topo_path",  init_topo_path,  defaults_file=def_file,defaults_group=def_init_topo)
            call nml_read(filename,group,"init_topo_names", init_topo_names, defaults_file=def_file,defaults_group=def_init_topo)
            call nml_read(filename,group,"init_topo_state", init_topo_state, defaults_file=def_file,defaults_group=def_init_topo)
            call nml_read(filename,group,"z_bed_f_sd",      z_bed_f_sd,      defaults_file=def_file,defaults_group=def_init_topo)
            call nml_read(filename,group,"smooth_H_ice",    smooth_H_ice,    defaults_file=def_file,defaults_group=def_init_topo)
            call nml_read(filename,group,"smooth_z_bed",    smooth_z_bed,    defaults_file=def_file,defaults_group=def_init_topo)
        end block

        call yelmo_parse_path(init_topo_path,dom%par%domain,dom%par%grid_name)
            
        ! Override parameter choice if command-line argument present 
        if (present(load_topo)) init_topo_load = load_topo 

        ! Topography supplied by the driver is always used
        if (present(topo_init)) init_topo_load = .TRUE.

        if (init_topo_load) then

            if (present(topo_init)) then

                H_ice = topo_init%H_ice
                z_bed = topo_init%z_bed

                has_sd = allocated(topo_init%z_bed_sd)
                if (has_sd) z_bed_sd = topo_init%z_bed_sd

                has_srf = allocated(topo_init%z_srf)
                if (has_srf) z_srf = topo_init%z_srf

            else
                ! =========================================
                ! Load topography data from netcdf file

                call yelmo_check_file("yelmo_init_topo","init_topo_path",init_topo_path)

                call nc_read(init_topo_path,init_topo_names(1), H_ice, missing_value=mv)
                call nc_read(init_topo_path,init_topo_names(2), z_bed, missing_value=mv)

                has_sd = (trim(init_topo_names(3)) .ne. ""     .and. &
                          trim(init_topo_names(3)) .ne. "none" .and. &
                          trim(init_topo_names(3)) .ne. "None")
                if (has_sd) call nc_read(init_topo_path,init_topo_names(3),z_bed_sd,missing_value=mv)

                ! If desired and available, read surface elevation field
                ! too, in order to correct for englacial lakes.
                has_srf = (trim(init_topo_names(4)) .ne. ""     .and. &
                           trim(init_topo_names(4)) .ne. "none" .and. &
                           trim(init_topo_names(4)) .ne. "None")
                if (has_srf) call nc_read(init_topo_path,init_topo_names(4),z_srf,missing_value=mv)

            end if

            ! Topography supplied by the driver and flagged as prepared is used
            ! as given. A field read from file is always cleaned.
            skip_clean = .FALSE.
            if (present(prepared)) skip_clean = prepared .and. present(topo_init)

            if (skip_clean) then
                write(*,*) "yelmo_init_topo:: prepared topo_init used as given: cleaning skipped."
            else
                if (present(prepared)) then
                    if (prepared) write(*,*) "yelmo_init_topo:: prepared, but topography read from file: cleaning applied."
                end if

                ! Fill the gaps of the dataset (e.g. outside its coverage)
                call ydata_fill_topo_gaps(H_ice,z_bed,z_srf,z_bed_sd,dom%bnd%c%rho_ice,dom%bnd%c%rho_sw)

                ! Apply scaling to adjust z_bed depending on standard deviation
                if (has_sd) z_bed = z_bed + z_bed_f_sd*z_bed_sd

                if (has_srf) then
                    ! Correct for englacial lakes

                    ! Note: this routine uses z_sl, that is likely still set to zero
                    ! here. This routine is mainly for fixing present-day datasets,
                    ! so this is probably ok.
                    call remove_englacial_lakes(H_ice,z_bed,z_srf,dom%bnd%z_sl,dom%bnd%c%rho_ice,dom%bnd%c%rho_sw)

                    write(*,*) "yelmo_init_topo:: removed englacial lakes."

                end if

                ! Smooth ice thickness field, if desired 
                if (smooth_H_ice .ge. 1.0_wp) then 
                    call smooth_gauss_2D(H_ice,dx=real(dom%grd%G%dx,wp),f_sigma=smooth_H_ice)
                end if 

                ! Clean up ice thickness field 
                where (H_ice .lt. 0.1_wp) H_ice = 0.0_wp 
                where (H_ice .ge. 0.1_wp .and. H_ice .lt. 10.0_wp) H_ice = 10.0_wp 

                ! Smooth z_bed field, if desired 
                if (smooth_z_bed .ge. 1.0_wp) then 
                    call smooth_gauss_2D(z_bed,dx=real(dom%grd%G%dx,wp),f_sigma=smooth_z_bed)
                end if 

                ! Adjust bedrock topography and ice thickness for smoothness
                call adjust_topography_gradients(z_bed,H_ice,dom%tpo%par%grad_lim_zb,real(dom%grd%G%dx,wp),dom%tpo%par%boundaries)

            end if

            ! Additionally modify initial topographic state 
            select case(init_topo_state)

                case(0) 

                    ! Pass, use topography as loaded 

                case(1) 
                    ! Remove ice, but do not adjust bedrock 

                    H_ice = 0.0_wp 

                case(2)
                    ! Remove ice, set bedrock to isostatically rebounded state 

                    z_bed = z_bed + (dom%bnd%c%rho_ice/dom%bnd%c%rho_a)*H_ice
                    H_ice = 0.0_wp

                case DEFAULT 

                    write(io_unit_err,*) "yelmo_init_topo:: Error: init_topo_state choice not recognized."
                    write(io_unit_err,*) "init_topo_state = ", init_topo_state 
                    error stop 1

            end select

            ! Store in Yelmo object 
            dom%tpo%now%H_ice = H_ice 
            dom%bnd%z_bed     = z_bed 
            dom%bnd%z_bed_sd  = z_bed_sd 

        end if

        ! Final mask_ice and reference topography, before the restart is read so
        ! that they are the same with and without one. Keep only the dynamic cells
        ! connected to the ice sheet (yelmo_masks.dynamic_connected), from the
        ! present-day ice as read, else the initial ice; then delete the
        ! present-day ice where it is not allowed.
        call ybound_mask_ice_connected(dom%bnd,filename,dom%par%nml_masks,dom%dta%pd%H_ice,dom%tpo%now%H_ice, &
                                       dom%tpo%par%boundaries)
        call ydata_mask_pd_topo(dom%dta,dom%bnd,real(dom%grd%G%dx,wp))

        ! Set H_ice_ref and z_bed_ref to present-day ice thickness by default 
        dom%bnd%H_ice_ref = dom%dta%pd%H_ice 
        dom%bnd%z_bed_ref = dom%dta%pd%z_bed

        if (init_topo_load) then

            ! Finally, calculate and apply all additional (generally artificial) ice thickness adjustments
            ! Set minimum ice thickness to 1m for safety to start. The thickness is taken
            ! at face value here (H_eff = H_ice, no subgrid front cells yet).
            mask_cf = .FALSE.
            call calc_G_boundaries(dom%tpo%now%mb_resid,dom%tpo%now%H_ice,dom%tpo%now%H_ice,mask_cf,dom%tpo%now%f_grnd, &
                                                dom%dyn%now%uxy_b,dom%bnd%mask_ice,dom%tpo%par%boundaries,dom%bnd%H_ice_ref, &
                                                H_min_flt=1.0_wp,H_min_grnd=1.0_wp,tau=0.0_wp,dt=1.0_wp)
            ! Apply rate and update ice thickness
            call apply_tendency(dom%tpo%now%H_ice,dom%tpo%now%mb_resid,dt=1.0_wp,label="init")
        end if 

        ! Step 2: load topo and bnd variables from a restart file if desired 
        ! Store fields in temporary objects and determine which fields to pass
        ! to the main dom object.

        if (dom%par%use_restart) then 
            ! Load variables from a restart file. Note: this will
            ! overwrite all information stored in yelmo object from above.

            ! Intialize tpo and bnd and tme objects locally 
            tpo_restart = dom%tpo 
            bnd_restart = dom%bnd 
            tme_restart = dom%time 

            call yelmo_restart_read_topo_bnd(tpo_restart,bnd_restart,tme_restart,dom%par%restart_interpolated, &
                                             dom%grd,dom%par%domain,dom%par%grid_name,dom%par%restart,time)
            ! Now determine which values should be used from restart.
            ! Replace fields in restart objects that should not be used. 

            if (.not. dom%par%restart_H_ice) then 
                ! Use field from default initialization
                tpo_restart%now%H_ice = dom%tpo%now%H_ice

                write(*,*) "yelmo_init_topo: H_ice taken from input file, not restart file."
                write(*,*) "yelmo.restart: ", trim(dom%par%restart)
                write(*,*) "yelmo_init_topo.init_topo_path: ", trim(init_topo_path)
            end if 

            if ( (.not. dom%par%restart_z_bed) .or. dom%par%restart_interpolated .eq. 1) then 
                ! Use fields from default initialization, but make sure the current
                ! state of isostatic rebound is well represented. 

                ! Determine isostatic offset in each case 
                dzb         = dom%bnd%z_bed - dom%bnd%z_bed_ref 
                dzb_restart = bnd_restart%z_bed - bnd_restart%z_bed_ref 
                
                ! Set the restart field equal to that loaded via parameters but offset
                ! with the correct offset from the restart file.

                ! Modify main z_bed object to account for isostatic uplift of restart field
                dom%bnd%z_bed = dom%bnd%z_bed - dzb + dzb_restart
                
                ! Determine remaining differences between (z_bed from parameters)
                ! and (z_bed from restart file) - these differences should be equivalent
                ! to the high resolution information not contained in the low-to-high
                ! resolution field from the restart file. 
                bnd_restart%z_bed_corr = dom%bnd%z_bed - bnd_restart%z_bed
                bnd_restart%restart_relax_init = time
                
                if (dom%par%restart_relax .eq. 0.0) then
                    ! Impose high resolution changes to new topography directly

                    bnd_restart%z_bed       = dom%bnd%z_bed
                    bnd_restart%dzbdt_corr  = 0.0 

                    ! Shift the previous-call bedrock by the same correction, so the
                    ! first dz_bed_dt after the restart keeps the restart's rate
                    ! instead of counting this one-off correction as bedrock motion.
                    bnd_restart%z_bed_n     = bnd_restart%z_bed_n + bnd_restart%z_bed_corr
                else 

                    ! Calculate the desired rate of change based on relaxation time
                    bnd_restart%dzbdt_corr  = bnd_restart%z_bed_corr / dom%par%restart_relax

                    ! Note, now, do nothing: do not modify bnd_restart%z_bed.
                    ! So, to start with, the bedrock topography will still be fully
                    ! consistent with the simulation being loaded from the restart file. 
                    ! (z_bed_n from the restart stays consistent with z_bed.)
                    ! Pass dzbdt_corr to isostasy routine to slow incorporate
                    ! high-resolution information after initializing all other fields. 
                
                end if 

                ! Finally, store the variability field loaded from parameter choices too
                bnd_restart%z_bed_sd = dom%bnd%z_bed_sd

                write(*,*) "yelmo_init_topo: z_bed taken from input file, not restart file. But it has been &
                            &corrected to reflect isostatic offset from z_bed_ref in restart file."
                write(*,*) "yelmo.restart: ", trim(dom%par%restart)
                write(*,*) "yelmo_init_topo.init_topo_path: ", trim(init_topo_path)

                
            end if

            ! Replace several boundary fields like masks from the main dom object that 
            ! were loaded via parameter file choices. These should not be loaded 
            ! from the restart file, especially if the restart file was at, e.g., 
            ! a lower resolution 
            bnd_restart%mask_ice    = dom%bnd%mask_ice
            bnd_restart%calv_mask   = dom%bnd%calv_mask
            bnd_restart%H_ice_ref   = dom%bnd%H_ice_ref
            bnd_restart%z_bed_ref   = dom%bnd%z_bed_ref
            bnd_restart%tau_relax   = dom%bnd%tau_relax

            bnd_restart%basins      = dom%bnd%basins 
            bnd_restart%basin_mask  = dom%bnd%basin_mask 
            bnd_restart%regions     = dom%bnd%regions 
            bnd_restart%mask_rmse   = dom%bnd%mask_rmse
            
            ! Finally populate the main dom object with the desired restart fields
            dom%tpo  = tpo_restart 
            dom%bnd  = bnd_restart 
            dom%time = tme_restart

            ! And ensure pc is already active
            dom%time%pc_active = .TRUE. 

        end if 

        ! Step 3: update remaining topogaphic info to be consistent with initial fields 
        ! Here several fields in ytopo will be overwritten and topo will be fully consistent with itself.

        ! Run topo and masks to make sure all fields are synchronized (masks, etc)
        ! Note: thermodynamic state has not been loaded yet, so mask_bed produced here
        ! will not contain regions of temperate ice. masks should be updated again
        ! after loaded remaining fields. A restored mass balance is kept (see restart_mb_kept).
        call calc_ytopo_pc(dom%tpo,dom%dyn,dom%mat,dom%thrm,dom%bnd,time,topo_fixed=.TRUE.,pc_step="none", &
                        use_H_pred=dom%par%pc_use_H_pred,diag_mb=(.not. restart_mb_kept(dom%par)))

        ! Update regional calculations (for entire domain and subdomains)
        call yelmo_regions_update(dom)

        ! Summary for log file: 

        write(*,*) "yelmo_init_topo:: range(z_bed):     ", minval(dom%bnd%z_bed),     maxval(dom%bnd%z_bed)
        write(*,*) "yelmo_init_topo:: range(z_bed_sd):  ", minval(dom%bnd%z_bed_sd),  maxval(dom%bnd%z_bed_sd)
        write(*,*) "yelmo_init_topo:: range(H_ice):     ", minval(dom%tpo%now%H_ice), maxval(dom%tpo%now%H_ice) 
        write(*,*) "yelmo_init_topo:: scaling fac z_bed_f_sd: ", z_bed_f_sd  
        
        ! ajr: diagnostics!!
        !call yelmo_restart_write(dom,"./yelmo_check_z_bed.nc",time=0.0_wp,init=.TRUE.)
        !stop 

        ! Finally lets initialize the LSF mask, if not restarting
        if (.not. dom%par%use_restart) then
            call LSFinit(dom%tpo%now%lsf,dom%tpo%now%H_ice,dom%bnd%z_bed,dom%bnd%z_sl,dom%tpo%par%dx)
        end if

        return 

    end subroutine yelmo_init_topo

    subroutine check_input_shape(nx,ny,name,shp)
        ! Stop unless a field supplied to yelmo_init is on the Yelmo grid.

        implicit none

        integer,          intent(IN) :: nx, ny
        character(len=*), intent(IN) :: name
        integer,          intent(IN) :: shp(2)

        if (shp(1) .ne. nx .or. shp(2) .ne. ny) then
            write(io_unit_err,*) "yelmo_init:: Error: "//trim(name)//" is not on the Yelmo grid."
            write(io_unit_err,*) "shape("//trim(name)//") = ", shp, ", grid: ", nx, ny
            error stop 1
        end if

        return

    end subroutine check_input_shape

    subroutine check_topo_input(nx,ny,name,topo,need_z_srf)
        ! Stop unless topography supplied to yelmo_init has the required
        ! fields, all on the Yelmo grid.

        implicit none

        integer,                 intent(IN) :: nx, ny
        character(len=*),        intent(IN) :: name
        type(ytopo_input_class), intent(IN) :: topo
        logical,                 intent(IN) :: need_z_srf

        if (.not. allocated(topo%H_ice) .or. .not. allocated(topo%z_bed)) then
            write(io_unit_err,*) "yelmo_init:: Error: "//trim(name)//" needs H_ice and z_bed."
            error stop 1
        end if
        if (need_z_srf .and. .not. allocated(topo%z_srf)) then
            write(io_unit_err,*) "yelmo_init:: Error: "//trim(name)//" needs z_srf."
            error stop 1
        end if

        call check_input_shape(nx,ny,trim(name)//"%H_ice",shape(topo%H_ice))
        call check_input_shape(nx,ny,trim(name)//"%z_bed",shape(topo%z_bed))
        if (allocated(topo%z_bed_sd)) call check_input_shape(nx,ny,trim(name)//"%z_bed_sd",shape(topo%z_bed_sd))
        if (allocated(topo%z_srf))    call check_input_shape(nx,ny,trim(name)//"%z_srf",shape(topo%z_srf))

        return

    end subroutine check_topo_input

    subroutine yelmo_update_z_bed_restart_rate(dom,time)
        
        implicit none 

        type(yelmo_class), intent(INOUT) :: dom 
        real(dp), intent(IN) :: time 

        ! Local variables
        real(dp) :: time_elapsed 

        time_elapsed = time - dom%bnd%restart_relax_init

        if (time_elapsed .gt. dom%par%restart_relax) then 
            dom%bnd%dzbdt_corr = 0.0 
        end if 

        if (maxval(abs(dom%bnd%dzbdt_corr)) .gt. 0.0) then 
            write(*,*) "restart z_bed_corr rate: ", time, time_elapsed, &
                                        minval(dom%bnd%dzbdt_corr), maxval(dom%bnd%dzbdt_corr)
        end if 

        return

    end subroutine yelmo_update_z_bed_restart_rate

    subroutine yelmo_init_state(dom,time,thrm_method,T_ice)
        ! This subroutine is the second step to intializing 
        ! the state variables. It initializes ice temperatures,
        ! material properties and dynamics. It is called after the topography
        ! has already been loaded and the boundary variables (eg: T_srf,smb,Q_geo)
        ! are already initialized externally.
        ! The state variables are either calculated directly or
        ! loaded from a restart file. 
        ! thrm_method: "linear", "robin", "robin-cold", or "prescribed", which
        ! takes the ice temperature from T_ice (on the Yelmo grid, see
        ! yelmo_remap / yelmo_read_remap to map a field from another source),
        ! capped at the pressure melting point.
            
        implicit none 

        type(yelmo_class), intent(INOUT) :: dom
        real(dp),          intent(IN)    :: time  
        character(len=*),  intent(IN)    :: thrm_method 
        real(wp),          intent(IN), optional :: T_ice(:,:,:)    ! [K] thrm_method="prescribed"

        ! Local variables 
        integer :: q 
        character(len=256) :: dom_thrm_method 
        character(len=256) :: dom_thrm_rock_method 
        
        ! Initialize variables

        ! Seed fasthydrology's state from current topo / boundary fields.
        ! Done unconditionally: on a restart, yelmo_restart_init then
        ! overwrites the seed with the hydrology state of the restart file.
        call yhyd_init_state(dom%hyd,dom%bnd,dom%tpo,time)

        if (dom%par%use_restart) then
            ! Load the model state from a restart file

            call yelmo_restart_init(dom,trim(dom%par%restart),time)

        else

            ! Consistency check 
            if (trim(thrm_method) .ne. "linear" .and. trim(thrm_method) .ne. "robin" &
                .and. trim(thrm_method) .ne. "robin-cold" .and. trim(thrm_method) .ne. "prescribed") then 
                write(io_unit_err,*) "yelmo_init_state:: Error: temperature initialization must be &
                           &'linear', 'robin', 'robin-cold' or 'prescribed' in order to properly prescribe &
                           &initial temperatures."
                error stop 1
            end if

            if (trim(thrm_method) .eq. "prescribed") then
                if (.not. present(T_ice)) then
                    write(io_unit_err,*) "yelmo_init_state:: Error: thrm_method='prescribed' requires T_ice."
                    error stop 1
                end if
                if (any(shape(T_ice) .ne. shape(dom%thrm%now%T_ice))) then
                    write(io_unit_err,*) "yelmo_init_state:: Error: T_ice must be on the Yelmo grid &
                               &(nx,ny,nz_aa): ", shape(dom%thrm%now%T_ice), ", got: ", shape(T_ice)
                    error stop 1
                end if
                dom%thrm%now%T_ice = T_ice
            end if
            
            ! Store original model choices locally 
            dom_thrm_method      = dom%thrm%par%method 
            dom_thrm_rock_method = dom%thrm%par%rock_method 

            ! Impose initialization choices 
            dom%thrm%par%method      = thrm_method 
            dom%thrm%par%rock_method = "equil" 

            ! Run topo and masks to make sure all fields are synchronized (masks, etc)
            call calc_ytopo_pc(dom%tpo,dom%dyn,dom%mat,dom%thrm,dom%bnd,time,topo_fixed=.TRUE.,pc_step="none",use_H_pred=dom%par%pc_use_H_pred)

            ! Calculate initial thermodynamic information
            dom%thrm%par%time = time - dom%par%dt_min
            call calc_ytherm(dom%thrm,dom%tpo,dom%dyn,dom%mat,dom%bnd,dom%hyd,time)

            ! Initial basal hydrology step (fasthydrology), mirroring ytherm.
            call calc_yhyd(dom%hyd,dom%tpo,dom%dyn,dom%mat,dom%thrm,dom%bnd,time)

            ! Calculate material information (with no dynamics)

            dom%mat%par%time     = time - dom%par%dt_min

            call calc_ymat(dom%mat,dom%tpo,dom%dyn,dom%thrm,dom%bnd,time)

            ! Initialize the passive-tracer backends (needs H_ice) and take a first step
            dom%trc%par%time = time - dom%par%dt_min
            call ytrc_init(dom%trc,dom%grd,time,dom%tpo%now%H_ice)
            call calc_ytrc(dom%trc,dom%tpo,dom%dyn,dom%thrm,dom%bnd,dom%grd,time)

            ! Calculate initial dynamic state
            ! (normally dynamics is called right after topo, but it needs thermodynamic information,
            ! thus here it is called after initializing ytherm and ymat variables)

            ! beta_method=-1 (beta imposed externally): impose a high beta value
            ! in case it hasn't been initialized. With ytill.method=-1, cb_ref is
            ! not given a fallback value: calc_ydyn stops if it was not set.
            if (dom%dyn%par%beta_method .eq. -1 .and. maxval(dom%dyn%now%beta) .eq. 0.0_wp) then
                dom%dyn%now%beta   = 1e5
            end if

            call calc_ydyn(dom%dyn,dom%tpo,dom%mat,dom%thrm,dom%bnd,dom%hyd,time)

            ! No previous velocity solution exists yet, so the initial
            ! solution also serves as the previous one (see pc_filter_vel)
            dom%dyn%now%ux_bar_prev = dom%dyn%now%ux_bar
            dom%dyn%now%uy_bar_prev = dom%dyn%now%uy_bar

            ! Calculate material information again with updated dynamics
        
            call calc_ymat(dom%mat,dom%tpo,dom%dyn,dom%thrm,dom%bnd,time)

            ! Restore original model choices 
            ! Impose initialization choices 
            dom%thrm%par%method      = dom_thrm_method 
            dom%thrm%par%rock_method = dom_thrm_rock_method

        end if 

        ! Re-run topo again to make sure all fields are synchronized (masks, etc),
        ! keeping a restored mass balance (see restart_mb_kept)
        call calc_ytopo_pc(dom%tpo,dom%dyn,dom%mat,dom%thrm,dom%bnd,time,topo_fixed=.TRUE.,pc_step="none", &
                        use_H_pred=dom%par%pc_use_H_pred,diag_mb=(.not. restart_mb_kept(dom%par)))

        ! Update regional calculations (for entire domain and subdomains)
        call yelmo_regions_update(dom)

        return

    end subroutine yelmo_init_state

    subroutine yelmo_restart_init(dom,filename,time)
        ! Load the model state from a restart file: the restart fields, an
        ! active predictor-corrector, and the passive-tracer backends from
        ! their sidecar files (euler's t_dep_euler is in the restart fields;
        ! elsa reloads its layer stack unless ytrc.elsa_restart = False; tracer
        ! cold-starts). Used by yelmo_init_state on a restart, and by coupled
        ! drivers that restart from their own restart bundles.

        implicit none

        type(yelmo_class), intent(INOUT) :: dom
        character(len=*),  intent(IN)    :: filename
        real(dp),          intent(IN)    :: time

        call yelmo_restart_read(dom,trim(filename),time)

        ! Static till fields, from the reference bed and basins of the restart
        ! (a driver may have read them with yelmo_restart_read_topo_bnd); cf_ref
        ! is not read from the restart, a driver with its own sets it again
        call ydyn_till_init(dom%dyn,dom%bnd)

        dom%time%pc_active = .TRUE.

        dom%trc%par%time = time
        call ytrc_init(dom%trc,dom%grd,time,dom%tpo%now%H_ice,restart=trim(filename))

        return

    end subroutine yelmo_restart_init

    logical function restart_mb_kept(par)
        ! Do the initialization syncs keep the mass balance (smb, bmb, fmb, dmb)
        ! restored from a restart? Yes when the restart state is used as written
        ! (same grid, its H_ice and z_bed): they are the rates of the step the
        ! restart was written at, which a coupled driver hands on before the first
        ! update. Otherwise they are diagnosed from the current forcing.

        implicit none

        type(yelmo_param_class), intent(IN) :: par

        restart_mb_kept = .FALSE.
        if (par%use_restart) restart_mb_kept = (par%restart_interpolated .eq. 0 .and. &
                                                par%restart_H_ice .and. par%restart_z_bed)

    end function restart_mb_kept

    subroutine yelmo_par_load(par,filename,group,domain,grid_name,restart)

        type(yelmo_param_class), intent(OUT) :: par
        character(len=*),        intent(IN)  :: filename
        character(len=*),        intent(IN)  :: group               ! Usually "yelmo"
        character(len=*),        intent(IN), optional :: domain
        character(len=*),        intent(IN), optional :: grid_name
        character(len=*),        intent(IN), optional :: restart    ! In place of yelmo.restart

        character(len=*), parameter :: def_file  = "input/yelmo_defaults.nml"
        character(len=*), parameter :: def_yelmo = "yelmo"

        write(*,*) "yelmo_par_load:: defaults file = ", def_file

        call nml_validate(filename,def_file,group,defaults_group=def_yelmo)

        call nml_read(filename,group,"domain",        par%domain,        defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"grid_name",     par%grid_name,     defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"grid_path",     par%grid_path,     defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"phys_const",    par%phys_const,    defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"experiment",    par%experiment,    defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"mask_border",   par%mask_border,   defaults_file=def_file,defaults_group=def_yelmo)

        call nml_read(filename,group,"nml_ytopo",     par%nml_ytopo,     defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"nml_ycalv",     par%nml_ycalv,     defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"nml_ydyn",      par%nml_ydyn,      defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"nml_ytill",     par%nml_ytill,     defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"nml_ymat",      par%nml_ymat,      defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"nml_ytrc",      par%nml_ytrc,      defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"nml_ytherm",    par%nml_ytherm,    defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"nml_yhyd",      par%nml_yhyd,      defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"nml_masks",     par%nml_masks,     defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"nml_init_topo", par%nml_init_topo, defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"nml_data",      par%nml_data,      defaults_file=def_file,defaults_group=def_yelmo)

        call nml_read(filename,group,"restart",       par%restart,       defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"restart_z_bed", par%restart_z_bed, defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"restart_H_ice", par%restart_H_ice, defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"restart_relax", par%restart_relax, defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"log_timestep",  par%log_timestep,  defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"log_mb_check",  par%log_mb_check,  defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"disable_kill",  par%disable_kill,  defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"lin_solver",    par%lin_solver,    defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"zeta_scale",    par%zeta_scale,    defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"zeta_exp",      par%zeta_exp,      defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"nz_aa",         par%nz_aa,         defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"dt_method",     par%dt_method,     defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"dt_min",        par%dt_min,        defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"cfl_max",       par%cfl_max,       defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"pc_method",     par%pc_method,     defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"pc_controller", par%pc_controller, defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"pc_use_H_pred", par%pc_use_H_pred, defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"pc_filter_vel", par%pc_filter_vel, defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"pc_n_redo",     par%pc_n_redo,     defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"pc_tol",        par%pc_tol,        defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"pc_eps",        par%pc_eps,        defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"pc_cfl_max",    par%pc_cfl_max,    defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"pc_rho_max",    par%pc_rho_max,    defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"pc_eta_H_min",  par%pc_eta_H_min,  defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"pc_eta_u_min",  par%pc_eta_u_min,  defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"pc_eta_trim",   par%pc_eta_trim,   defaults_file=def_file,defaults_group=def_yelmo)

        call nml_read(filename,group,"write_metrics",    par%write_metrics,    defaults_file=def_file,defaults_group=def_yelmo)
        call nml_read(filename,group,"write_metrics_dt", par%write_metrics_dt, defaults_file=def_file,defaults_group=def_yelmo)

        ! Overwrite parameter values with argument definitions if available
        if (present(domain))     par%domain    = trim(domain)
        if (present(grid_name))  par%grid_name = trim(grid_name)
        if (present(restart))    par%restart   = trim(restart)

        ! The schema in input/yelmo_defaults.nml leaves domain (and grid_name)
        ! as "None" so a user par file that forgets to set them fails loudly
        ! here instead of later, during a netcdf open with a nonsensical path.
        ! grid_name is intentionally not required: some configurations
        ! (benchmarks, idealized tests) run without a named grid.
        if (trim(par%domain) == "None") then
            write(io_unit_err,*) ""
            write(io_unit_err,*) "yelmo_par_load:: Error: yelmo.domain is not set."
            write(io_unit_err,*) "  Set 'domain' in the user par file (group ", trim(group), ")"
            write(io_unit_err,*) "  or pass it as an argument to yelmo_init."
            write(io_unit_err,*) "  Currently: domain    = '", trim(par%domain),    "'"
            write(io_unit_err,*) "             grid_name = '", trim(par%grid_name), "'"
            error stop 1
        end if

        ! Parse filenames with grid information
        call yelmo_parse_path(par%grid_path,par%domain,par%grid_name)
        call yelmo_parse_path(par%restart,par%domain,par%grid_name)

        ! dt_min must be greater than zero 
        if (par%dt_min .le. 0.0_wp) then 
            write(*,*) "yelmo_par_load:: dt_min must be greater than zero."
            write(*,*) "dt_min = ", par%dt_min 
            error stop 1
        end if 

        ! Set restart flag based on 'restart' parameter 
        if (trim(par%restart) .eq. "None" .or. &
            trim(par%restart) .eq. "none" .or. &
            trim(par%restart) .eq. "no") then 
            par%use_restart = .FALSE. 
        else 
            par%use_restart = .TRUE. 
        end if 

        if (par%pc_eps .gt. par%pc_tol) then
            write(io_unit_err,*) "yelmo_par_load:: error: pc_eps must not exceed pc_tol."
            write(io_unit_err,*) trim(filename), " : ", trim(group)
            write(io_unit_err,*) "pc_eps, pc_tol: ", par%pc_eps, par%pc_tol
            error stop 1
        end if

        ! Enum-string validation
        call yelmo_check_enum(group,"zeta_scale",    par%zeta_scale,    "linear|exp|tanh|exp-inv")
        call yelmo_check_enum(group,"lin_solver",    par%lin_solver,    "native|lis")
        call yelmo_check_enum(group,"pc_method",     par%pc_method,     "FE-SBE|AB-SAM|HEUN")
        call yelmo_check_enum(group,"pc_controller", par%pc_controller, "PI42|H312b|H312PID|H321PID|PID1")
        ! experiment: the values handled in yelmo_init (boundary treatment); "None" gives "zeros"
        call yelmo_check_enum(group,"experiment",    par%experiment,    &
                "None|EISMINT|MISMIP3D|MISMIP+|TROUGH-F17|SLAB|ISMIPHOM|slab|periodic|periodic-xy|periodic-x|periodic-y|infinite|MASK_ICE")

        ! Range checks
        if (par%cfl_max .le. 0.0_wp .or. par%cfl_max .gt. 1.0_wp) then
            write(io_unit_err,*) "yelmo_par_load:: error: cfl_max must be in (0,1]; got ", par%cfl_max
            error stop 1
        end if
        if (par%pc_cfl_max .le. 0.0_wp .or. par%pc_cfl_max .gt. 1.0_wp) then
            write(io_unit_err,*) "yelmo_par_load:: error: pc_cfl_max must be in (0,1]; got ", par%pc_cfl_max
            error stop 1
        end if
        if (par%pc_rho_max .le. 1.0_wp) then
            write(io_unit_err,*) "yelmo_par_load:: error: pc_rho_max must be > 1; got ", par%pc_rho_max
            error stop 1
        end if
        if (par%pc_eta_H_min .lt. 0.0_wp .or. par%pc_eta_u_min .lt. 0.0_wp) then
            write(io_unit_err,*) "yelmo_par_load:: error: pc_eta_H_min and pc_eta_u_min must be >= 0; got ", &
                                                                par%pc_eta_H_min, par%pc_eta_u_min
            error stop 1
        end if
        if (par%pc_eta_trim .lt. 0.0_wp .or. par%pc_eta_trim .ge. 0.5_wp) then
            write(io_unit_err,*) "yelmo_par_load:: error: pc_eta_trim must be in [0,0.5); got ", par%pc_eta_trim
            error stop 1
        end if
        if (par%nz_aa .lt. 2) then
            write(io_unit_err,*) "yelmo_par_load:: error: nz_aa must be >= 2; got ", par%nz_aa
            error stop 1
        end if

        return

    end subroutine yelmo_par_load
    
    subroutine yelmo_end(dom,time)
        ! Deallocate yelmo objects 

        implicit none 

        type(yelmo_class), intent(INOUT) :: dom 
        real(dp), intent(IN) :: time 

        call ytopo_dealloc(dom%tpo%now)
        call ydyn_dealloc(dom%dyn%now)
        call ymat_dealloc(dom%mat%now)
        call ytrc_end(dom%trc)
        call ytherm_dealloc(dom%thrm%now)
        call ybound_dealloc(dom%bnd)
        call ydata_dealloc(dom%dta%pd)
        
        if (yelmo_log) then 
            write(*,*)
            write(*,*) "yelmo_end:: time = ", time  
            write(*,*) "yelmo_end:: Finished."
            write(*,*) 
        end if 
        
        return 

    end subroutine yelmo_end

    subroutine yelmo_print_bound(bnd)

        implicit none 

        type(ybound_class), intent(IN) :: bnd

        write(*,*) "ybound:: z_bed:  ",   minval(bnd%z_bed),    maxval(bnd%z_bed)
        write(*,*) "ybound:: z_sl:  ",    minval(bnd%z_sl),     maxval(bnd%z_sl)
        write(*,*) "ybound:: H_sed: ",    minval(bnd%H_sed),    maxval(bnd%H_sed)
        write(*,*) "ybound:: smb: ",      minval(bnd%smb),      maxval(bnd%smb)
        write(*,*) "ybound:: T_srf: ",    minval(bnd%T_srf),    maxval(bnd%T_srf)
        write(*,*) "ybound:: T_shlf: ",   minval(bnd%T_shlf),   maxval(bnd%T_shlf)
        write(*,*) "ybound:: tf_shlf: ",  minval(bnd%tf_shlf),  maxval(bnd%tf_shlf)
        write(*,*) "ybound:: bmb_shlf: ", minval(bnd%bmb_shlf), maxval(bnd%bmb_shlf)
        write(*,*) "ybound:: Q_geo: ",    minval(bnd%Q_geo),    maxval(bnd%Q_geo)
        
        return 

    end subroutine yelmo_print_bound

    subroutine yelmo_set_time(dom,time)
        ! Set the clocks of all components to time (e.g. to rewind after
        ! yelmo_update_equil), so the next step advances each by the full dt.
        ! bnd%time_n is the time of z_bed_n/z_sl_n (see ybound_update_rates).
        ! The elsa/tracer backends keep their own deposition clocks, untouched.

        implicit none 

        type(yelmo_class), intent(INOUT) :: dom
        real(dp), intent(IN) :: time
        
        dom%tpo%par%time      = time 
        dom%dyn%par%time      = time 
        dom%mat%par%time      = time 
        dom%thrm%par%time     = time 
        dom%trc%par%time      = time 
        dom%hyd%now%time      = time 
        dom%bnd%time_n        = time 
        
        return 

    end subroutine yelmo_set_time

    subroutine yelmo_check_kill(dom,time,kill_request)
        ! Stop the model (writing yelmo_killed.nc, exit status 1) if the state
        ! is invalid: non-finite values, thickness or speed out of range, or a
        ! persistently large predictor-corrector error.

        implicit none 

        type(yelmo_class), intent(IN) :: dom
        real(dp),          intent(IN) :: time
        character(len=*), optional, intent(IN) :: kill_request 

        ! Local variables 
        integer :: k 
        logical :: kill_it, kill_it_H, kill_it_vel, kill_it_nan, kill_it_eta   
        character(len=512) :: kill_msg 
        real(wp) :: pc_eta_avg 
        character(len=3) :: pc_iter_str(10) 

        real(wp), parameter :: H_lim = 1e4   ! [m] 
        real(wp) :: u_lim                    ! [m/a]

        kill_it_H    = .FALSE.
        kill_it_vel  = .FALSE.
        kill_it_nan  = .FALSE. 
        kill_it_eta  = .FALSE. 

        pc_iter_str = "" 
        pc_iter_str(1)  = "n"
        pc_iter_str(2)  = "n-1"
        pc_iter_str(3)  = "n-2"
        pc_iter_str(4)  = "n-3"
        pc_iter_str(5)  = "n-4"
        pc_iter_str(6)  = "n-5"
        pc_iter_str(7)  = "n-6"
        pc_iter_str(8)  = "n-7"
        pc_iter_str(9)  = "n-8"
        pc_iter_str(10) = "n-9"

        if ( maxval(abs(dom%tpo%now%H_ice)) .ge. H_lim ) then 
            kill_it_H = .TRUE. 
            kill_msg  = "Ice thickness too high."
        end if 

        u_lim = 2.0_wp*dom%dyn%par%ssa_vel_max

        if ( maxval(abs(dom%dyn%now%uxy_bar)) .ge. u_lim ) then 
            kill_it_vel = .TRUE. 
            kill_msg    = "Depth-averaged velocity too fast."
        end if 

        ! Non-finite values (NaN or Inf)
        call check_finite_2D(dom%tpo%now%H_ice,"H_ice")
        call check_finite_2D(dom%dyn%now%uxy_bar,"uxy_bar")
        call check_finite_3D(dom%thrm%now%T_ice,"T_ice")

        pc_eta_avg = sum(dom%time%pc_eta) / real(size(dom%time%pc_eta,1),prec) 

        if (pc_eta_avg .gt. 10.0*dom%par%pc_tol) then 
            kill_it_eta = .TRUE. 
            write(kill_msg,"(a,g12.4,a,10g12.4)") "mean[pc_eta] > [10*pc_tol]: pc_eta_avg = ", pc_eta_avg, &
                                                                                " | pc_eta: ", dom%time%pc_eta
        end if 

        ! Determine if model should be killed 
        kill_it = kill_it_H .or. kill_it_vel .or. kill_it_nan .or. kill_it_eta 

        ! Definitely kill the model if it was requested externally
        if (present(kill_request)) then 
            kill_it = .TRUE. 
            kill_msg = trim(kill_request)
        end if 

        if (kill_it .and. (.not. dom%par%disable_kill)) then 
            ! Model is not running properly, kill it. 

            write(io_unit_err,*) 
            write(io_unit_err,*) 
            write(io_unit_err,"(a)") "yelmo_check_kill:: Error: model is not running properly:"
            write(io_unit_err,"(a)") trim(kill_msg) 
            write(io_unit_err,*) 
            write(io_unit_err,"(a11,f15.3)")  "timestep    = ", time
            write(io_unit_err,*) 
            write(io_unit_err,"(a,2g12.4)")   "pc_eps, tol = ", dom%par%pc_eps, dom%par%pc_tol 
            write(io_unit_err,"(a,g12.4)")    "pc_eta_avg  = ", pc_eta_avg
            
            write(io_unit_err,"(a4,1x,2a12)") "iter", "pc_dt", "pc_eta"
            do k = 1, size(dom%time%pc_eta,1)
                write(io_unit_err,"(a4,1x,2g12.4)") trim(pc_iter_str(k)), dom%time%pc_dt(k), dom%time%pc_eta(k) 
            end do 

            write(io_unit_err,*) 
            write(io_unit_err,"(a16,2g14.4)") "range(H_ice):   ", minval(dom%tpo%now%H_ice),   maxval(dom%tpo%now%H_ice)
            write(io_unit_err,"(a16,2g14.4)") "range(uxy_bar): ", minval(dom%dyn%now%uxy_bar), maxval(dom%dyn%now%uxy_bar)
            write(io_unit_err,"(a16,2g14.4)") "range(T_ice):   ", minval(dom%thrm%now%T_ice),  maxval(dom%thrm%now%T_ice)
            write(io_unit_err,*) 

            call yelmo_restart_write(dom,trim(dom%outfldr)//"yelmo_killed.nc",time=time) 

            write(io_unit_err,*) "Restart file written: "//trim(dom%outfldr)//"yelmo_killed.nc"
            write(io_unit_err,*) 
            write(io_unit_err,"(a,f15.3,a)") "Time =", time, ": stopping model (killed)." 
            write(io_unit_err,*) 

            write(io_unit_err,*) "yelmo_check_kill error, see log."
            error stop 1

        end if 

        return 

    contains

        subroutine check_finite_2D(var,name)
            real(wp),         intent(IN) :: var(:,:)
            character(len=*), intent(IN) :: name
            integer :: loc(2)
            if (kill_it_nan) return
            loc = findloc(is_finite(var),.FALSE.)
            if (loc(1) .gt. 0) then
                kill_it_nan = .TRUE.
                write(kill_msg,"(a,a,a,2i6)") "Non-finite value (NaN or Inf) in ", name, " at i, j: ", loc
            end if
        end subroutine check_finite_2D

        subroutine check_finite_3D(var,name)
            real(wp),         intent(IN) :: var(:,:,:)
            character(len=*), intent(IN) :: name
            integer :: loc(3)
            if (kill_it_nan) return
            loc = findloc(is_finite(var),.FALSE.)
            if (loc(1) .gt. 0) then
                kill_it_nan = .TRUE.
                write(kill_msg,"(a,a,a,3i6)") "Non-finite value (NaN or Inf) in ", name, " at i, j, k: ", loc
            end if
        end subroutine check_finite_3D

    end subroutine yelmo_check_kill

    subroutine yelmo_check_forcing(dom,time)
        ! Stop the model (yelmo_check_kill) if a boundary field set by the
        ! driver or coupler holds a non-finite value (NaN or Inf).

        implicit none

        type(yelmo_class), intent(IN) :: dom
        real(dp),          intent(IN) :: time

        ! Local variables
        character(len=512) :: msg

        msg = ""
        call check_bnd(dom%bnd%z_bed,"z_bed")
        call check_bnd(dom%bnd%z_sl,"z_sl")
        call check_bnd(dom%bnd%H_sed,"H_sed")
        call check_bnd(dom%bnd%smb,"smb")
        call check_bnd(dom%bnd%T_srf,"T_srf")
        call check_bnd(dom%bnd%bmb_shlf,"bmb_shlf")
        call check_bnd(dom%bnd%fmb_shlf,"fmb_shlf")
        call check_bnd(dom%bnd%T_shlf,"T_shlf")
        call check_bnd(dom%bnd%tf_shlf,"tf_shlf")
        call check_bnd(dom%bnd%Q_geo,"Q_geo")

        if (len_trim(msg) .gt. 0) call yelmo_check_kill(dom,time,kill_request=msg)

        return

    contains

        subroutine check_bnd(var,name)
            real(wp),         intent(IN) :: var(:,:)
            character(len=*), intent(IN) :: name
            integer :: loc(2)
            if (len_trim(msg) .gt. 0) return
            loc = findloc(is_finite(var),.FALSE.)
            if (loc(1) .gt. 0) write(msg,"(a,a,a,2i6)") "Non-finite forcing (NaN or Inf) in bnd%", name, " at i, j: ", loc
        end subroutine check_bnd

    end subroutine yelmo_check_forcing

end module yelmo_ice


