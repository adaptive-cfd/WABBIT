subroutine post_dry_run(params)

    use mpi
    use module_helpers
    use module_MPI
    use module_params               ! global parameters
    use module_timing
    use module_mesh                 ! mesh manipulation subroutines
    use module_time_step
    use module_unit_test
    use module_bridge_interface     ! bridge implementation of wabbit
    ! HACK.We should load only the metamodule, but we require WRITE_INSECT_DATA(time)
    ! to dump kinematics data.
    use module_insects
    use module_forestMetaData

    implicit none

    integer(kind=ik)                    :: ierr             ! MPI error variable
    integer(kind=ik)                    :: number_procs     ! number of processes
    real(kind=rk)                       :: t0, t1, t2       ! cpu time variables for running time calculation
    type (type_params), intent(inout)   :: params           ! user defined parameter structure

    real(kind=rk), allocatable          :: hvy_mask(:, :, :, :, :), hvy_tmp(:, :, :, :, :)
    real(kind=rk)                       :: time             ! time loop variables
    character(len=cshort)               :: headers(1:100)
    character(len=chuge)                :: filename, fname, grid_list, dummy
    integer(kind=ik) :: k, lgt_id, Bs(1:3), g, hvy_id, iter, Jmax, Jmin, Jmin_equi, Jnow, Nmask, io_error, lgt_n_old, lgt_n_new, iteration, ix, iy, iz, color, treeID
    real(kind=rk) :: x0(1:3), dx(1:3), time_start, time_final, mask_volume(1:100), sponge_volume
    logical :: pruned, help1, help2, save_us, iterate, error_OOM, save_color, save_sponge, include_tfinal, is_insect, first_snapshot
    type(inifile) :: FILE
    real(kind=rk), allocatable          :: hvy_block(:, :, :, :, :)
    logical :: moving_insect_body

    ! NOTE: after 24/08/2022, the arrays lgt_active/lgt_n hvy_active/hvy_n as well as lgt_sortednumlist,
    ! hvy_neighbors, tree_N and lgt_block are global variables included via the module_forestMetaData. This is not
    ! the ideal solution, as it is trickier to see what does in/out of a routine. But it drastically shortenes
    ! the subroutine calls, and it is easier to include new variables (without having to pass them through from main
    ! to the last subroutine.)  -Thomas

    

    !---------------------------------------------------------------------------
    ! If called with '--help' or '-h', print a help message and exit.
    !---------------------------------------------------------------------------
    call get_cmd_arg( "--help", help1, default=.false. )
    call get_cmd_arg( "-h", help2, default=.false. )

    if ((help1 .or. help2) .and. (params%rank==0)) then
        write(*,'(A)') "--------------------------------------------------------------"
        write(*,'(A)') " Dry run"
        write(*,'(A)') "--------------------------------------------------------------"
        write(*,'(A)') " Just like a normal simulation, this postprocessing routine reads"
        write(*,'(A)') " the parameters from an INI file, but it just generates the mask"
        write(*,'(A)') " function at time intervals specified in the INI file. No fluid "
        write(*,'(A)') " or other eqns are solved."
        write(*,'(A)') "--------------------------------------------------------------"
        write(*,'(A)') " This routine is mostly used for ACM and insects"
        write(*,'(A)') "--------------------------------------------------------------"
        write(*,'(A)') " Two modes are available: "
        write(*,'(A)') "    1/ create mask on minimum grid, which may be different from fluid grid"
        write(*,'(A)') "    2/ create mask on a list of given grids, then identical to fluid grid"
        write(*,'(A)') "--------------------------------------------------------------"
        write(*,'(A)') " Call:"
        write(*,'(A)') " ./wabbit-post --dry-run PARAMS.ini --memory=20.0GB --Jmin=1 --grid-list=none --pruned"
        write(*,'(A)') ""
        write(*,'(A)') " Other parameters:"
        write(*,'(A)') ""
        write(*,'(A)') " --pruned=1 (or simply --pruned) Uses tree-pruning, i.e. removes"
        write(*,'(A)') "    blocks which do not contain the mask function. This option can"
        write(*,'(A)') "    speed up visualization, but the data are incomplete: you cannot"
        write(*,'(A)') "    read those fields into wabbit."
        write(*,'(A)') ""
        write(*,'(A)') " --Jmin The minimum tree level, default is taken from INI file."
        write(*,'(A)') ""
        write(*,'(A)') " --save-us Save, in addition to mask_*.h5, also the solid velocity field us (a vector field)"
        write(*,'(A)') " --save-color Save, in addition to mask_*.h5, also the color field (a scalar field)"
        write(*,'(A)') " --save-sponge Save, in addition to mask_*.h5, also the sponge field (a scalar field)"
        write(*,'(A)') ""
        write(*,'(A)') " --tstart: Start mask generation at this time."
        write(*,'(A)') " --tfinal: End mask generation at this time, overwriting that from INI file"
        write(*,'(A)') " --include-tfinal: Usually, we skip the last time step (as for periodic data this is redundant), but optionally may want to include it"
        write(*,'(A)') ""
        write(*,'(A)') " --grid-list=list.txt"
        write(*,'(A)') "   If given, we read in the specified h5 files and create the mask"
        write(*,'(A)') "   on the same grid. Output is stored in mask_XXXXXXXXXXXX.h5 as usual, "
        write(*,'(A)') "   but the time stamp is taken from the file(s)."
        write(*,'(A)') ""
    endif


    !---------------------------------------------------------------------------
    ! Initialize parameters,bridge and grid
    !---------------------------------------------------------------------------
    ! read in the parameter file to setup the case
    ! get the second command line argument: this should be the ini-file name
    call get_command_argument( 2, filename )
    ! read ini-file and save parameters in struct
    call ini_file_to_params( params, filename )

    call get_cmd_arg( "--pruned", pruned, default=.false. )
    call get_cmd_arg( "--save-color", save_color, default=.false. )
    call get_cmd_arg( "--save-us", save_us, default=.false. )
    call get_cmd_arg( "--save-sponge", save_sponge, default=.false. )
    call get_cmd_arg( "--Jmin", Jmin_equi, default=params%Jmin )
    call get_cmd_arg( "--grid-list", grid_list, default="none" )
    call get_cmd_arg( "--tstart", time_start, default=0.0_rk )
    call get_cmd_arg( "--tfinal", time_final, default=params%time_max )
    call get_cmd_arg( "--include-tfinal", include_tfinal, default=.false. )
    params%time_max = time_final
    

    ! for the dry run we dont need to use the fancy wavelets, as we do not sync
    params%wavelet = "CDF20"
    call setup_wavelet(params, params%g)
    ! nor high-order discretization
    params%order_discretization = "FD_2nd_central"
    if (params%rank==0) write(*,'(A)') "DRY-RUN: wavelet set to CDF20, order_discretization set to FD_2nd_central"

    ! modifications to parameters (because we use hvy_block instead of hvy_mask, NEQN set
    ! in ini file is not correct)
    deallocate( params%butcher_tableau )
    allocate( params%butcher_tableau(1,1) )
    ! mask, usx,usy,usz, color, sponge = 6 components
        
    ! the state vector (hvy_block) is a dummy allocation with one component
    params%n_eqn = 1

    deallocate(params%threshold_state_vector_component)
    allocate(params%threshold_state_vector_component(1:params%n_eqn))
    ! ignore state vector when coarsening:
    params%threshold_state_vector_component = 0

    deallocate(params%symmetry_vector_component)
    allocate(params%symmetry_vector_component(1:params%n_eqn))
    params%symmetry_vector_component = "0"
    
    flush_frequency = 1

    ! it is generally desired to create the mask on Jmax, which is the finest
    ! level used in the simulation. This is where the RHS is computed. If the dealiasing
    ! switch is .true., blocks on Jmx are then forced to be coarsened to Jmax-1
    params%force_maxlevel_dealiasing = .false.
    
    params%eps = 1.0 ! large value (as the pseudo-state vector is all zeros anyways, doesn't matter)
    params%coarsening_indicator = "threshold-state-vector"  ! we only want the real mask checking, so wavelet thresholding is ignored
    params%threshold_mask = .true.  ! we want to refine based on the mask value

    if (params%rank==0) then
        write(*,'(A)') "DRY-RUN: hardcoding eps=1.0, threshold_state_vector_component(:)=0 (ignore state vector) and threshold_mask=T"
    endif

    Bs     = params%Bs
    g      = params%g
    Jmax   = params%Jmax
    Jmin   = params%Jmin
    time   = time_start

    ! initializes the communicator for Wabbit and creates a bridge if needed
    call initialize_communicator(params)

    ! have the pysics module read their own parameters
    call init_physics_modules( params, filename, params%N_mask_components )

    params_acm%use_sponge = save_sponge
    if (params%rank == 0) write(*,'(A,L1)') "DRY-RUN: sponge overwritten as use_sponge=", save_sponge

    ! allocate memory for heavy, light, work and neighbor data
    call allocate_forest(params, hvy_block=hvy_block, hvy_mask=hvy_mask, hvy_tmp=hvy_tmp, neqn_hvy_tmp=1)

    ! The ghost nodes will call their own setup on the first call, but for cleaner output
    ! we can also just do it now.
    call init_ghost_nodes( params )

    ! init t-file for mask volume - we assume 20 values
    headers(1) = "time"
    do k=1,20
        write(headers(k+1),"(A,i0.3,A)") "color", k, ":mask_volume"
    end do
    if (save_sponge) then
        headers(22) = "sponge_volume"
        call init_t_file( 'mask_volume.t', overwrite=.true., header=headers(1:22) )
    else
        call init_t_file( 'mask_volume.t', overwrite=.true., header=headers(1:21) )
    endif
    call init_t_file('eps_norm.t', overwrite=.true.)

    is_insect = .false.
    if (any(params_acm%geometries(:) == "Insect") &
    .or. any(params_acm%geometries(:)=="cylinder-free").or.any(params_acm%geometries(:)=="sphere-free").or.any(params_acm%geometries(:)=="plate-free")) is_insect = .true.

    ! Moving insect bodies require a complete mask update for each snapshot
    moving_insect_body = .false.
    if (any(params_acm%geometries == "Insect")) then
        moving_insect_body = (Insects(1)%body_moves /= "no")
    endif

    !-----------------------------------
    if (is_insect) call init_insect_data(overwrite=.true.)
    !-----------------------------------

    ! selective mask update can be done only after the mask has been created one time
    ! completely, i.e., the time invariant part is ready. Use this flag to decide if we're ready
    ! or not.
    params%selectiveMaskUpdateReady = .false.


    if (grid_list == "none" ) then
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! traditional mode: create the grid AND the mask, possibly with pruning.
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

        ! NOTE: since 11/2026 the dry run mode allocates a dummy state vector hvy_block with only one component.
        ! This mimicks better the actual behavior when running a simulation. The coarsening ignores the state vector, 
        ! because thresholding is turned off for all components. Only the mask function (which is used as secondary 
        ! criterion in a simulation) is used. 
        ! -TE

        first_snapshot = .true.        
        ! time loop over snapshots
        do while ( time < params%time_max .or. (include_tfinal .and. time == params%time_max) )
            t0 = MPI_wtime()        

            ! Generate the complete mask for the first snapshot or moving bodies.
            ! Otherwise, do the selective mask update
            if (first_snapshot) then
                params%selectiveMaskUpdateReady = .false.
            else
                params%selectiveMaskUpdateReady = .true.
            endif
            
            if ( first_snapshot ) then
                ! First snapshot: The grid needs to be created from scratch.
                ! This mimicks the routine setInitialCondition_tree, but it uses only one component of the state vector
                ! (saves memory) and always sets "zero" for the state vector start with an equidistant grid on coarsest level.
                ! Note: createEquidistantGrid_tree also deletes any existing mesh in the tree.
                call createEquidistantGrid_tree( params, hvy_block, Jmin_equi, verbosity=.true., tree_ID=tree_ID_flow )
                ! init data with zeros (interpolation and coarsening wont change that)
                call setZeros_tree(params, hvy_block, tree_ID_flow)

                if (params%rank==0) then
                    write(*,'(80("~"))')
                    write(*,'("Starting mask generation for first snapshot. Now: Jmax=",i2, " Nb=",i7," time=",g12.4)') &
                    maxActiveLevel_tree(tree_ID_flow), lgt_n(tree_ID_flow), time
                    write(*,'(80("~"))')
                endif
            else
                ! Following snapshots: the body can be recycled, if that is implemented.
                if (params%rank==0) then
                    write(*,*) ""
                    write(*,'("Starting mask generation for next snapshot. time=",g12.4)') time
                endif
            endif


            ! Create the mask. Selective mask update is enabled if params%selective_mask_update and params%selectiveMaskUpdateReady.
            call createMask_tree(params, time, hvy_mask, hvy_mask)


            ! loop: refine, create mask, coarsen until the grid no longer changes.
            iterate = .true.
            iteration = 0
            do while (iterate)
                ! number of Nblocks on current grid
                lgt_n_old = lgt_n(tree_ID_flow)

                ! synchronization before refinement (because the interpolation takes place on the extended blocks
                ! including the ghost nodes). NOte: as the state vector is zeros anyways, we could also omit this step.
                ! Kept only to better reflect what is done during a simulation.
                call sync_ghosts_tree( params, hvy_block, tree_ID_flow )

                ! refine the mesh everywhere. This ensures that even for coarse resolutions (typical for 
                ! unit tests) we do not miss the mask function. In createEquidistantGrid_tree, the same is used. 
                ! For the dry run, this results in extra work (compared to "mask-anynonzero"), but increased reliability.
                ! The reason is that if a block has no mask function (all zeros), we cannot be sure that it won't have
                ! a mask function after refinement. Hence, "mask-anynonzero" would not trigger the refinement.
                ! Therefore, "everywhere" is a suitable strategy.
                if (params%selective_mask_update) then
                    call refine_tree( params, hvy_block, "everywhere", tree_ID_flow, error_OOM, hvy_mask=hvy_mask)
                else
                    call refine_tree( params, hvy_block, "everywhere", tree_ID_flow, error_OOM)
                endif

                if (error_OOM) call abort(2512177,"Refinement failed, out of memory. Try with more memory.")

                ! Create the mask. Selective mask update is enabled if params%selective_mask_update and params%selectiveMaskUpdateReady.
                call createMask_tree(params, time, hvy_mask, hvy_mask)

                Nmask = lgt_n(tree_ID_flow)

                ! we only want the real mask checking, so wavelet thresholding is ignored, in order to simulate the real mask behaviour
                call adapt_tree( time, params, hvy_block, tree_ID_flow, params%coarsening_indicator, hvy_tmp, hvy_mask=hvy_mask )
                lgt_n_new = lgt_n(tree_ID_flow)

                ! Update the mask after coarsening.
                call createMask_tree(params, time, hvy_mask, hvy_mask)
                
                ! current finest level is:
                Jnow = maxActiveLevel_tree(tree_ID_flow)

                if (params%rank==0) then
                    write(*,'("Did iteration ", i0," for mask generation. Mask computed on ",i6," blocks.&
                    & After coarsening: Jmax=",i2, " Nb=",i7)') iteration, Nmask, Jnow, lgt_n(tree_ID_flow)
                endif

                ! We're done once the mask is created on the final level (Jmax). 
                ! A second condition is that the grid does not change anymore:
                ! sometimes, the start level is so coarse that the blocks retain not a single point of the mask
                ! function, which can lead to not all parts of the grid being properly generated. If *none* of the
                ! blocks contains a mask function point on Jmin, the only solution is to increase --Jmin in the call.
                if ((Jnow==Jmax) .and. (lgt_n_new==lgt_n_old)) iterate = .false.
                iteration = iteration + 1

                ! empty mask is created?
                if ((Jnow==Jmin) .and. (iteration>2)) then
                    ! we did some refinements, but the grid is still on Jmin - nothing did trigger the refinement. 
                    ! This means no mask was created for some reason - maybe the object just moved out of the domain
                    ! or it is a bug somewhere. Is also possible on huge domains with tiny resolution: the object covers
                    ! then less than 1 grid point. NOTE: this latter case should be corrected by "geometry_indicator" (07/2026)
                    call abort(071120251, "Error: Dry run generated an empty mask. Possible causes: resolution too coarse, object out of domain, no mask defined.")
                endif
            enddo


            ! Prepare the mask on the final adapted grid before saving.
            ! Selective mask update is enabled if params%selective_mask_update and params%selectiveMaskUpdateReady.
            call createMask_tree(params, time, hvy_mask, hvy_mask)

            if (params%rank==0) write(*,'(A, g12.4)') "Snapshot done. t_elapsed=", MPI_wtime()-t0

            ! now did the first one
            first_snapshot = .false. 

            ! write the kinematics file for the insects
            if (is_insect) call write_insect_data(time)

            ! before (possible) pruning, we sync the ghosts
            call sync_ghosts_tree( params, hvy_mask, tree_ID_flow )

            ! without pruning, save tree_ID_flow directly
            treeID = tree_ID_flow

            if (pruned) then
                if (params%rank==0) write(*,'(A)') "now pruning!"

                call delete_tree(params, tree_ID_mask)
                call copy_tree(params, hvy_mask, tree_ID_mask, tree_ID_flow)

                call prune_tree( params, hvy_mask, tree_ID=tree_ID_mask, prune_val=0.0_rk )
                call prune_tree( params, hvy_mask, tree_ID=tree_ID_mask, prune_val=1.0_rk )

                ! with pruning, save the pruned tree in tree_ID_mask
                treeID = tree_ID_mask
            end if 
            
            !***********************************************************************
            ! Write fields to HDF5 file
            !***********************************************************************
            write( fname,'(a, "_", a, ".h5")') "mask", trim(adjustl(timestr(time)))
            call saveHDF5_tree(fname, time, -1_ik, 1, params, hvy_mask, treeID, no_sync=pruned)
            
            if (save_us) then
                write( fname,'(a, "_", a, ".h5")') "usx", trim(adjustl(timestr(time)))
                call saveHDF5_tree(fname, time, -1_ik, 2, params, hvy_mask, treeID, no_sync=pruned)
                
                write( fname,'(a, "_", a, ".h5")') "usy", trim(adjustl(timestr(time)))
                call saveHDF5_tree(fname, time, -1_ik, 3, params, hvy_mask, treeID, no_sync=pruned)
                
                write( fname,'(a, "_", a, ".h5")') "usz", trim(adjustl(timestr(time)))
                call saveHDF5_tree(fname, time, -1_ik, 4, params, hvy_mask, treeID, no_sync=pruned)
            endif
            
            if (save_color) then
                write( fname,'(a, "_", a, ".h5")') "color", trim(adjustl(timestr(time)))
                call saveHDF5_tree(fname, time, -1_ik, 5, params, hvy_mask, treeID, no_sync=pruned)
            endif

            !***********************************************************************
            ! mask volume
            !***********************************************************************
            ! we compute the mask (and sponge) volume for each color and write it to a file
            mask_volume(:) = 0.0_rk
            sponge_volume = 0.0_rk
            do k = 1, hvy_n(tree_ID_flow)
                hvy_id = hvy_active(k,tree_ID_flow)
                call hvy2lgt(lgt_id, hvy_id, params%rank, params%number_blocks)
                call get_block_spacing_origin( params, lgt_id, x0, dx )

                ! loop over all points
                do iz = merge(1, g+1, params_acm%dim==2), merge(1, Bs(3)+g, params_acm%dim==2)
                    do iy = g+1, Bs(2)+g
                        do ix = g+1, Bs(1)+g
                            ! add volume of this point to the correct color
                            color = int(hvy_mask(ix,iy,iz,5,hvy_id))
                            if (color == 0 .or. color > size(mask_volume)) then
                                call abort(071120251, "Error: Dry run generated a mask with color outside of range.")
                            endif
                            mask_volume(color) = mask_volume(color) + hvy_mask(ix,iy,iz,1,hvy_id) * product(dx(1:params%dim))
                        enddo
                    enddo
                enddo
                if (save_sponge) then
                    ! sponge volume is in 6th entry
                    sponge_volume = sponge_volume + sum(hvy_mask(g+1:Bs(1)+g, g+1:Bs(2)+g, merge(1, g+1, params%dim==2):merge(1, Bs(3)+g, params%dim==2), 6, hvy_id)) * product(dx(1:params%dim))
                endif
            enddo

            ! allreduce to get the total volume for each color
            call MPI_ALLREDUCE(MPI_IN_PLACE, mask_volume, 100, MPI_DOUBLE_PRECISION, MPI_SUM, WABBIT_COMM, ierr)
            call MPI_ALLREDUCE(MPI_IN_PLACE, sponge_volume, 1, MPI_DOUBLE_PRECISION, MPI_SUM, WABBIT_COMM, ierr)
            
            ! usually, the physics module know how many colors there are, but we do not have access to it. 
            ! So let's just assume 20 and write 20 values plus sponge volume
            if (save_sponge) then
                call append_t_file( 'mask_volume.t', (/time, mask_volume(1:20), sponge_volume/) )
            else
                call append_t_file( 'mask_volume.t', (/time, mask_volume(1:20)/) )
            endif

                
                
            time = time + params%write_time

            if (params%rank==0) write(*,'(A)') ""
            if (params%rank==0) write(*,'(A)') ""
            if (params%rank==0) write(*,'(A)') ""

        end do

    else
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Grid mode: create the mask on a given grid (do not create the grid here)
        ! Given is a list of files to take the grid from.
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        io_error = 0
        open(unit=14,file=grid_list, action='read', status='old')
        do while (io_error==0)
            read (14,'(A)',iostat=io_error) fname

            if (io_error > 0) exit

            ! remove old grid
            call delete_tree(params, tree_ID_flow)

            ! read in the file
            call readHDF5vct_tree( (/fname/), params, hvy_mask, tree_ID_flow, time=time)

            ! create the mask
            ! because we never set params%selectiveMaskUpdateReady to .true, this is always a full mask creation
            call createMask_tree(params, time, hvy_mask, hvy_mask)

            ! as we intend to create the mask on a given grid, pruning makes no sense

            ! store mask file
            write( fname,'(a, "_", a, ".h5")') "mask", trim(adjustl(timestr(time)))
            call saveHDF5_tree(fname, time, -1_ik, 1, params, hvy_mask, tree_ID_flow, no_sync=.false.)

            if (save_us) then
                write( fname,'(a, "_", a, ".h5")') "usx", trim(adjustl(timestr(time)))
                call saveHDF5_tree(fname, time, -1_ik, 2, params, hvy_mask, tree_ID_flow, no_sync=.false.)

                write( fname,'(a, "_", a, ".h5")') "usy", trim(adjustl(timestr(time)))
                call saveHDF5_tree(fname, time, -1_ik, 3, params, hvy_mask, tree_ID_flow, no_sync=.false.)

                write( fname,'(a, "_", a, ".h5")') "usz", trim(adjustl(timestr(time)))
                call saveHDF5_tree(fname, time, -1_ik, 4, params, hvy_mask, tree_ID_flow, no_sync=.false.)
            endif

            if (save_color) then
                write( fname,'(a, "_", a, ".h5")') "color", trim(adjustl(timestr(time)))
                call saveHDF5_tree(fname, time, -1_ik, 5, params, hvy_mask, tree_ID_flow, no_sync=.false.)
            endif

            if (save_sponge) then
                write( fname,'(a, "_", a, ".h5")') "sponge", trim(adjustl(timestr(time)))
                call saveHDF5_tree(fname, time, -1_ik, 6, params, hvy_mask, tree_ID_flow, no_sync=.false.)
            endif
        enddo
        close (14)
    endif


    call summarize_profiling(WABBIT_COMM)


end subroutine post_dry_run
