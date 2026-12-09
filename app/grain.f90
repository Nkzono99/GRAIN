! SPDX-License-Identifier: MPL-2.0
program grain
  use, intrinsic :: iso_fortran_env, only: error_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use grain_kinds, only: dp, i64
  use grain_parallel, only: configure_threads
  use grain_mpi, only: mpi_rank, mpi_size, start_mpi, finish_mpi, abort_mpi, sync_mpi
  use grain_config, only: config_t, read_config
  use grain_particles, only: particles_t, initialize_particles, set_radii
  use grain_integrator, only: step_gravity, step_dem
  use grain_domain, only: domain_t, wrap_particles
  use grain_vibration, only: box_motion, vibration_end
  use grain_contacts, only: contacts_t
  use grain_contact_force, only: contact_model_t, update_forces
  use grain_deposition, only: deposition_state_t, initialize_deposition, insert_rain, measure_state
  use grain_io, only: write_particles_csv, write_contacts_csv, write_summary
  use grain_checkpoint, only: read_checkpoint, write_checkpoint, write_snapshot
  use grain_clump_simulator, only: run_clumps
  use grain_tribocharging, only: initialize_tribocharging, tribocharge_step
  implicit none
  type(config_t) :: config
  type(particles_t) :: particles
  type(contacts_t) :: contacts
  type(contact_model_t) :: model
  type(deposition_state_t) :: deposition
  type(domain_t) :: moving_domain
  character(len=:), allocatable :: filename, error, status
  character(len=512) :: message
  integer :: arg_length, diagnostics_unit, stat, max_particles
  integer(i64) :: step, completed
  logical :: generated, changed, charging, writer
  real(dp) :: kinetic, overlap, force_ratio, kinetic_limit, force_limit
  real(dp) :: translation,rotation,stopping_kinetic
  real(dp) :: box_position(3),box_velocity(3),box_acceleration(3),old_gravity(3),time

  call start_mpi()
  writer = mpi_rank == 0
  if (command_argument_count() /= 1) then
    if (writer) write(error_unit, '(a)') 'Usage: grain-sim CONFIG.toml'
    call abort_mpi()
  end if
  call get_command_argument(1, length=arg_length)
  allocate(character(len=arg_length) :: filename)
  call get_command_argument(1, filename)
  if (filename == '--help' .or. filename == '-h') then
    if (writer) then
      print '(a)', 'Usage: grain-sim CONFIG.toml'
      print '(a)', 'Spherical DEM: contact, adhesion, rolling, deposition and periodicity (SI units).'
    end if
    call finish_mpi()
    stop
  end if

  call configure_threads()
  call read_config(filename, config, error)
  if (allocated(error)) call fail(error)
  if (len(config%shape_file) > 0 .or. size(config%shape_files)>0) then
    if (mpi_size > 1) call fail('MPI runs currently require spherical particles.')
    call run_clumps(config,error)
    if (allocated(error)) call fail(error)
    call finish_mpi()
    stop
  end if
  generated = config%deposition%mode /= 'explicit'
  if (generated) then
    call initialize_deposition(config%deposition,config%domain,config%radius,config%density,particles,deposition)
  else
    call initialize_particles(particles, config%radius, config%density, &
      config%positions, config%velocities, config%angular_velocities, config%orientations)
    call set_radii(particles,config%radii,config%density)
  end if
  completed = 0
  max_particles = size(particles%id)
  if (generated) max_particles = config%deposition%count
  charging = config%tribocharging%model /= 'none'
  if (len(config%restart_file) > 0) then
    if (charging) then
      call read_checkpoint(config%restart_file,config%signature,max_particles,completed,particles,contacts, &
        deposition,error,config%tribocharging%floor_charge)
    else
      call read_checkpoint(config%restart_file,config%signature,max_particles,completed,particles,contacts, &
        deposition,error)
    end if
    if (allocated(error)) call fail(error)
    if (completed > config%steps) call fail('run.steps is earlier than the checkpoint step.')
  end if
  call initialize_tribocharging(config%tribocharging,particles)
  model = config%contact
  model%coulomb = charging .and. config%tribocharging%coulomb_force
  model%coulomb_cutoff = config%tribocharging%cutoff
  moving_domain = config%domain
  call box_motion(config%vibration,completed*config%dt,box_position,box_velocity,box_acceleration)
  moving_domain%gravity = config%domain%gravity-box_acceleration
  if (.not. deposition%adhesion_active) model%adhesion%model = 'none'
  if (any(.not. ieee_is_finite(particles%mass)) .or. any(.not. ieee_is_finite(particles%inertia))) then
    call fail('Particle mass or inertia is not finite; check radius and density.')
  end if
  if (any(particles%mass <= tiny(1.0_dp)) .or. any(particles%inertia <= tiny(1.0_dp))) then
    call fail('Particle mass or inertia is too small; check radius and density.')
  end if
  if (len(config%restart_file) == 0) then
    call wrap_particles(particles, config%domain, error)
    if (allocated(error)) call fail(error)
    call update_forces(particles, moving_domain, model, contacts, 0.0_dp, error)
    if (allocated(error)) call fail(error)
    ! Contacts that already exist in the initial configuration exchange charge too.
    if (charging) then
      call tribocharge_step(config%tribocharging,0_i64,particles,contacts,config%domain,error)
      if (allocated(error)) call fail(error)
    end if
  end if
  ! A restart may overwrite its input checkpoint. All ranks must finish reading
  ! it before the writer can produce any output, including a zero-step restart.
  call sync_mpi()
  if (writer .and. mpi_size > 1) print '(a,i0)', 'MPI ranks: ', mpi_size
  if (writer .and. len(config%diagnostics_file) > 0) then
    open(newunit=diagnostics_unit,file=config%diagnostics_file,status='replace',action='write',iostat=stat,iomsg=message)
    if (stat /= 0) call fail('Cannot open diagnostics: '//trim(message))
    write(diagnostics_unit,'(a)',iostat=stat,iomsg=message) &
      'step,time_s,n,kinetic_energy_j,max_overlap_ratio,force_ratio,adhesion_active,'// &
      'box_x_m,box_y_m,box_z_m,box_vx_m_s,box_vy_m_s,box_vz_m_s,box_ax_m_s2,box_ay_m_s2,box_az_m_s2,'// &
      'translational_kinetic_energy_j,rotational_kinetic_energy_j'
    if (stat /= 0) call fail('Cannot write diagnostics: '//trim(message))
  end if
  ! The loop's final increment must also fit when steps is the largest int32.
  do step = completed+1_i64, int(config%steps, i64)
    if (deposition%converged) exit
    old_gravity = moving_domain%gravity
    time = real(step,dp)*config%dt
    call box_motion(config%vibration,time,box_position,box_velocity,box_acceleration)
    moving_domain%gravity = config%domain%gravity-box_acceleration
    if (generated) then
      call insert_rain(config%deposition,config%domain,config%radius,config%density, &
        real(step-1,dp)*config%dt,particles,deposition,changed)
      if (changed) then
        call update_forces(particles,config%domain,model,contacts,0.0_dp,error)
        if (allocated(error)) call fail(error)
        deposition%quiet = 0
      end if
    end if
    if (model%normal == 'none') then
      call step_gravity(particles, old_gravity, config%dt, moving_domain%gravity)
      call wrap_particles(particles, config%domain, error)
    else
      call step_dem(particles, moving_domain, model, contacts, config%dt, error)
    end if
    if (allocated(error)) call fail(error)
    if (charging) then
      call tribocharge_step(config%tribocharging,step,particles,contacts,config%domain,error)
      if (allocated(error)) call fail(error)
    end if
    completed = step
    if (modulo(step,int(config%deposition%check_interval,i64)) == 0) then
      call measure_state(particles,config%domain,contacts,kinetic,overlap,force_ratio,translation,rotation)
      if (writer .and. len(config%diagnostics_file) > 0) then
        write(diagnostics_unit,'(i0,",",es25.16e3,",",i0,3(",",es25.16e3),",",i0,11(",",es25.16e3))', &
          iostat=stat,iomsg=message) step,time,size(particles%id),kinetic,overlap,force_ratio, &
          merge(1,0,deposition%adhesion_active),box_position,box_velocity,box_acceleration,translation,rotation
        if (stat /= 0) call fail('Cannot write diagnostics: '//trim(message))
      end if
      ! Even the zero-amplitude control waits through the same preparation window.
      ! No convergence or adhesion transition is allowed before/during vibration.
      if (time < vibration_end(config%vibration)) deposition%quiet = 0
      if (generated .and. step >= config%deposition%min_steps .and. &
          deposition%inserted == config%deposition%count .and. time >= vibration_end(config%vibration)) then
        kinetic_limit = config%deposition%kinetic_tolerance
        force_limit = config%deposition%force_tolerance
        if (.not. deposition%adhesion_active) then
          kinetic_limit = config%deposition%pre_adhesion_kinetic_tolerance
          force_limit = config%deposition%pre_adhesion_force_tolerance
        end if
        stopping_kinetic = kinetic
        if (config%deposition%kinetic_scope == 'translation') stopping_kinetic = translation
        if (stopping_kinetic <= kinetic_limit .and. overlap <= config%deposition%overlap_tolerance .and. &
            force_ratio <= force_limit) then
          deposition%quiet = deposition%quiet+1
        else
          deposition%quiet = 0
        end if
        if (deposition%quiet >= config%deposition%quiet_checks) then
          if (.not. deposition%adhesion_active) then
            model = config%contact
            model%coulomb = charging .and. config%tribocharging%coulomb_force
            model%coulomb_cutoff = config%tribocharging%cutoff
            deposition%adhesion_active = .true.
            deposition%quiet = 0
            call update_forces(particles,config%domain,model,contacts,0.0_dp,error)
            if (allocated(error)) call fail(error)
            if (writer) print '(a,i0)', 'Adhesion enabled after settling at step ',step
          else
            deposition%converged = .true.
            exit
          end if
        end if
      end if
    end if
    if (config%checkpoint_interval > 0) then
      if (modulo(step,int(config%checkpoint_interval,i64)) == 0) then
        call save_checkpoint(step)
      end if
    end if
    if (writer .and. config%snapshot_interval > 0) then
      if (modulo(step,int(config%snapshot_interval,i64)) == 0) then
        call write_snapshot(config%snapshot_prefix,step,config%dt,particles,error)
        if (allocated(error)) call fail(error)
      end if
    end if
  end do
  if (writer .and. len(config%diagnostics_file) > 0) then
    close(diagnostics_unit,iostat=stat,iomsg=message)
    if (stat /= 0) call fail('Cannot close diagnostics: '//trim(message))
  end if
  if (any(.not. ieee_is_finite(particles%position)) .or. any(.not. ieee_is_finite(particles%velocity)) .or. &
    any(.not. ieee_is_finite(particles%omega)) .or. any(.not. ieee_is_finite(particles%orientation))) then
    call fail('Non-finite final state; check input magnitudes and run duration.')
  end if
  if (writer) call write_final_output()
  call finish_mpi()

contains

  subroutine write_final_output()
    if (len(config%checkpoint_file) > 0) then
      call save_checkpoint(completed)
    end if
    call write_particles_csv(config%particles_file, particles, error)
    if (allocated(error)) call fail(error)
    if (len(config%contacts_file) > 0) then
      call write_contacts_csv(config%contacts_file, contacts, error)
      if (allocated(error)) call fail(error)
    end if
    status = 'completed'
    if (generated) status = 'max_steps'
    if (deposition%converged) status = 'converged'
    if (deposition%converged .and. config%deposition%kinetic_scope == 'translation') status = 'geometry_converged'
    call measure_state(particles,config%domain,contacts,kinetic,overlap,force_ratio,translation,rotation)
    if (len(config%summary_file) > 0) then
      if (charging) then
        call write_summary(config%summary_file,status,completed,config%dt,size(particles%id), &
          contacts%n,kinetic,overlap,force_ratio,error,translation,rotation,config%deposition%kinetic_scope, &
          sum(particles%charge),config%tribocharging%floor_charge)
      else
        call write_summary(config%summary_file,status,completed,config%dt,size(particles%id), &
          contacts%n,kinetic,overlap,force_ratio,error,translation,rotation,config%deposition%kinetic_scope)
      end if
      if (allocated(error)) call fail(error)
    end if
    print '(a,i0,a,es16.8e3,3a)', 'Completed ', completed, ' steps; time = ', &
      real(completed, dp) * config%dt, ' s; status=',status
    print '(a,i0,2a)', 'Wrote ', size(particles%id), ' particles to ', config%particles_file
  end subroutine write_final_output

  subroutine save_checkpoint(at_step)
    integer(i64), intent(in) :: at_step
    if (.not. writer) return
    if (charging) then
      call write_checkpoint(config%checkpoint_file,config%signature,at_step,particles,contacts,deposition,error, &
        config%tribocharging%floor_charge)
    else
      call write_checkpoint(config%checkpoint_file,config%signature,at_step,particles,contacts,deposition,error)
    end if
    if (allocated(error)) call fail(error)
  end subroutine save_checkpoint

  subroutine fail(message)
    character(len=*), intent(in) :: message
    write(error_unit, '(a)') 'GRAIN: '//message
    flush(error_unit)
    call abort_mpi()
  end subroutine fail
end program grain
