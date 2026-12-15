! SPDX-License-Identifier: MPL-2.0
module grain_sphere_simulator
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use grain_kinds, only: dp, i64
  use grain_mpi, only: mpi_rank, mpi_size, sync_mpi
  use grain_config, only: config_t
  use grain_particles, only: particles_t, initialize_particles, set_radii
  use grain_integrator, only: step_gravity, step_dem, dem_workspace_t
  use grain_domain, only: domain_t, wrap_particles
  use grain_vibration, only: box_motion, vibration_end
  use grain_contact_types, only: contacts_t
  use grain_contact_force, only: contact_model_t, update_forces
  use grain_deposition, only: deposition_state_t, initialize_deposition, insert_rain, measure_state, check_settling
  use grain_io, only: diagnostics_file_t, wheel_file_t, write_particles_csv, write_contacts_csv, write_summary
  use grain_checkpoint, only: read_checkpoint, write_distributed_checkpoint, write_snapshot
  use grain_tribocharging, only: tribocharging_t, initialize_tribocharging, tribocharge_step
  use grain_wheel, only: place_wheel, wheel_reaction, sample_wheel
  implicit none
  private
  public :: run_spheres

contains

  subroutine run_spheres(config, error)
    type(config_t), intent(in) :: config
    character(len=:), allocatable, intent(out) :: error
    type(particles_t) :: particles
    type(contacts_t) :: contacts
    type(dem_workspace_t) :: workspace
    type(contact_model_t) :: model
    type(deposition_state_t) :: deposition
    type(tribocharging_t) :: charging_state
    type(domain_t) :: moving_domain
    type(diagnostics_file_t) :: diagnostics
    type(wheel_file_t) :: wheel_file
    integer(i64) :: completed
    logical :: generated, charging, writer, wheel, wheel_restored
    real(dp) :: ready_time, box_position(3), box_velocity(3), box_acceleration(3)

    generated = config%deposition%mode /= 'explicit'
    charging_state = config%tribocharging
    charging = charging_state%model /= 'none'
    wheel = config%domain%wheel%enabled
    wheel_restored = .false.
    writer = mpi_rank == 0
    ready_time = vibration_end(config%vibration)
    call initialize_state()
    if (allocated(error)) return

    ! All ranks must finish reading a restart before the writer can replace it.
    call sync_mpi()
    if (writer .and. mpi_size > 1) print '(a,i0)', 'MPI ranks: ', mpi_size
    if (writer .and. config%resuming) then
      print '(3a,i0)', 'Resuming from ', config%checkpoint_file, ' at step ', completed
      call diagnostics%open(config%diagnostics_file, rigid=.false., error=error, keep_through=completed)
      if (wheel .and. .not. allocated(error)) call wheel_file%open(config%wheel_file, error, keep_through=completed)
    else if (writer) then
      call diagnostics%open(config%diagnostics_file, rigid=.false., error=error)
      if (wheel .and. .not. allocated(error)) call wheel_file%open(config%wheel_file, error)
    end if
    ! A wheel placed by this run records its starting state.
    if (wheel .and. .not. wheel_restored .and. writer .and. .not. allocated(error)) &
      call wheel_file%append(completed, real(completed, dp)*config%dt, moving_domain%wheel, config%domain%lengths, error)
    if (.not. allocated(error)) call evolve()
    call diagnostics%close(error)
    call wheel_file%close(error)
    if (allocated(error)) return

    if (any(.not. ieee_is_finite(particles%position)) .or. any(.not. ieee_is_finite(particles%velocity)) .or. &
        any(.not. ieee_is_finite(particles%omega)) .or. any(.not. ieee_is_finite(particles%orientation))) then
      error = 'Non-finite final state; check input magnitudes and run duration.'
      return
    end if
    if (wheel) then
      if (any(.not. ieee_is_finite([moving_domain%wheel%center, moving_domain%wheel%velocity, &
          moving_domain%wheel%force, moving_domain%wheel%torque]))) then
        error = 'Non-finite wheel state; check the wheel load, mass and dt.'
        return
      end if
    end if
    if (len(config%checkpoint_file) > 0) call save_checkpoint(completed)
    if (allocated(error)) return
    if (writer) call write_final_output()

  contains

    subroutine initialize_state()
      integer :: max_particles

      if (generated) then
        call initialize_deposition(config%deposition, config%domain, config%radius, config%density, particles, deposition)
        max_particles = config%deposition%count
      else
        call initialize_particles(particles, config%radius, config%density, &
          config%positions, config%velocities, config%angular_velocities, config%orientations)
        call set_radii(particles, config%radii, config%density)
        max_particles = size(particles%id)
      end if
      completed = 0
      ! moving_domain carries the wheel state; a checkpoint may replace it.
      moving_domain = config%domain
      if (wheel) call place_wheel(moving_domain%wheel, config%domain%lengths, config%domain%periodic)
      if (len(config%restart_file) > 0) then
        if (charging) then
          call read_checkpoint(config%restart_file, config%signature, max_particles, completed, particles, contacts, &
            deposition, error, charging_state%floor_charge)
        else if (wheel) then
          call read_checkpoint(config%restart_file, config%signature, max_particles, completed, particles, contacts, &
            deposition, error, wheel=moving_domain%wheel, wheel_signature=config%wheel_signature, &
            wheel_found=wheel_restored)
        else
          call read_checkpoint(config%restart_file, config%signature, max_particles, completed, particles, contacts, &
            deposition, error)
        end if
        if (.not. allocated(error)) then
          if (completed > config%steps) error = 'run.steps is earlier than the checkpoint step.'
        end if
        if (allocated(error)) then
          if (config%resuming) error = 'checkpoint.resume = "auto" cannot continue from '//config%restart_file// &
            ' (left unchanged; move it away to start over): '//error
          return
        end if
      end if
      call initialize_tribocharging(charging_state, particles)
      model = config%contact
      model%coulomb = charging .and. charging_state%coulomb_force
      model%coulomb_cutoff = charging_state%cutoff
      if (.not. deposition%adhesion_active) model%adhesion%model = 'none'
      call set_box_motion(completed*config%dt)
      if (any(.not. ieee_is_finite(particles%mass)) .or. any(.not. ieee_is_finite(particles%inertia))) then
        error = 'Particle mass or inertia is not finite; check radius and density.'
        return
      end if
      if (any(particles%mass <= tiny(1.0_dp)) .or. any(particles%inertia <= tiny(1.0_dp))) then
        error = 'Particle mass or inertia is too small; check radius and density.'
        return
      end if
      ! A checkpoint holds the forces, unless a wheel is placed on its bed now.
      if (len(config%restart_file) > 0 .and. (wheel_restored .or. .not. wheel)) return
      call wrap_particles(particles, config%domain, error)
      if (allocated(error)) return
      call update_forces(particles, moving_domain, model, contacts, 0.0_dp, error)
      if (allocated(error)) return
      if (wheel) call wheel_reaction(moving_domain%wheel, config%domain%lengths, config%domain%periodic, particles, contacts)
      if (len(config%restart_file) > 0) return
      ! Contacts already present at initialization take part in charge exchange.
      if (charging) call tribocharge_step(charging_state, 0_i64, particles, contacts, config%domain, error)
    end subroutine initialize_state

    subroutine evolve()
      integer(i64) :: step
      real(dp) :: time

      ! The loop's final increment must also fit when steps is the largest int32.
      do step = completed+1_i64, int(config%steps, i64)
        if (deposition%converged) exit
        time = real(step, dp)*config%dt
        call advance_step(step, time)
        if (allocated(error)) return
        completed = step
        if (wheel) then
          call sample_wheel(moving_domain%wheel)
          if (modulo(step, int(config%wheel_interval, i64)) == 0) then
            if (writer) call wheel_file%append(step, time, moving_domain%wheel, config%domain%lengths, error)
            if (allocated(error)) return
            moving_domain%wheel%force_sum = 0
            moving_domain%wheel%torque_sum = 0
            moving_domain%wheel%samples = 0
          end if
        end if
        if (modulo(step, int(config%deposition%check_interval, i64)) == 0) then
          call sample_step(step, time)
          if (allocated(error)) return
          if (deposition%converged) exit
        end if
        if (config%checkpoint_interval > 0) then
          if (modulo(step, int(config%checkpoint_interval, i64)) == 0) call save_checkpoint(step)
          if (allocated(error)) return
        end if
        if (writer .and. config%snapshot_interval > 0) then
          if (modulo(step, int(config%snapshot_interval, i64)) == 0) &
            call write_snapshot(config%snapshot_prefix, step, config%dt, particles, error)
          if (allocated(error)) return
        end if
      end do
    end subroutine evolve

    subroutine set_box_motion(time)
      real(dp), intent(in) :: time

      call box_motion(config%vibration, time, box_position, box_velocity, box_acceleration)
      moving_domain%gravity = config%domain%gravity-box_acceleration
    end subroutine set_box_motion

    subroutine advance_step(step, time)
      integer(i64), intent(in) :: step
      real(dp), intent(in) :: time
      real(dp) :: old_gravity(3)
      logical :: changed

      old_gravity = moving_domain%gravity
      call set_box_motion(time)
      if (generated) then
        call insert_rain(config%deposition, config%domain, config%radius, config%density, &
          real(step-1, dp)*config%dt, particles, deposition, changed)
        if (changed) then
          call update_forces(particles, config%domain, model, contacts, 0.0_dp, error)
          if (allocated(error)) return
          deposition%quiet = 0
        end if
      end if
      if (model%normal == 'none') then
        call step_gravity(particles, old_gravity, config%dt, moving_domain%gravity)
        call wrap_particles(particles, config%domain, error)
      else
        call step_dem(particles, moving_domain, model, contacts, config%dt, error, workspace)
      end if
      if (allocated(error)) return
      if (charging) call tribocharge_step(charging_state, step, particles, contacts, config%domain, error)
    end subroutine advance_step

    subroutine sample_step(step, time)
      integer(i64), intent(in) :: step
      real(dp), intent(in) :: time
      real(dp) :: kinetic, overlap, force_ratio, translation, rotation, stopping_kinetic
      logical :: enable_adhesion

      call measure_state(particles, config%domain, contacts, kinetic, overlap, force_ratio, translation, rotation)
      call diagnostics%append(step, time, size(particles%id), kinetic, overlap, force_ratio, translation, rotation, &
        box_position, box_velocity, box_acceleration, deposition%adhesion_active, error)
      if (allocated(error)) return
      stopping_kinetic = kinetic
      if (config%deposition%kinetic_scope == 'translation') stopping_kinetic = translation
      call check_settling(config%deposition, deposition, step, time, ready_time, deposition%inserted, &
        stopping_kinetic, overlap, force_ratio, enable_adhesion)
      if (enable_adhesion) then
        model%adhesion = config%contact%adhesion
        call update_forces(particles, config%domain, model, contacts, 0.0_dp, error)
        if (allocated(error)) return
        if (writer) print '(a,i0)', 'Adhesion enabled after settling at step ', step
      end if
    end subroutine sample_step

    subroutine save_checkpoint(step)
      integer(i64), intent(in) :: step

      ! A run resuming from this checkpoint keeps the diagnostics and wheel rows up to its step.
      if (writer) call diagnostics%flush(error)
      if (allocated(error)) return
      if (writer) call wheel_file%flush(error)
      if (allocated(error)) return
      if (charging) then
        call write_distributed_checkpoint(config%checkpoint_file, config%signature, step, particles, contacts, &
          deposition, error, charging_state%floor_charge)
      else if (wheel) then
        call write_distributed_checkpoint(config%checkpoint_file, config%signature, step, particles, contacts, &
          deposition, error, wheel=moving_domain%wheel, wheel_signature=config%wheel_signature)
      else
        call write_distributed_checkpoint(config%checkpoint_file, config%signature, step, particles, contacts, deposition, error)
      end if
    end subroutine save_checkpoint

    subroutine write_final_output()
      character(len=:), allocatable :: status
      real(dp) :: kinetic, overlap, force_ratio, translation, rotation

      call write_particles_csv(config%particles_file, particles, error)
      if (allocated(error)) return
      if (len(config%contacts_file) > 0) then
        call write_contacts_csv(config%contacts_file, contacts, error)
        if (allocated(error)) return
      end if
      status = 'completed'
      if (generated) status = 'max_steps'
      if (deposition%converged) status = 'converged'
      if (deposition%converged .and. config%deposition%kinetic_scope == 'translation') status = 'geometry_converged'
      call measure_state(particles, config%domain, contacts, kinetic, overlap, force_ratio, translation, rotation)
      if (len(config%summary_file) > 0) then
        if (charging) then
          call write_summary(config%summary_file, status, completed, config%dt, size(particles%id), &
            contacts%n, kinetic, overlap, force_ratio, error, translation, rotation, config%deposition%kinetic_scope, &
            sum(particles%charge), charging_state%floor_charge)
        else if (wheel) then
          call write_summary(config%summary_file, status, completed, config%dt, size(particles%id), &
            contacts%n, kinetic, overlap, force_ratio, error, translation, rotation, config%deposition%kinetic_scope, &
            wheel=moving_domain%wheel, lengths=config%domain%lengths)
        else
          call write_summary(config%summary_file, status, completed, config%dt, size(particles%id), &
            contacts%n, kinetic, overlap, force_ratio, error, translation, rotation, config%deposition%kinetic_scope)
        end if
        if (allocated(error)) return
      end if
      print '(a,i0,a,es16.8e3,3a)', 'Completed ', completed, ' steps; time = ', &
        real(completed, dp)*config%dt, ' s; status=', status
      print '(a,i0,2a)', 'Wrote ', size(particles%id), ' particles to ', config%particles_file
    end subroutine write_final_output
  end subroutine run_spheres
end module grain_sphere_simulator
