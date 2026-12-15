! SPDX-License-Identifier: MPL-2.0
module grain_integrator
  use grain_kinds, only: dp
  use grain_particles, only: particles_t
  use grain_orientation, only: advance_orientation
  use grain_domain, only: domain_t, wrap_particles
  use grain_contact_types, only: contacts_t
  use grain_contact_force, only: contact_model_t, update_forces
  use grain_parallel, only: worker_count
  use grain_wheel, only: begin_wheel_step, end_wheel_step, wheel_reaction, wheel_floor_clearance
  implicit none
  private
  public :: kick, drift, step_gravity, step_dem, dem_workspace_t

  ! Keep the midpoint arrays off the stack and reuse them until rain adds
  ! a particle. The workspace is transient and is rebuilt after a restart.
  type :: dem_workspace_t
    private
    real(dp), allocatable :: velocity(:,:), omega(:,:)
  end type

contains

  ! Force and torque must be evaluated before each kick. dt can be a half step.
  subroutine kick(particles, dt)
    type(particles_t), intent(inout) :: particles
    real(dp), intent(in) :: dt
    integer :: i

    do i = 1, size(particles%id)
      particles%velocity(:, i) = particles%velocity(:, i) + dt * particles%force(:, i) / particles%mass(i)
      particles%omega(:, i) = particles%omega(:, i) + dt * particles%torque(:, i) / particles%inertia(i)
    end do
  end subroutine kick

  subroutine drift(particles, dt)
    type(particles_t), intent(inout) :: particles
    real(dp), intent(in) :: dt
    integer :: i, workers

    particles%position = particles%position + dt * particles%velocity
    workers = worker_count(size(particles%id), 1024)
    if (workers > 1) then
      !$omp parallel do default(none) num_threads(workers) schedule(static) shared(particles, dt)
      do i = 1, size(particles%id)
        call advance_orientation(particles%orientation(:,i),particles%omega(:,i),dt)
      end do
      !$omp end parallel do
    else
      do i = 1, size(particles%id)
        call advance_orientation(particles%orientation(:,i),particles%omega(:,i),dt)
      end do
    end if
  end subroutine drift

  ! Kick-drift-kick (velocity Verlet). Returned velocities are at the same
  ! full time as positions. Contact dynamics uses step_dem below.
  subroutine step_gravity(particles, gravity, dt, gravity_next)
    type(particles_t), intent(inout) :: particles
    real(dp), intent(in) :: gravity(3), dt
    real(dp), intent(in), optional :: gravity_next(3)
    integer :: i

    do i = 1, size(particles%id)
      particles%force(:, i) = particles%mass(i) * gravity
    end do
    particles%torque = 0.0_dp
    call kick(particles, 0.5_dp * dt)
    call drift(particles, dt)
    if (present(gravity_next)) then
      do i = 1, size(particles%id)
        particles%force(:, i) = particles%mass(i) * gravity_next
      end do
    end if
    call kick(particles, 0.5_dp * dt)
  end subroutine step_gravity

  ! Initialize forces with update_forces(..., dt=0) before the first step.
  ! Predict full-step velocities for damping; integrate history exactly once
  ! with midpoint velocities, then correct the final kick and refresh forces.
  ! An enabled wheel (domain%wheel) moves through the same stages; its reaction
  ! must be initialized with wheel_reaction after the first update_forces.
  subroutine step_dem(particles, domain, model, contacts, dt, error, workspace)
    type(particles_t), intent(inout) :: particles
    type(domain_t), intent(inout) :: domain
    type(contact_model_t), intent(in) :: model
    type(contacts_t), intent(inout) :: contacts
    real(dp), intent(in) :: dt
    character(len=:), allocatable, intent(out) :: error
    type(dem_workspace_t), intent(inout), optional, target :: workspace
    type(dem_workspace_t), target :: local
    type(dem_workspace_t), pointer :: mid
    integer :: i, n, workers
    real(dp) :: half, dv(3), dw(3)

    if (domain%wheel%enabled) then
      call begin_wheel_step(domain%wheel, domain%lengths, domain%periodic, dt)
      if (domain%floor%enabled) then
        if (wheel_floor_clearance(domain%wheel, domain%floor) <= 0) then
          error = 'The wheel reached the floor; raise wheel.center, deepen the bed or reduce the load.'
          return
        end if
      end if
    end if
    n = size(particles%id)
    mid => local
    if (present(workspace)) mid => workspace
    if (allocated(mid%velocity)) then
      if (size(mid%velocity, 2) /= n) deallocate(mid%velocity, mid%omega)
    end if
    if (.not. allocated(mid%velocity)) allocate(mid%velocity(3,n), mid%omega(3,n))
    half = 0.5_dp * dt
    workers = worker_count(n, 1024)
    ! The first and predictor kicks have the same force. Use their common
    ! increment twice, with the drift evaluated at the saved midpoint.
    !$omp parallel do default(none) if(workers > 1) num_threads(workers) schedule(static) &
    !$omp& shared(particles, n, mid, half, dt) private(dv, dw)
    do i = 1, n
      dv = half * particles%force(:, i) / particles%mass(i)
      dw = half * particles%torque(:, i) / particles%inertia(i)
      mid%velocity(:, i) = particles%velocity(:, i) + dv
      mid%omega(:, i) = particles%omega(:, i) + dw
      particles%position(:, i) = particles%position(:, i) + dt * mid%velocity(:, i)
      call advance_orientation(particles%orientation(:, i), mid%omega(:, i), dt)
      particles%velocity(:, i) = mid%velocity(:, i) + dv
      particles%omega(:, i) = mid%omega(:, i) + dw
    end do
    !$omp end parallel do
    call wrap_particles(particles, domain, error)
    if (allocated(error)) return
    call update_forces(particles, domain, model, contacts, dt, error, mid%velocity, mid%omega)
    if (allocated(error)) return
    if (domain%wheel%enabled) then
      call wheel_reaction(domain%wheel, domain%lengths, domain%periodic, particles, contacts)
      call end_wheel_step(domain%wheel, dt)
    end if
    !$omp parallel do default(none) if(workers > 1) num_threads(workers) schedule(static) shared(particles, n, mid, half)
    do i = 1, n
      particles%velocity(:, i) = mid%velocity(:, i) + half * particles%force(:, i) / particles%mass(i)
      particles%omega(:, i) = mid%omega(:, i) + half * particles%torque(:, i) / particles%inertia(i)
    end do
    !$omp end parallel do
    call update_forces(particles, domain, model, contacts, 0.0_dp, error, reuse_geometry=.true.)
    if (allocated(error)) return
    if (domain%wheel%enabled) call wheel_reaction(domain%wheel, domain%lengths, domain%periodic, particles, contacts)
  end subroutine step_dem
end module grain_integrator
