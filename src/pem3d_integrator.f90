! SPDX-License-Identifier: MIT
module pem3d_integrator
  use pem3d_kinds, only: dp
  use pem3d_particles, only: particles_t
  use pem3d_orientation, only: advance_orientation
  use pem3d_domain, only: domain_t, wrap_particles
  use pem3d_contacts, only: contacts_t
  use pem3d_contact_force, only: contact_model_t, update_forces
  implicit none
  private
  public :: kick, drift, step_gravity, step_dem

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
    integer :: i

    particles%position = particles%position + dt * particles%velocity
    do i = 1, size(particles%id)
      call advance_orientation(particles%orientation(:,i),particles%omega(:,i),dt)
    end do
  end subroutine drift

  ! Kick-drift-kick (velocity Verlet). Returned velocities are at the same
  ! full time as positions. Contact dynamics uses step_dem below.
  subroutine step_gravity(particles, gravity, dt)
    type(particles_t), intent(inout) :: particles
    real(dp), intent(in) :: gravity(3), dt
    integer :: i

    do i = 1, size(particles%id)
      particles%force(:, i) = particles%mass(i) * gravity
    end do
    particles%torque = 0.0_dp
    call kick(particles, 0.5_dp * dt)
    call drift(particles, dt)
    call kick(particles, 0.5_dp * dt)
  end subroutine step_gravity

  ! Initialize forces with update_forces(..., dt=0) before the first step.
  ! Predict full-step velocities for damping; integrate history exactly once
  ! with midpoint velocities, then correct the final kick and refresh forces.
  subroutine step_dem(particles, domain, model, contacts, dt, error)
    type(particles_t), intent(inout) :: particles
    type(domain_t), intent(in) :: domain
    type(contact_model_t), intent(in) :: model
    type(contacts_t), intent(inout) :: contacts
    real(dp), intent(in) :: dt
    character(len=:), allocatable, intent(out) :: error
    real(dp) :: vhalf(3, size(particles%id)), whalf(3, size(particles%id))

    call kick(particles, 0.5_dp * dt)
    vhalf = particles%velocity
    whalf = particles%omega
    call drift(particles, dt)
    call wrap_particles(particles, domain, error)
    if (allocated(error)) return
    call kick(particles, 0.5_dp * dt)
    call update_forces(particles, domain, model, contacts, dt, error, vhalf, whalf)
    if (allocated(error)) return
    particles%velocity = vhalf
    particles%omega = whalf
    call kick(particles, 0.5_dp * dt)
    call update_forces(particles, domain, model, contacts, 0.0_dp, error)
  end subroutine step_dem
end module pem3d_integrator
