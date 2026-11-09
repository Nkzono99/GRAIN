! SPDX-License-Identifier: MIT
program test_integrator
  use pem3d_kinds, only: dp, pi
  use pem3d_particles, only: particles_t, initialize_particles
  use pem3d_integrator, only: kick, drift
  use test_support, only: check, close_to
  implicit none
  type(particles_t) :: particles
  real(dp) :: zeros(3, 2), mass, inertia, force(3), torque(3), dt
  integer :: axis

  ! A unit-radius sphere with density 3/(4*pi) has mass 1 and inertia 2/5.
  zeros = 0.0_dp
  call initialize_particles(particles, 1.0_dp, 3.0_dp / (4.0_dp * pi), zeros, zeros, zeros)
  mass = 1.0_dp
  inertia = 0.4_dp
  call check(all(particles%id == [1, 2]), 'stable one-based particle IDs')
  call close_to(particles%mass(1), mass, 1.0e-15_dp, 'sphere mass')
  call close_to(particles%inertia(1), inertia, 1.0e-15_dp, 'solid-sphere inertia')

  ! Distinct impulses in all axes test force/mass and torque/inertia independently.
  force = [2.0_dp, -3.0_dp, 4.0_dp]
  torque = [-0.8_dp, 1.2_dp, -1.6_dp]
  particles%force(:, 1) = force
  particles%torque(:, 1) = torque
  dt = 0.01_dp
  call kick(particles, 0.5_dp * dt)
  call drift(particles, dt)
  call kick(particles, 0.5_dp * dt)
  do axis = 1, 3
    call close_to(particles%position(axis, 1), 0.5_dp * force(axis) / mass * dt**2, &
      1.0e-17_dp, 'constant-force displacement')
    call close_to(particles%velocity(axis, 1), force(axis) / mass * dt, &
      1.0e-16_dp, 'constant-force velocity')
    call close_to(particles%omega(axis, 1), torque(axis) / inertia * dt, &
      1.0e-16_dp, 'constant-torque spin')
  end do
  call check(all(abs(particles%position(:, 2)) <= tiny(1.0_dp)), 'unforced particle stays at rest')
  call check(all(abs(particles%omega(:, 2)) <= tiny(1.0_dp)), 'torque does not leak between particles')
  print '(a)', 'PASS: solid spheres, translational and rotational impulses'
end program test_integrator
