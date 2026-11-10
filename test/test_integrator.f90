! SPDX-License-Identifier: MPL-2.0
program test_integrator
  use grain_kinds, only: dp, pi
  use grain_particles, only: particles_t, initialize_particles, append_particle
  use grain_integrator, only: kick, drift
  use test_support, only: check, close_to
  implicit none
  type(particles_t) :: particles
  real(dp) :: zeros(3, 2), mass, inertia, force(3), torque(3), dt, angle, expected(4), saved(4)
  integer :: axis, step

  ! A unit-radius sphere with density 3/(4*pi) has mass 1 and inertia 2/5.
  zeros = 0.0_dp
  call initialize_particles(particles, 1.0_dp, 3.0_dp / (4.0_dp * pi), zeros, zeros, zeros)
  mass = 1.0_dp
  inertia = 0.4_dp
  call check(all(particles%id == [1, 2]), 'stable one-based particle IDs')
  call close_to(particles%mass(1), mass, 1.0e-15_dp, 'sphere mass')
  call close_to(particles%inertia(1), inertia, 1.0e-15_dp, 'solid-sphere inertia')
  call check(all(abs(particles%orientation(:,1)-[1.0_dp,0.0_dp,0.0_dp,0.0_dp]) <= tiny(1.0_dp)), &
    'identity orientation by default')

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
  angle = 0.5_dp*norm2(torque)/inertia*dt**2
  expected = [cos(angle/2),sin(angle/2)*torque/norm2(torque)]
  call check(maxval(abs(particles%orientation(:,1)-expected)) < 2.0e-15_dp, &
    'constant torque uses midpoint spin exactly once')

  ! A world-z quarter turn applied after a body-x quarter turn: qz*qx,
  ! not qx*qz. All four components must be positive.
  particles%orientation(:,1) = [sqrt(0.5_dp),sqrt(0.5_dp),0.0_dp,0.0_dp]
  particles%omega(:,1) = [0.0_dp,0.0_dp,pi/2]
  call drift(particles,1.0_dp)
  call check(maxval(abs(particles%orientation(:,1)-0.5_dp)) < 2.0e-15_dp, &
    'body-to-world orientation uses world-frame omega and left multiplication')
  saved = particles%orientation(:,1)
  particles%omega = 0
  call drift(particles,1.0_dp)
  call check(maxval(abs(particles%orientation(:,1)-saved)) < 2.0e-15_dp, 'zero spin preserves orientation')

  call initialize_particles(particles,1.0_dp,1.0_dp,zeros,zeros,zeros)
  particles%omega(:,1) = [1.0_dp,-2.0_dp,3.0_dp]
  particles%omega(:,2) = [0.0_dp,0.0_dp,1.0e-12_dp]
  dt = 1.0e-3_dp
  do step=1,10000
    call drift(particles,dt)
  end do
  angle = norm2(particles%omega(:,1))*10.0_dp
  expected = [cos(angle/2),sin(angle/2)*particles%omega(:,1)/norm2(particles%omega(:,1))]
  call check(maxval(abs(particles%orientation(:,1)-expected)) < 2.0e-13_dp, 'constant spin over many turns')
  call close_to(sum(particles%orientation(:,1)**2),1.0_dp,5.0e-16_dp,'unit quaternion maintained')
  call close_to(particles%orientation(4,2),5.0e-12_dp,1.0e-24_dp,'small-angle spin is retained')

  saved = particles%orientation(:,1)
  call append_particle(particles,1.0_dp,1.0_dp,[0.0_dp,0.0_dp,0.0_dp],[0.0_dp,0.0_dp,0.0_dp])
  call check(all(abs(particles%orientation(:,1)-saved) <= tiny(1.0_dp)), 'rain insertion preserves old orientation')
  call check(all(abs(particles%orientation(:,3)-[1.0_dp,0.0_dp,0.0_dp,0.0_dp]) <= tiny(1.0_dp)), &
    'rain insertion initializes new orientation')
  print '(a)', 'PASS: solid spheres, impulses, world-frame quaternion integration and insertion'
end program test_integrator
