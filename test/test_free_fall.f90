! SPDX-License-Identifier: MPL-2.0
program test_free_fall
  use grain_kinds, only: dp
  use grain_particles, only: particles_t, initialize_particles
  use grain_integrator, only: step_gravity
  use test_support, only: close_to
  implicit none
  type(particles_t) :: particles
  real(dp) :: position(3, 2), velocity(3, 2), omega(3, 2), gravity(3)
  real(dp) :: dt, time, energy_before, energy_after
  integer :: step, i, axis, case_id

  position(:, 1) = [0.0_dp, 0.0_dp, 0.5e-3_dp]
  position(:, 2) = [0.1e-3_dp, -0.2e-3_dp, 0.7e-3_dp]
  velocity(:, 1) = 0.0_dp
  velocity(:, 2) = [0.001_dp, -0.002_dp, 0.003_dp]
  omega(:, 1) = [1.0_dp, -2.0_dp, 3.0_dp]
  omega(:, 2) = [-4.0_dp, 5.0_dp, -6.0_dp]
  dt = 1.0e-5_dp
  time = 1000 * dt

  do case_id = 1, 3
    select case (case_id)
    case (1)
      gravity = [0.0_dp, 0.0_dp, -1.62_dp]
    case (2)
      gravity = [0.4_dp, -0.7_dp, 1.2_dp]
    case (3)
      gravity = 0.0_dp
    end select
    call initialize_particles(particles, 35.0e-6_dp, 3000.0_dp, position, velocity, omega)
    energy_before = mechanical_energy(particles, gravity)
    do step = 1, 1000
      call step_gravity(particles, gravity, dt)
    end do
    do i = 1, 2
      do axis = 1, 3
        call close_to(particles%position(axis, i), &
          position(axis, i) + velocity(axis, i) * time + 0.5_dp * gravity(axis) * time**2, &
          1.0e-15_dp, 'ballistic position in all three axes')
        call close_to(particles%velocity(axis, i), velocity(axis, i) + gravity(axis) * time, &
          1.0e-13_dp, 'full-step ballistic velocity')
        call close_to(particles%omega(axis, i), omega(axis, i), 0.0_dp, 'spin without torque')
      end do
    end do
    energy_after = mechanical_energy(particles, gravity)
    call close_to(energy_after, energy_before, 2.0e-12_dp * abs(energy_before), 'mechanical energy')
  end do
  print '(a)', 'PASS: free fall, arbitrary gravity, inertial motion, spin and energy'

contains

  function mechanical_energy(p, acceleration) result(energy)
    type(particles_t), intent(in) :: p
    real(dp), intent(in) :: acceleration(3)
    real(dp) :: energy
    integer :: j
    energy = 0.0_dp
    do j = 1, size(p%id)
      energy = energy + 0.5_dp * p%mass(j) * sum(p%velocity(:, j)**2) &
        + 0.5_dp * p%inertia(j) * sum(p%omega(:, j)**2) &
        - p%mass(j) * dot_product(acceleration, p%position(:, j))
    end do
  end function mechanical_energy
end program test_free_fall
