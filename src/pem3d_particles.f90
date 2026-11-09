! SPDX-License-Identifier: MIT
module pem3d_particles
  use pem3d_kinds, only: dp, pi, i64
  implicit none
  private
  public :: particles_t, initialize_particles

  ! SI units. Spheres need angular velocity but no orientation state.
  type :: particles_t
    integer, allocatable :: id(:)
    integer(i64), allocatable :: image(:, :)
    real(dp), allocatable :: radius(:), mass(:), inertia(:)
    real(dp), allocatable :: position(:, :), velocity(:, :), omega(:, :)
    real(dp), allocatable :: force(:, :), torque(:, :)
  end type particles_t

contains

  ! Caller supplies validated arrays of shape (3, n), n >= 1.
  subroutine initialize_particles(particles, radius, density, position, velocity, omega)
    type(particles_t), intent(out) :: particles
    real(dp), intent(in) :: radius, density, position(:, :), velocity(:, :), omega(:, :)
    integer :: n, i

    n = size(position, 2)
    allocate(particles%id(n), particles%radius(n), particles%mass(n), particles%inertia(n))
    particles%id = [(i, i = 1, n)]
    allocate(particles%image(3, n), source=0_i64)
    particles%radius = radius
    particles%mass = (4.0_dp * pi / 3.0_dp) * density * radius**3
    particles%inertia = (2.0_dp / 5.0_dp) * particles%mass * radius**2
    particles%position = position
    particles%velocity = velocity
    particles%omega = omega
    allocate(particles%force(3, n), particles%torque(3, n))
    particles%force = 0.0_dp
    particles%torque = 0.0_dp
  end subroutine initialize_particles
end module pem3d_particles
