! SPDX-License-Identifier: MPL-2.0
module grain_particles
  use grain_kinds, only: dp, pi, i64
  implicit none
  private
  public :: particles_t, initialize_particles, set_radii, append_particle

  ! SI units; orientation is a scalar-first unit quaternion, body to world.
  type :: particles_t
    integer, allocatable :: id(:)
    ! Optional rigid-body ownership for contact proxies. Members of one body
    ! never collide; ordinary spheres leave this array unallocated.
    integer, allocatable :: owner(:)
    ! Optional conservative broad-phase mask indexed by owner, rebuilt as
    ! bodies move. False entries must guarantee disjoint contact envelopes.
    logical, allocatable :: owner_neighbors(:,:)
    ! Padded neighbours of rigid beads. Row i stores higher-index partners
    ! in (1:count,i); (0,i) holds count, or -1 to use the full stencil.
    integer, allocatable :: bead_pairs(:,:)
    ! Optional body radius indexed by owner (rigid clumps: equivalent radius scale).
    real(dp), allocatable :: owner_radius(:)
    integer(i64), allocatable :: image(:, :)
    real(dp), allocatable :: radius(:), mass(:), inertia(:)
    real(dp), allocatable :: position(:, :), velocity(:, :), omega(:, :)
    real(dp), allocatable :: orientation(:, :)
    real(dp), allocatable :: force(:, :), torque(:, :)
    ! Optional contact-electrification state, allocated only while
    ! [tribocharging] is active: net charge [C] and remaining site counts.
    real(dp), allocatable :: charge(:), donors(:), acceptors(:)
  end type particles_t

contains

  ! Caller supplies validated arrays of shape (3,n), n >= 1, and optionally
  ! unit orientations of shape (4,n). Omitted orientations start at identity.
  subroutine initialize_particles(particles, radius, density, position, velocity, omega, orientation)
    type(particles_t), intent(out) :: particles
    real(dp), intent(in) :: radius, density, position(:, :), velocity(:, :), omega(:, :)
    real(dp), optional, intent(in) :: orientation(:, :)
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
    allocate(particles%orientation(4,n), source=0.0_dp)
    particles%orientation(1,:) = 1.0_dp
    if (present(orientation)) particles%orientation = orientation
    allocate(particles%force(3, n), particles%torque(3, n))
    particles%force = 0.0_dp
    particles%torque = 0.0_dp
  end subroutine initialize_particles

  subroutine set_radii(particles, radii, density)
    type(particles_t), intent(inout) :: particles
    real(dp), intent(in) :: radii(:), density
    particles%radius = radii
    particles%mass = (4*pi/3)*density*radii**3
    particles%inertia = 0.4_dp*particles%mass*radii**2
  end subroutine

  subroutine append_particle(particles, radius, density, position, velocity)
    type(particles_t), intent(inout) :: particles
    real(dp), intent(in) :: radius, density, position(3), velocity(3)
    type(particles_t) :: next
    real(dp), allocatable :: x(:,:), v(:,:), w(:,:), radii(:)
    real(dp), allocatable :: charge(:), donors(:), acceptors(:)
    integer :: n
    n = size(particles%id)
    allocate(x(3,n+1),v(3,n+1),w(3,n+1),radii(n+1))
    x(:,:n) = particles%position
    v(:,:n) = particles%velocity
    w(:,:n) = particles%omega
    radii(:n) = particles%radius
    x(:,n+1) = position
    v(:,n+1) = velocity
    w(:,n+1) = 0
    radii(n+1) = radius
    call initialize_particles(next,radius,density,x,v,w)
    call set_radii(next,radii,density)
    next%orientation(:,:n) = particles%orientation
    next%image(:,:n) = particles%image
    next%force(:,:n) = particles%force
    next%torque(:,:n) = particles%torque
    ! Electrification state keeps its old length; grain_tribocharging extends it.
    call move_alloc(particles%charge, charge)
    call move_alloc(particles%donors, donors)
    call move_alloc(particles%acceptors, acceptors)
    particles = next
    call move_alloc(charge, particles%charge)
    call move_alloc(donors, particles%donors)
    call move_alloc(acceptors, particles%acceptors)
  end subroutine
end module grain_particles
