! SPDX-License-Identifier: MPL-2.0
program test_wheel
  use grain_kinds, only: dp, pi
  use grain_particles, only: particles_t, initialize_particles
  use grain_domain, only: domain_t
  use grain_contacts, only: contacts_t
  use grain_contact_force, only: contact_model_t, update_forces
  use grain_integrator, only: step_dem
  use grain_vectors, only: cross, norm
  use grain_walls, only: plane_t
  use grain_wheel, only: wheel_t, wheel_part_geometry, wheel_wall_radius, wheel_lever, wheel_surface_velocity, &
    wheel_drive_factor, place_wheel, begin_wheel_step, wheel_reaction, wheel_floor_clearance, wheel_applied_slip, &
    wheel_travel, wheel_near
  use test_support, only: check, close_to, no_error
  implicit none

  call rim_and_grouser_geometry()
  call drive_kinematics()
  call sphere_rests_on_rim()
  call spin_drags_spheres(top=.true.)
  call spin_drags_spheres(top=.false.)
  call reaction_balances_contacts()
  call finite_width_rests()
  call finite_width_reaction_balances()
  call clump_reaction_balances()
  call load_reaches_equilibrium()
  print '(a)', 'PASS: wheel geometry (spanning and finite width), drive, Hertz rest on the rim, side face, edge '// &
    'and grousers, spin direction, reaction balance (spheres and clumps) and load'
contains

  function unit_wheel(width, grousers) result(wheel)
    real(dp), intent(in) :: width
    integer, intent(in) :: grousers
    type(wheel_t) :: wheel

    wheel%enabled = .true.
    wheel%radius = 1.0_dp
    wheel%width = width
    wheel%grousers = grousers
    if (grousers > 0) then
      wheel%grouser_height = 0.3_dp
      wheel%grouser_thickness = 0.1_dp
    end if
    wheel%initial_center = [5.0_dp, 0.5_dp, 2.0_dp]
    wheel%center = wheel%initial_center
  end function unit_wheel

  subroutine geometry_is(wheel, part, offset, distance, normal, active, message)
    type(wheel_t), intent(in) :: wheel
    integer, intent(in) :: part
    real(dp), intent(in) :: offset(3), distance, normal(3)
    logical, intent(in) :: active
    character(len=*), intent(in) :: message
    real(dp) :: actual, direction(3)
    integer :: shift(3)
    logical :: on
    integer :: axis

    call wheel_part_geometry(wheel, [10.0_dp, 4.0_dp, 0.0_dp], [.true., .true., .false.], part, &
      wheel%center+offset, actual, direction, shift, on)
    call close_to(actual, distance, 1e-14_dp, message//': distance')
    do axis = 1, 3
      call close_to(direction(axis), normal(axis), 1e-14_dp, message//': normal')
    end do
    call check(on .eqv. active, message//': active part')
    call check(all(shift == 0), message//': no image shift')
  end subroutine geometry_is

  subroutine rim_and_grouser_geometry()
    type(wheel_t) :: wheel
    type(plane_t) :: floor
    real(dp) :: distance, normal(3), lever(3), speed(3)
    integer :: shift(3)
    logical :: active

    ! Rim spanning the y period: an infinite cylinder along y.
    wheel = unit_wheel(0.0_dp, 0)
    call geometry_is(wheel, 1, [0.0_dp, 0.3_dp, 1.3_dp], 0.3_dp, [0.0_dp, 0.0_dp, 1.0_dp], .true., 'spanning rim top')
    call geometry_is(wheel, 1, [0.9_dp, -0.4_dp, -1.2_dp], 0.5_dp, [0.6_dp, 0.0_dp, -0.8_dp], .true., 'spanning rim')
    call geometry_is(wheel, 1, [0.0_dp, 0.0_dp, 0.5_dp], -0.5_dp, [0.0_dp, 0.0_dp, 1.0_dp], .true., 'inside the rim')
    call close_to(wheel_wall_radius(wheel, -1, [0.6_dp, 0.0_dp, -0.8_dp]), 1.0_dp, 0.0_dp, 'cylinder curvature')

    ! Minimum image across the x seam: wheel at x = 9.8, sphere at x = 0.3 of L = 10.
    wheel%center(1) = 9.8_dp
    call wheel_part_geometry(wheel, [10.0_dp, 1.0_dp, 0.0_dp], [.true., .true., .false.], 1, &
      [0.3_dp, 0.5_dp, 3.2_dp], distance, normal, shift, active)
    call close_to(distance, 0.3_dp, 1e-14_dp, 'periodic rim distance')
    call close_to(normal(1), 0.5_dp/1.3_dp, 1e-14_dp, 'periodic rim normal x')
    call close_to(normal(3), 1.2_dp/1.3_dp, 1e-14_dp, 'periodic rim normal z')
    call check(all(shift == [-1, 0, 0]), 'sphere sees the wheel image one period back')
    lever = wheel_lever(wheel, [10.0_dp, 1.0_dp, 0.0_dp], [0.3_dp, 0.5_dp, 3.2_dp], shift, distance, normal)
    call close_to(norm(lever), 1.0_dp, 1e-14_dp, 'periodic contact point on the rim')
    call close_to(lever(1), 0.5_dp/1.3_dp, 1e-14_dp, 'periodic lever x')
    call check(wheel_near(wheel, [10.0_dp, 1.0_dp, 0.0_dp], [.true., .true., .false.], [0.3_dp, 0.5_dp, 3.2_dp], &
      0.31_dp), 'periodic sphere is near the wheel')
    call check(.not. wheel_near(wheel, [10.0_dp, 1.0_dp, 0.0_dp], [.true., .true., .false.], &
      [0.3_dp, 0.5_dp, 3.2_dp], 0.29_dp), 'distant sphere is not near the wheel')
    wheel%center(1) = 5.0_dp

    ! Finite width 0.4: cylindrical surface, side face and circular edge.
    wheel = unit_wheel(0.4_dp, 0)
    call geometry_is(wheel, 1, [0.0_dp, 0.1_dp, 1.25_dp], 0.25_dp, [0.0_dp, 0.0_dp, 1.0_dp], .true., 'finite rim')
    call geometry_is(wheel, 1, [0.3_dp, 0.45_dp, 0.0_dp], 0.25_dp, [0.0_dp, 1.0_dp, 0.0_dp], .true., 'side face')
    call geometry_is(wheel, 1, [0.3_dp, -0.45_dp, 0.0_dp], 0.25_dp, [0.0_dp, -1.0_dp, 0.0_dp], .true., 'other side')
    call geometry_is(wheel, 1, [0.0_dp, 0.5_dp, 1.4_dp], 0.5_dp, [0.0_dp, 0.6_dp, 0.8_dp], .true., 'rim edge')
    call close_to(wheel_wall_radius(wheel, -1, [0.0_dp, 1.0_dp, 0.0_dp]), 0.0_dp, 0.0_dp, 'flat side face')
    call close_to(wheel_wall_radius(wheel, -1, [0.0_dp, 0.6_dp, 0.8_dp]), 0.0_dp, 0.0_dp, 'edge counts as flat')

    ! Grouser 4 of 4 at theta_w = 0 points to +x: radially 0.5..1.3, tangentially (z) +-0.05.
    wheel = unit_wheel(0.0_dp, 4)
    call geometry_is(wheel, 5, [1.5_dp, 0.2_dp, 0.0_dp], 0.2_dp, [1.0_dp, 0.0_dp, 0.0_dp], .true., 'grouser tip')
    call geometry_is(wheel, 5, [1.15_dp, 0.0_dp, -0.25_dp], 0.2_dp, [0.0_dp, 0.0_dp, -1.0_dp], .true., 'grouser face')
    call geometry_is(wheel, 5, [1.4_dp, 0.0_dp, 0.15_dp], hypot(0.1_dp, 0.1_dp), &
      [sqrt(0.5_dp), 0.0_dp, sqrt(0.5_dp)], .true., 'grouser outer edge')
    call geometry_is(wheel, 5, [1.2_dp, 0.0_dp, 0.02_dp], -0.03_dp, [0.0_dp, 0.0_dp, 1.0_dp], .true., 'inside a grouser')
    call close_to(wheel_wall_radius(wheel, -5, [1.0_dp, 0.0_dp, 0.0_dp]), 0.0_dp, 0.0_dp, 'grouser is flat')
    ! The plate inside the rim never acts: its closest point lies within radius R.
    call geometry_is(wheel, 5, [0.95_dp, 0.0_dp, -0.35_dp], 0.3_dp, [0.0_dp, 0.0_dp, -1.0_dp], .false., &
      'plate root inside the rim')
    ! Grouser 1 at theta = pi/2 points down; after a quarter turn grouser 4 does.
    call geometry_is(wheel, 2, [0.0_dp, 0.0_dp, -1.5_dp], 0.2_dp, [0.0_dp, 0.0_dp, -1.0_dp], .true., 'grouser 1 down')
    wheel%angle = pi/2
    call geometry_is(wheel, 5, [0.0_dp, 0.0_dp, -1.5_dp], 0.2_dp, [0.0_dp, 0.0_dp, -1.0_dp], .true., 'turned grouser')

    ! Finite width: the grouser side face continues the rim side face outward.
    wheel = unit_wheel(0.4_dp, 4)
    call geometry_is(wheel, 1, [1.1_dp, 0.3_dp, 0.0_dp], hypot(0.1_dp, 0.1_dp), &
      [sqrt(0.5_dp), sqrt(0.5_dp), 0.0_dp], .false., 'rim edge under a grouser')
    call geometry_is(wheel, 5, [1.1_dp, 0.3_dp, 0.0_dp], 0.1_dp, [0.0_dp, 1.0_dp, 0.0_dp], .true., 'grouser side')
    call geometry_is(wheel, 5, [0.8_dp, 0.3_dp, 0.0_dp], 0.1_dp, [0.0_dp, 1.0_dp, 0.0_dp], .false., &
      'grouser side inside the rim')
    call geometry_is(wheel, 1, [0.8_dp, 0.3_dp, 0.0_dp], 0.1_dp, [0.0_dp, 1.0_dp, 0.0_dp], .true., 'rim side there')
    call geometry_is(wheel, 1, [1.1_dp*sqrt(0.5_dp), 0.3_dp, 1.1_dp*sqrt(0.5_dp)], hypot(0.1_dp, 0.1_dp), &
      [0.5_dp, sqrt(0.5_dp), 0.5_dp], .true., 'rim edge between grousers')

    ! Finite width across the y seam: wheel at y = 0.9 of L = 1, sphere at y = 0.05.
    wheel = unit_wheel(0.2_dp, 0)
    wheel%center(2) = 0.9_dp
    call wheel_part_geometry(wheel, [10.0_dp, 1.0_dp, 0.0_dp], [.true., .true., .false.], 1, &
      [5.3_dp, 0.05_dp, 2.0_dp], distance, normal, shift, active)
    call close_to(distance, 0.05_dp, 1e-14_dp, 'side face across the y seam')
    call close_to(normal(2), 1.0_dp, 0.0_dp, 'side face normal across the y seam')
    call check(all(shift == [0, -1, 0]) .and. active, 'sphere sees the wheel image one y period back')
    lever = wheel_lever(wheel, [10.0_dp, 1.0_dp, 0.0_dp], [5.3_dp, 0.05_dp, 2.0_dp], shift, distance, normal)
    call close_to(lever(2), 0.1_dp, 1e-14_dp, 'contact point on the side face')
    call close_to(lever(1), 0.3_dp, 1e-14_dp, 'contact point x on the side face')
    ! Without a y period the same sphere is far from the other side face.
    call wheel_part_geometry(wheel, [10.0_dp, 1.0_dp, 0.0_dp], [.true., .false., .false.], 1, &
      [5.3_dp, 0.05_dp, 2.0_dp], distance, normal, shift, active)
    call close_to(distance, 0.75_dp, 1e-14_dp, 'side face without a y period')
    call close_to(normal(2), -1.0_dp, 0.0_dp, 'lower side face normal')
    call check(all(shift == 0), 'no y image without a y period')
    call check(wheel_near(wheel, [10.0_dp, 1.0_dp, 0.0_dp], [.true., .true., .false.], [5.3_dp, 0.05_dp, 2.0_dp], &
      0.06_dp), 'near through the y seam')
    call check(.not. wheel_near(wheel, [10.0_dp, 1.0_dp, 0.0_dp], [.true., .false., .false.], &
      [5.3_dp, 0.05_dp, 2.0_dp], 0.06_dp), 'not near without a y period')

    ! Surface velocity: V + Omega e_y x lever. Positive spin moves the bottom backward.
    wheel%velocity = [0.3_dp, 0.0_dp, 0.0_dp]
    wheel%spin = 2.0_dp
    speed = wheel_surface_velocity(wheel, [0.0_dp, 0.0_dp, -1.0_dp], mid=.false.)
    call close_to(speed(1), -1.7_dp, 1e-15_dp, 'bottom moves back')
    speed = wheel_surface_velocity(wheel, [0.0_dp, 0.0_dp, 1.0_dp], mid=.false.)
    call close_to(speed(1), 2.3_dp, 1e-15_dp, 'top moves forward')
    speed = wheel_surface_velocity(wheel, [1.0_dp, 0.0_dp, 0.0_dp], mid=.false.)
    call close_to(speed(3), -2.0_dp, 1e-15_dp, 'front moves down')
    wheel%spin = 0.3_dp
    call close_to(wheel_applied_slip(wheel), 0.0_dp, 1e-15_dp, 'pure rolling has no slip')
    wheel%spin = 0.5_dp
    call close_to(wheel_applied_slip(wheel), 0.4_dp, 1e-15_dp, 'driving slip 1 - v/(omega R)')

    ! Floor clearance includes a grouser that points down.
    wheel = unit_wheel(0.0_dp, 4)
    floor%enabled = .true.
    call close_to(wheel_floor_clearance(wheel, floor), 2.0_dp-1.3_dp, 1e-14_dp, 'lowest grouser tip above floor')
    wheel%angle = pi/4
    call close_to(wheel_floor_clearance(wheel, floor), 2.0_dp-max(1.0_dp, 0.9_dp*sqrt(0.5_dp)+0.4_dp*sqrt(0.5_dp) &
      +0.05_dp*sqrt(0.5_dp)), 1e-14_dp, 'rim is the lowest point between grousers')
  end subroutine rim_and_grouser_geometry

  subroutine drive_kinematics()
    type(wheel_t) :: wheel
    real(dp) :: dt
    integer :: k

    wheel = unit_wheel(0.0_dp, 0)
    wheel%speed = 0.2_dp
    wheel%target_spin = 0.5_dp
    wheel%start_time = 1.0_dp
    wheel%ramp_time = 2.0_dp
    call close_to(wheel_drive_factor(wheel, 0.5_dp), 0.0_dp, 0.0_dp, 'at rest before start')
    call close_to(wheel_drive_factor(wheel, 2.0_dp), 0.5_dp, 0.0_dp, 'linear ramp')
    call close_to(wheel_drive_factor(wheel, 3.5_dp), 1.0_dp, 0.0_dp, 'full drive after ramp')
    call place_wheel(wheel, [3.0_dp, 1.0_dp, 0.0_dp], [.true., .true., .false.])
    call close_to(wheel%center(1), 2.0_dp, 1e-15_dp, 'placement wraps x')
    ! dt = 0.3 does not land on the ramp ends; the step integral is still exact.
    dt = 0.3_dp
    do k = 1, 20
      call begin_wheel_step(wheel, [3.0_dp, 1.0_dp, 0.0_dp], [.true., .true., .false.], dt)
    end do
    ! Integral of the drive factor over [0, 6]: ramp 1 + 3 s at full drive = 4.
    call close_to(wheel_travel(wheel, [3.0_dp, 1.0_dp, 0.0_dp]), 0.8_dp, 1e-14_dp, 'travel across the seam')
    call close_to(wheel%angle, 2.0_dp, 1e-14_dp, 'angle integral')
    call close_to(wheel%center(1), modulo(5.8_dp, 3.0_dp), 1e-14_dp, 'wrapped center')
    call close_to(wheel%velocity(1), 0.2_dp, 0.0_dp, 'final speed')
    call close_to(wheel%spin, 0.5_dp, 0.0_dp, 'final spin')
    call close_to(wheel%center(3), 2.0_dp, 0.0_dp, 'fixed height')
  end subroutine drive_kinematics

  function material(friction) result(model)
    real(dp), intent(in) :: friction
    type(contact_model_t) :: model

    model%normal = 'hertz'
    model%young = 1e8_dp
    model%poisson = 0.25_dp
    model%wall_young = 2e8_dp
    model%wall_poisson = 0.3_dp
    model%restitution = 0.5_dp
    model%friction = 0.3_dp
    model%wheel_friction = friction
  end function material

  ! A 3 mm wheel spanning a 1 mm y period, axis at z = 5 mm.
  subroutine lunar_box(d)
    type(domain_t), intent(out) :: d

    d%lengths = [10e-3_dp, 1e-3_dp, 0.0_dp]
    d%periodic = [.true., .true., .false.]
    d%gravity = [0.0_dp, 0.0_dp, -1.62_dp]
    d%wheel%enabled = .true.
    d%wheel%radius = 3e-3_dp
    d%wheel%initial_center = [5e-3_dp, 0.5e-3_dp, 5e-3_dp]
  end subroutine lunar_box

  subroutine sphere_rests_on_rim()
    type(particles_t) :: p
    type(domain_t) :: d
    type(contacts_t) :: contacts
    type(contact_model_t) :: model
    character(len=:), allocatable :: error
    real(dp) :: x(3,1), zero(3,1), r, big, effective_e, effective_r, expected
    integer :: step

    r = 100e-6_dp
    call lunar_box(d)
    big = d%wheel%radius
    x(:,1) = d%wheel%initial_center+[0.0_dp, 0.0_dp, big+r]
    zero = 0
    call initialize_particles(p, r, 3000.0_dp, x, zero, zero)
    model = material(0.5_dp)
    call place_wheel(d%wheel, d%lengths, d%periodic)
    call update_forces(p, d, model, contacts, 0.0_dp, error)
    call no_error(error)
    call wheel_reaction(d%wheel, d%lengths, d%periodic, p, contacts)
    do step = 1, 50000
      call step_dem(p, d, model, contacts, 1e-6_dp, error)
      call no_error(error)
    end do
    call check(contacts%n == 1 .and. contacts%item(1)%j == -1, 'one rim contact')
    effective_e = 1/((1-0.25_dp**2)/1e8_dp+(1-0.3_dp**2)/2e8_dp)
    effective_r = r*big/(r+big)
    expected = (3*p%mass(1)*1.62_dp/(4*effective_e*sqrt(effective_r)))**(2.0_dp/3)
    call close_to(contacts%item(1)%overlap/expected, 1.0_dp, 1e-6_dp, 'Hertz overlap with R*=rR/(r+R), wall modulus')
    call close_to(d%wheel%force(3)/(p%mass(1)*1.62_dp), -1.0_dp, 1e-9_dp, 'wheel carries the weight')
    call close_to(p%position(1,1), x(1,1), 0.0_dp, 'sphere stays on top')
    call close_to(d%wheel%center(3), 5e-3_dp, 0.0_dp, 'fixed wheel keeps its height')
  end subroutine sphere_rests_on_rim

  ! A sphere pressed by gravity onto the top (or, with gravity reversed, the
  ! bottom) of a wheel spinning in place at omega > 0.
  subroutine spin_drags_spheres(top)
    logical, intent(in) :: top
    type(particles_t) :: p
    type(domain_t) :: d
    type(contacts_t) :: contacts
    type(contact_model_t) :: model
    character(len=:), allocatable :: error
    real(dp) :: x(3,1), zero(3,1), r, side, mu, elapsed
    integer :: step

    r = 100e-6_dp
    side = merge(1.0_dp, -1.0_dp, top)
    mu = 0.5_dp
    call lunar_box(d)
    d%gravity = [0.0_dp, 0.0_dp, -1.62_dp*side]
    d%wheel%target_spin = 10.0_dp
    x(:,1) = d%wheel%initial_center+[0.0_dp, 0.0_dp, side*(d%wheel%radius+r)]
    zero = 0
    call initialize_particles(p, r, 3000.0_dp, x, zero, zero)
    model = material(mu)
    call place_wheel(d%wheel, d%lengths, d%periodic)
    call update_forces(p, d, model, contacts, 0.0_dp, error)
    call no_error(error)
    call wheel_reaction(d%wheel, d%lengths, d%periodic, p, contacts)
    do step = 1, 2000
      call step_dem(p, d, model, contacts, 1e-6_dp, error)
      call no_error(error)
    end do
    elapsed = 2000*1e-6_dp
    ! The surface moves at omega R = 0.03 m/s: +x on top, -x at the bottom.
    ! The sphere still slides, so friction gives it mu g t.
    call check(side*p%velocity(1,1) > 0.9_dp*mu*1.62_dp*elapsed, 'friction drags the sphere with the surface')
    call check(side*p%velocity(1,1) < 1.05_dp*mu*1.62_dp*elapsed, 'sliding friction is limited by mu N')
    ! Reaction on the wheel: backward on top, forward (traction) at the bottom;
    ! its torque resists the spin in both cases.
    call check(side*d%wheel%force(1) < 0, 'wheel reaction opposes the surface motion')
    call check(d%wheel%torque(2) < 0, 'reaction torque resists positive spin')
    call close_to(d%wheel%torque(2), -d%wheel%radius*abs(d%wheel%force(1)), 1e-2_dp*d%wheel%radius*abs(d%wheel%force(1)), &
      'torque arm is the radius')
  end subroutine spin_drags_spheres

  subroutine reaction_balances_contacts()
    integer, parameter :: n = 5
    type(particles_t) :: p
    type(domain_t) :: d
    type(wheel_t) :: summed
    type(contacts_t) :: contacts
    type(contact_model_t) :: model
    character(len=:), allocatable :: error
    real(dp) :: x(3,n), v(3,n), w(3,n), r, big, total(3), moment(3), offset(3), scale, theta, corner(3)
    integer :: i, k, step, walls(n)

    r = 100e-6_dp
    call lunar_box(d)
    d%gravity = 0
    big = d%wheel%radius
    d%wheel%grousers = 6
    d%wheel%grouser_height = 300e-6_dp
    d%wheel%grouser_thickness = 100e-6_dp
    d%wheel%initial_angle = 0.1_dp
    d%wheel%speed = 0.05_dp
    d%wheel%target_spin = 20.0_dp
    d%wheel%initial_center(1) = 9.0e-3_dp
    ! Grouser 6 points along theta = 0.1: a sphere at its tip, one in the corner
    ! between its face and the rim, one on the rim, one across the x seam.
    theta = 0.1_dp
    x(:,1) = d%wheel%initial_center+(big+300e-6_dp+0.9_dp*r)*[cos(theta), 0.0_dp, -sin(theta)]
    corner = (big+0.9_dp*r)*[cos(theta), 0.0_dp, -sin(theta)] &
      +(50e-6_dp+0.9_dp*r)*[-sin(theta), 0.0_dp, -cos(theta)]
    x(:,2) = d%wheel%initial_center+corner
    x(:,3) = d%wheel%initial_center+[0.0_dp, 0.2e-3_dp, big+0.95_dp*r]
    x(:,4) = d%wheel%initial_center+(big+0.9_dp*r)*[cos(-0.6_dp), 0.0_dp, -sin(-0.6_dp)]
    x(1,4) = x(1,4)-d%lengths(1)
    x(:,5) = d%wheel%initial_center+[-(big+0.92_dp*r), 0.7e-3_dp, 0.0_dp]
    x(2,:) = modulo(x(2,:), d%lengths(2))
    v = reshape([(0.01_dp*sin(1.0_dp*i), i=1,3*n)], [3, n])
    w = reshape([(50.0_dp*cos(2.0_dp*i), i=1,3*n)], [3, n])
    call initialize_particles(p, r, 3000.0_dp, x, v, w)
    model = material(0.5_dp)
    model%rolling = 'epsd'
    model%rolling_friction = 0.2_dp
    call place_wheel(d%wheel, d%lengths, d%periodic)
    call update_forces(p, d, model, contacts, 0.0_dp, error)
    call no_error(error)
    call wheel_reaction(d%wheel, contacts)
    walls = 0
    do k = 1, contacts%n
      call check(contacts%item(k)%j < 0, 'only wheel contacts')
      walls(contacts%item(k)%i) = walls(contacts%item(k)%i)+1
    end do
    call check(all(walls == [1, 2, 1, 1, 1]), 'corner sphere touches the rim and the grouser')
    call check(any(contacts%item(:contacts%n)%shift(1) == -1), 'contact through the periodic image')
    do step = 0, 30
      if (step > 0) then
        call step_dem(p, d, model, contacts, 2e-8_dp, error)
        call no_error(error)
      end if
      summed = d%wheel
      call wheel_reaction(summed, d%lengths, d%periodic, p, contacts)
      call check(summed%contacts == d%wheel%contacts, 'reaction contact count')
      call check(all(summed%force == d%wheel%force), 'in-loop and standalone reaction forces')
      call check(all(summed%torque == d%wheel%torque), 'in-loop and standalone reaction torques')
      total = 0
      moment = 0
      do i = 1, n
        offset = p%position(:,i)-d%wheel%center
        offset(1) = offset(1)-d%lengths(1)*nint(offset(1)/d%lengths(1))
        offset(2) = offset(2)-d%lengths(2)*nint(offset(2)/d%lengths(2))
        total = total+p%force(:,i)
        moment = moment+cross(offset, p%force(:,i))+p%torque(:,i)
      end do
      scale = maxval(abs(total))+1e-30_dp
      do k = 1, 3
        call close_to(d%wheel%force(k), -total(k), 1e-12_dp*scale, 'wheel force is minus the contact forces')
        call close_to(d%wheel%torque(k), -moment(k), 1e-12_dp*scale*big, 'wheel torque balances the spheres')
      end do
      call check(d%wheel%contacts == 6 .or. step > 0, 'six wheel contacts at the start')
    end do
    call check(maxval(abs(d%wheel%force)) > 0, 'nonzero reaction')
  end subroutine reaction_balances_contacts

  ! A sphere pressed by gravity onto one part of a 2 mm wide wheel without a y
  ! period: one contact with that part, and the flat-wall Hertz overlap (R* = r).
  subroutine rest_on(grousers, angle, point, direction, part, message)
    integer, intent(in) :: grousers, part
    real(dp), intent(in) :: angle, point(3), direction(3)
    character(len=*), intent(in) :: message
    type(particles_t) :: p
    type(domain_t) :: d
    type(contacts_t) :: contacts
    type(contact_model_t) :: model
    character(len=:), allocatable :: error
    real(dp) :: x(3,1), zero(3,1), r, effective_e, expected, weight
    integer :: step, axis

    r = 100e-6_dp
    call lunar_box(d)
    d%periodic = [.true., .false., .false.]
    d%wheel%width = 2e-3_dp
    d%wheel%grousers = grousers
    d%wheel%grouser_height = 300e-6_dp
    d%wheel%grouser_thickness = 100e-6_dp
    d%wheel%initial_angle = angle
    d%gravity = -1.62_dp*direction
    x(:,1) = d%wheel%initial_center+point+r*direction
    zero = 0
    call initialize_particles(p, r, 3000.0_dp, x, zero, zero)
    model = material(0.5_dp)
    call place_wheel(d%wheel, d%lengths, d%periodic)
    call update_forces(p, d, model, contacts, 0.0_dp, error)
    call no_error(error)
    call wheel_reaction(d%wheel, d%lengths, d%periodic, p, contacts)
    do step = 1, 50000
      call step_dem(p, d, model, contacts, 1e-6_dp, error)
      call no_error(error)
    end do
    call check(contacts%n == 1, message//': one contact')
    call check(contacts%item(1)%j == -part, message//': with the expected part')
    effective_e = 1/((1-0.25_dp**2)/1e8_dp+(1-0.3_dp**2)/2e8_dp)
    weight = p%mass(1)*1.62_dp
    expected = (3*weight/(4*effective_e*sqrt(r)))**(2.0_dp/3)
    call close_to(contacts%item(1)%overlap/expected, 1.0_dp, 1e-6_dp, message//': flat-wall Hertz overlap')
    do axis = 1, 3
      call close_to(contacts%item(1)%normal(axis), direction(axis), 1e-9_dp, message//': normal')
      call close_to(d%wheel%force(axis), -weight*direction(axis), 1e-9_dp*weight, message//': reaction')
    end do
  end subroutine rest_on

  subroutine finite_width_rests()
    real(dp) :: big, half, edge(3), up

    big = 3e-3_dp
    half = 1e-3_dp
    edge = [0.0_dp, sqrt(0.5_dp), sqrt(0.5_dp)]
    up = 1.5_dp*pi
    call rest_on(0, 0.0_dp, [1e-3_dp, half, 0.5e-3_dp], [0.0_dp, 1.0_dp, 0.0_dp], 1, 'side face')
    call rest_on(0, 0.0_dp, [0.0_dp, half, big], edge, 1, 'rim edge')
    ! Grouser 4 of 4 points up at theta = 3 pi/2.
    call rest_on(4, up, [0.0_dp, 0.3e-3_dp, big+300e-6_dp], [0.0_dp, 0.0_dp, 1.0_dp], 5, 'grouser tip')
    ! Its side face continues the rim's side face outward: just outside the rim
    ! radius the grouser carries the sphere (the rim edge under it is covered),
    ! just inside it the rim's side face does.
    call rest_on(4, up, [0.0_dp, half, big+1e-7_dp], [0.0_dp, 1.0_dp, 0.0_dp], 5, 'grouser side face')
    call rest_on(4, up, [0.0_dp, half, big-1e-7_dp], [0.0_dp, 1.0_dp, 0.0_dp], 1, 'rim side face under a grouser')
  end subroutine finite_width_rests

  ! A 2 mm wide wheel with six grousers in a 3 mm y period: spheres on both side
  ! faces (one through the y seam), the rim edge, a grouser tip, a grouser side
  ! face, a rim-grouser corner and the cylinder.
  subroutine finite_width_reaction_balances()
    integer, parameter :: n = 7
    type(particles_t) :: p
    type(domain_t) :: d
    type(contacts_t) :: contacts
    type(contact_model_t) :: model
    character(len=:), allocatable :: error
    real(dp) :: x(3,n), v(3,n), w(3,n), r, big, half, h, total(3), moment(3), offset(3), scale, radial(3), tangent(3)
    real(dp) :: theta
    integer :: i, k, step, walls(n)

    r = 100e-6_dp
    call lunar_box(d)
    d%lengths(2) = 3e-3_dp
    d%gravity = 0
    big = d%wheel%radius
    d%wheel%width = 2e-3_dp
    half = 1e-3_dp
    h = 300e-6_dp
    d%wheel%grousers = 6
    d%wheel%grouser_height = h
    d%wheel%grouser_thickness = 100e-6_dp
    d%wheel%initial_angle = 0.1_dp
    d%wheel%speed = 0.05_dp
    d%wheel%target_spin = 20.0_dp
    theta = 0.1_dp
    radial = [cos(theta), 0.0_dp, -sin(theta)]
    tangent = [-sin(theta), 0.0_dp, -cos(theta)]
    x(:,1) = [1e-3_dp, half+0.9_dp*r, 0.5e-3_dp]
    x(:,2) = [-1e-3_dp, -(half+0.9_dp*r), 0.5e-3_dp]
    x(:,3) = [big+0.7_dp*r*sqrt(0.5_dp), half+0.7_dp*r*sqrt(0.5_dp), 0.0_dp]
    x(:,4) = (big+h+0.9_dp*r)*radial+[0.0_dp, 0.3e-3_dp, 0.0_dp]
    x(:,5) = (big+0.9_dp*r)*radial+(50e-6_dp+0.9_dp*r)*tangent+[0.0_dp, -0.5e-3_dp, 0.0_dp]
    theta = 0.1_dp+pi
    x(:,6) = (big+0.5_dp*h)*[cos(theta), 0.0_dp, -sin(theta)]+[0.0_dp, half+0.9_dp*r, 0.0_dp]
    x(:,7) = [0.0_dp, 0.2e-3_dp, big+0.95_dp*r]
    do i = 1, n
      x(:,i) = x(:,i)+d%wheel%initial_center
    end do
    x(2,:) = modulo(x(2,:), d%lengths(2))
    v = reshape([(0.01_dp*sin(1.0_dp*i), i=1,3*n)], [3, n])
    w = reshape([(50.0_dp*cos(2.0_dp*i), i=1,3*n)], [3, n])
    call initialize_particles(p, r, 3000.0_dp, x, v, w)
    model = material(0.5_dp)
    model%rolling = 'epsd'
    model%rolling_friction = 0.2_dp
    call place_wheel(d%wheel, d%lengths, d%periodic)
    call update_forces(p, d, model, contacts, 0.0_dp, error)
    call no_error(error)
    call wheel_reaction(d%wheel, d%lengths, d%periodic, p, contacts)
    walls = 0
    do k = 1, contacts%n
      call check(contacts%item(k)%j < 0, 'finite wheel: only wheel contacts')
      walls(contacts%item(k)%i) = walls(contacts%item(k)%i)+1
    end do
    call check(all(walls == [1, 1, 1, 1, 2, 1, 1]), 'finite wheel: faces, edge, tip, corner and cylinder')
    call check(any(contacts%item(:contacts%n)%shift(2) == 1), 'finite wheel: contact through the y seam')
    call check(abs(contacts%item(contacts%row(3))%normal(2)) > 0.5_dp .and. &
      abs(contacts%item(contacts%row(3))%normal(1)) > 0.5_dp, 'finite wheel: edge normal')
    call check(contacts%item(contacts%row(6))%j == -4, 'finite wheel: side face of grouser 3')
    do step = 0, 30
      if (step > 0) then
        call step_dem(p, d, model, contacts, 2e-8_dp, error)
        call no_error(error)
      end if
      total = 0
      moment = 0
      do i = 1, n
        offset = p%position(:,i)-d%wheel%center
        offset(1) = offset(1)-d%lengths(1)*nint(offset(1)/d%lengths(1))
        offset(2) = offset(2)-d%lengths(2)*nint(offset(2)/d%lengths(2))
        total = total+p%force(:,i)
        moment = moment+cross(offset, p%force(:,i))+p%torque(:,i)
      end do
      scale = maxval(abs(total))+1e-30_dp
      do k = 1, 3
        call close_to(d%wheel%force(k), -total(k), 1e-12_dp*scale, 'finite wheel force balances the spheres')
        call close_to(d%wheel%torque(k), -moment(k), 1e-12_dp*scale*big, 'finite wheel torque balances the spheres')
      end do
    end do
    call check(d%wheel%contacts == contacts%n, 'reaction counts every wheel contact')
  end subroutine finite_width_reaction_balances

  ! Rigid two-bead bodies around a wheel: the bead forces and torques, summed per
  ! body as the clump simulator does, balance the wheel's reaction. Close bead
  ! contacts of one body with one wheel part share one pull-off force.
  subroutine clump_reaction_balances()
    integer, parameter :: nb = 3, n = 2*nb
    type(particles_t) :: p
    type(domain_t) :: d
    type(contacts_t) :: contacts
    type(contact_model_t) :: model
    character(len=:), allocatable :: error
    real(dp) :: centre(3,nb), arm(3,nb), velocity(3,nb), spin(3,nb), x(3,n), v(3,n), w(3,n), offset(3,n)
    real(dp) :: force(3,nb), torque(3,nb), total(3), moment(3), relative(3), r, big, h, radial(3), tangent(3), scale
    integer :: b, k, m, axis, rim_scales, grouser_scales

    r = 100e-6_dp
    call lunar_box(d)
    d%gravity = 0
    big = d%wheel%radius
    h = 300e-6_dp
    d%wheel%grousers = 6
    d%wheel%grouser_height = h
    d%wheel%grouser_thickness = 100e-6_dp
    d%wheel%initial_angle = 0.1_dp
    d%wheel%speed = 0.05_dp
    d%wheel%target_spin = 20.0_dp
    d%wheel%initial_center(1) = 9.0e-3_dp
    radial = [cos(0.1_dp), 0.0_dp, -sin(0.1_dp)]
    tangent = [-sin(0.1_dp), 0.0_dp, -cos(0.1_dp)]
    ! Body 1 lies across the rim top (beads 40 um apart along y), body 2 stands
    ! on the tip of grouser 6, body 3 lies along y on the rim through the x seam.
    centre(:,1) = [0.0_dp, 0.0_dp, big+0.9_dp*r]
    arm(:,1) = [0.0_dp, 20e-6_dp, 0.0_dp]
    centre(:,2) = (big+h+0.9_dp*r+150e-6_dp)*radial
    arm(:,2) = 150e-6_dp*radial
    centre(:,3) = (big+0.9_dp*r)*[cos(-0.6_dp), 0.0_dp, -sin(-0.6_dp)]+[0.0_dp, 0.3e-3_dp, 0.0_dp]
    arm(:,3) = [0.0_dp, 150e-6_dp, 0.0_dp]
    centre(:,3) = centre(:,3)-arm(:,3)
    do b = 1, nb
      centre(:,b) = centre(:,b)+d%wheel%initial_center
      velocity(:,b) = 0.01_dp*[sin(1.0_dp*b), cos(2.0_dp*b), sin(3.0_dp*b)]
      spin(:,b) = 30.0_dp*[cos(1.0_dp*b), sin(2.0_dp*b), cos(3.0_dp*b)]
      do m = 1, 2
        k = 2*(b-1)+m
        offset(:,k) = merge(-1.0_dp, 1.0_dp, m == 1)*arm(:,b)
        x(:,k) = centre(:,b)+offset(:,k)
        v(:,k) = velocity(:,b)+cross(spin(:,b), offset(:,k))
        w(:,k) = spin(:,b)
      end do
    end do
    x(1,5:6) = x(1,5:6)-d%lengths(1)
    x(2,:) = modulo(x(2,:), d%lengths(2))
    call initialize_particles(p, r, 3000.0_dp, x, v, w)
    ! Beads carry their body's mass and inertia, as in the clump simulator.
    allocate(p%owner(n), p%owner_radius(nb))
    p%owner = [1, 1, 2, 2, 3, 3]
    p%owner_radius = 2*r
    p%mass = 2*p%mass(1)
    p%inertia = 5*p%inertia(1)
    model = material(0.5_dp)
    model%adhesion%model = 'constant'
    model%adhesion%force = 1e-7_dp
    call place_wheel(d%wheel, d%lengths, d%periodic)
    call update_forces(p, d, model, contacts, 0.0_dp, error)
    call no_error(error)
    call wheel_reaction(d%wheel, d%lengths, d%periodic, p, contacts)
    ! Body 1: two rim contacts, body 2: one grouser contact, body 3: two rim contacts.
    call check(contacts%n == 5 .and. all(contacts%item(:contacts%n)%j < 0), 'clump beads touch only the wheel')
    call check(d%wheel%contacts == 5, 'every bead contact reacts on the wheel')
    rim_scales = 0
    grouser_scales = 0
    do k = 1, contacts%n
      if (p%owner(contacts%item(k)%i) == 1) then
        if (abs(contacts%item(k)%adhesion_scale-0.5_dp) < 1e-15_dp) rim_scales = rim_scales+1
      else if (contacts%item(k)%j == -7) then
        if (contacts%item(k)%adhesion_scale == 1.0_dp) grouser_scales = grouser_scales+1
      end if
    end do
    call check(rim_scales == 2, 'close rim contacts of one body share one pull-off')
    call check(grouser_scales == 1, 'the grouser contact keeps its own pull-off')
    force = 0
    torque = 0
    do k = 1, n
      b = p%owner(k)
      force(:,b) = force(:,b)+p%force(:,k)
      torque(:,b) = torque(:,b)+p%torque(:,k)+cross(offset(:,k), p%force(:,k))
    end do
    total = 0
    moment = 0
    do b = 1, nb
      relative = centre(:,b)-d%wheel%center
      if (b == 3) relative(1) = relative(1)-d%lengths(1)
      relative(1) = relative(1)-d%lengths(1)*nint(relative(1)/d%lengths(1))
      total = total+force(:,b)
      moment = moment+cross(relative, force(:,b))+torque(:,b)
    end do
    scale = maxval(abs(total))
    call check(scale > 0, 'nonzero clump reaction')
    do axis = 1, 3
      call close_to(d%wheel%force(axis), -total(axis), 1e-12_dp*scale, 'wheel force balances the clumps')
      call close_to(d%wheel%torque(axis), -moment(axis), 1e-12_dp*scale*big, 'wheel torque balances the clumps')
    end do
  end subroutine clump_reaction_balances

  subroutine load_reaches_equilibrium()
    type(particles_t) :: p
    type(domain_t) :: d
    type(contacts_t) :: contacts
    type(contact_model_t) :: model
    character(len=:), allocatable :: error
    real(dp) :: x(3,2), zero(3,2), r, weight
    integer :: step

    r = 100e-6_dp
    call lunar_box(d)
    d%floor%enabled = .true.
    d%wheel%load_mode = .true.
    weight = (4*pi/3)*3000*r**3*1.62_dp
    d%wheel%load = 10*weight
    d%wheel%mass = d%wheel%load/1.62_dp
    d%wheel%initial_center(3) = 2*r+d%wheel%radius
    x(:,1) = [5e-3_dp, 0.25e-3_dp, r]
    x(:,2) = [5e-3_dp, 0.75e-3_dp, r]
    zero = 0
    call initialize_particles(p, r, 3000.0_dp, x, zero, zero)
    model = material(0.5_dp)
    call place_wheel(d%wheel, d%lengths, d%periodic)
    call update_forces(p, d, model, contacts, 0.0_dp, error)
    call no_error(error)
    call wheel_reaction(d%wheel, d%lengths, d%periodic, p, contacts)
    do step = 1, 200000
      call step_dem(p, d, model, contacts, 1e-6_dp, error)
      call no_error(error)
    end do
    call close_to(d%wheel%force(3)/d%wheel%load, 1.0_dp, 1e-4_dp, 'spheres carry the wheel load')
    call check(abs(d%wheel%velocity(3)) < 1e-7_dp, 'wheel comes to rest')
    call check(d%wheel%center(3) < 2*r+d%wheel%radius, 'loaded wheel sinks into the spheres')
    call check(contacts%n == 4, 'two floor and two wheel contacts')
  end subroutine load_reaches_equilibrium
end program test_wheel
