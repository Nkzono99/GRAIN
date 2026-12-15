! SPDX-License-Identifier: MPL-2.0
! Kinematic rover wheel: a rigid rim and grouser plates with a prescribed forward
! speed and spin about +y, and a fixed or load-driven height. Its parts act on the
! spheres as walls with contact partner ids j = -part (rim: part 1, grouser k:
! part 1+k). See docs/reference/models.md#車輪.
module grain_wheel
  use grain_kinds, only: dp, i64, pi
  use grain_vectors, only: cross
  use grain_walls, only: plane_t, plane_distance
  use grain_particles, only: particles_t
  use grain_contact_types, only: contacts_t
  use grain_parallel, only: worker_count
  implicit none
  private
  public :: wheel_t, wheel_parts, wheel_outer_radius, wheel_near, wheel_part_geometry, wheel_wall_radius
  public :: wheel_part_offset, under_grouser
  public :: wheel_lever, wheel_surface_velocity, wheel_drive_factor, place_wheel, begin_wheel_step
  public :: end_wheel_step, wheel_reaction, sample_wheel, wheel_floor_clearance, wheel_applied_slip, wheel_travel

  interface wheel_reaction
    module procedure accumulated_reaction, sum_wheel_contacts
  end interface

  type :: wheel_t
    logical :: enabled = .false.
    ! Geometry [m]: rim radius and width (0: the rim spans the periodic y length
    ! and has no side faces); grouser plates reach grouser_height beyond the rim.
    real(dp) :: radius = 0.0_dp, width = 0.0_dp
    integer :: grousers = 0
    real(dp) :: grouser_height = 0.0_dp, grouser_thickness = 0.0_dp
    ! Drive: forward speed [m/s] and spin about +y [rad/s] after the ramp.
    real(dp) :: speed = 0.0_dp, target_spin = 0.0_dp
    real(dp) :: start_time = 0.0_dp, ramp_time = 0.0_dp
    ! vertical = "load": M z'' = Fz - load; otherwise the height stays fixed.
    logical :: load_mode = .false.
    real(dp) :: load = 0.0_dp, mass = 0.0_dp
    real(dp) :: initial_center(3) = 0.0_dp, initial_angle = 0.0_dp
    ! Largest separation beyond contact at which a wheel contact can persist
    ! (JKR); the search and the reaction look this far beyond each radius.
    real(dp) :: reach_margin = 0.0_dp
    ! State at the current integer time. step counts the steps since the wheel
    ! was placed; turns counts the periodic x crossings of the center.
    integer(i64) :: step = 0_i64, turns = 0_i64
    real(dp) :: center(3) = 0.0_dp, angle = 0.0_dp
    real(dp) :: velocity(3) = 0.0_dp, spin = 0.0_dp
    ! Mean velocity and spin over the last step: the contact history uses them
    ! as it uses the particles' half-step velocities.
    real(dp) :: velocity_mid(3) = 0.0_dp, spin_mid = 0.0_dp
    ! Reaction of the particles: force [N], torque about the center [N m], contacts.
    real(dp) :: force(3) = 0.0_dp, torque(3) = 0.0_dp
    integer :: contacts = 0
    ! Sums over the steps since the last wheel output row.
    real(dp) :: force_sum(3) = 0.0_dp, torque_sum(3) = 0.0_dp
    integer(i64) :: samples = 0_i64
  end type wheel_t

contains

  pure integer function wheel_parts(wheel) result(parts)
    type(wheel_t), intent(in) :: wheel

    parts = 0
    if (wheel%enabled) parts = 1+wheel%grousers
  end function wheel_parts

  ! Largest distance of the wheel surface from its axis.
  pure real(dp) function wheel_outer_radius(wheel) result(outer)
    type(wheel_t), intent(in) :: wheel

    outer = wheel%radius
    if (wheel%grousers > 0) outer = max(outer, hypot(wheel%radius+wheel%grouser_height, wheel%grouser_thickness/2))
  end function wheel_outer_radius

  ! Offset of a point from the nearest periodic image of the wheel center
  ! (center + shift*lengths) on the periodic x and y axes.
  pure subroutine wheel_offset(wheel, lengths, periodic, position, offset, shift)
    type(wheel_t), intent(in) :: wheel
    real(dp), intent(in) :: lengths(3), position(3)
    logical, intent(in) :: periodic(3)
    real(dp), intent(out) :: offset(3)
    integer, intent(out) :: shift(3)
    integer :: axis

    offset = position-wheel%center
    shift = 0
    do axis = 1, 2
      if (.not. periodic(axis)) cycle
      shift(axis) = nint(offset(axis)/lengths(axis))
      offset(axis) = offset(axis)-real(shift(axis), dp)*lengths(axis)
    end do
  end subroutine wheel_offset

  ! False when no wheel part lies within reach of the point. Most spheres of a
  ! bed fail the bounding box around the axis before any further arithmetic.
  pure logical function wheel_near(wheel, lengths, periodic, position, reach) result(near)
    type(wheel_t), intent(in) :: wheel
    real(dp), intent(in) :: lengths(3), position(3), reach
    logical, intent(in) :: periodic(3)
    real(dp) :: offset(3), limit
    integer :: shift(3)

    call wheel_offset(wheel, lengths, periodic, position, offset, shift)
    limit = wheel_outer_radius(wheel)+reach
    near = .false.
    if (abs(offset(1)) >= limit .or. abs(offset(3)) >= limit) return
    if (wheel%width > 0) then
      if (abs(offset(2)) >= wheel%width/2+reach) return
    end if
    near = hypot(offset(1), offset(3)) < limit
  end function wheel_near

  ! Distance from a sphere center to wheel part `part` (1: rim, 1+k: grouser k),
  ! the unit normal from the part toward the center, and the wheel image the
  ! sphere sees. distance <= 0: the center is inside the part. A part is
  ! inactive where another part covers its closest point: grouser points inside
  ! the rim cylinder, and rim edge points under a grouser.
  pure subroutine wheel_part_geometry(wheel, lengths, periodic, part, position, distance, normal, shift, active)
    type(wheel_t), intent(in) :: wheel
    real(dp), intent(in) :: lengths(3), position(3)
    logical, intent(in) :: periodic(3)
    integer, intent(in) :: part
    real(dp), intent(out) :: distance, normal(3)
    integer, intent(out) :: shift(3)
    logical, intent(out) :: active
    real(dp) :: offset(3)

    call wheel_offset(wheel, lengths, periodic, position, offset, shift)
    call wheel_part_offset(wheel, part, offset, distance, normal, active)
  end subroutine wheel_part_geometry

  ! Signed distance and surface projection in a fixed wheel image. A level-set
  ! body must use the same image for all its nodes and for the contact lever.
  pure subroutine wheel_part_offset(wheel, part, offset, distance, normal, active)
    type(wheel_t), intent(in) :: wheel
    integer, intent(in) :: part
    real(dp), intent(in) :: offset(3)
    real(dp), intent(out) :: distance, normal(3)
    logical, intent(out) :: active

    if (part == 1) then
      call rim_geometry(wheel, offset, distance, normal, active)
    else
      call grouser_geometry(wheel, part-1, offset, distance, normal, active)
    end if
  end subroutine wheel_part_offset

  pure subroutine rim_geometry(wheel, offset, distance, normal, active)
    type(wheel_t), intent(in) :: wheel
    real(dp), intent(in) :: offset(3)
    real(dp), intent(out) :: distance, normal(3)
    logical, intent(out) :: active
    real(dp) :: s, radial(3), q_radial, q_axial, side

    s = hypot(offset(1), offset(3))
    radial = [0.0_dp, 0.0_dp, 1.0_dp]
    if (s > tiny(1.0_dp)) radial = [offset(1)/s, 0.0_dp, offset(3)/s]
    active = .true.
    q_radial = s-wheel%radius
    if (wheel%width <= 0) then
      distance = q_radial
      normal = radial
      return
    end if
    q_axial = abs(offset(2))-wheel%width/2
    side = sign(1.0_dp, offset(2))
    if (q_radial > 0 .and. q_axial > 0) then
      ! Circular edge between the cylindrical surface and a side face.
      distance = hypot(q_radial, q_axial)
      normal = (q_radial*radial+[0.0_dp, q_axial*side, 0.0_dp])/distance
      active = .not. under_grouser(wheel, wheel%radius*radial)
    else if (q_radial >= q_axial) then
      distance = q_radial
      normal = radial
    else
      distance = q_axial
      normal = [0.0_dp, side, 0.0_dp]
    end if
  end subroutine rim_geometry

  ! A rim point (offset from the axis in the xz plane) lies under a grouser plate.
  pure logical function under_grouser(wheel, point) result(covered)
    type(wheel_t), intent(in) :: wheel
    real(dp), intent(in) :: point(3)
    real(dp) :: radial(3), tangent(3)
    integer :: k

    covered = .false.
    do k = 1, wheel%grousers
      call grouser_axes(wheel, k, radial, tangent)
      if (dot_product(point, radial) > 0 .and. abs(dot_product(point, tangent)) <= wheel%grouser_thickness/2) then
        covered = .true.
        return
      end if
    end do
  end function under_grouser

  ! Grouser k at angle theta_w + 2 pi k/N. The radial axis turns about +y
  ! with the wheel: theta = 0 points to +x, theta = pi/2 to -z.
  pure subroutine grouser_axes(wheel, k, radial, tangent)
    type(wheel_t), intent(in) :: wheel
    integer, intent(in) :: k
    real(dp), intent(out) :: radial(3), tangent(3)
    real(dp) :: theta

    theta = wheel%angle+2*pi*real(k, dp)/real(wheel%grousers, dp)
    radial = [cos(theta), 0.0_dp, -sin(theta)]
    tangent = [-sin(theta), 0.0_dp, -cos(theta)]   ! +y x radial: motion for positive spin
  end subroutine grouser_axes

  ! Box of the plate: radially from R/2 to R+h (the part inside the rim never
  ! acts), tangentially +-t/2, across the wheel width (unbounded when width = 0).
  pure subroutine grouser_box(wheel, middle, half)
    type(wheel_t), intent(in) :: wheel
    real(dp), intent(out) :: middle, half(3)
    real(dp) :: inner, outer

    inner = wheel%radius/2
    outer = wheel%radius+wheel%grouser_height
    middle = (inner+outer)/2
    half = [(outer-inner)/2, wheel%grouser_thickness/2, wheel%width/2]
  end subroutine grouser_box

  pure subroutine grouser_geometry(wheel, k, offset, distance, normal, active)
    type(wheel_t), intent(in) :: wheel
    integer, intent(in) :: k
    real(dp), intent(in) :: offset(3)
    real(dp), intent(out) :: distance, normal(3)
    logical, intent(out) :: active
    real(dp) :: radial(3), tangent(3), middle, half(3), local(3), closest(3), difference(3), q(3), direction(3)
    integer :: dims, m

    call grouser_axes(wheel, k, radial, tangent)
    call grouser_box(wheel, middle, half)
    local = [dot_product(offset, radial)-middle, dot_product(offset, tangent), offset(2)]
    dims = 3
    if (wheel%width <= 0) dims = 2
    q(:dims) = abs(local(:dims))-half(:dims)
    closest = local
    direction = 0.0_dp
    if (any(q(:dims) > 0)) then
      closest(:dims) = max(-half(:dims), min(half(:dims), local(:dims)))
      difference = local-closest
      distance = norm2(difference(:dims))
      direction(:dims) = difference(:dims)/distance
    else
      m = maxloc(q(:dims), dim=1)
      distance = q(m)
      direction(m) = sign(1.0_dp, local(m))
      closest(m) = sign(half(m), local(m))
    end if
    normal = direction(1)*radial+direction(2)*tangent+[0.0_dp, direction(3), 0.0_dp]
    active = hypot(middle+closest(1), closest(2)) >= wheel%radius
  end subroutine grouser_geometry

  ! Curvature radius of the wall at a contact: the rim's cylindrical surface
  ! (normal without a y component) has radius R; faces and edges count as flat (0).
  pure real(dp) function wheel_wall_radius(wheel, j, normal) result(radius)
    type(wheel_t), intent(in) :: wheel
    integer, intent(in) :: j
    real(dp), intent(in) :: normal(3)

    radius = 0.0_dp
    if (j == -1 .and. normal(2) == 0.0_dp) radius = wheel%radius
  end function wheel_wall_radius

  ! Contact point minus the center of the wheel image: the contact point lies on
  ! the part's surface at arm (the distance) from the sphere center along -normal.
  pure function wheel_lever(wheel, lengths, position, shift, arm, normal) result(lever)
    type(wheel_t), intent(in) :: wheel
    real(dp), intent(in) :: lengths(3), position(3), arm, normal(3)
    integer, intent(in) :: shift(3)
    real(dp) :: lever(3)
    integer :: axis

    lever = position-wheel%center-arm*normal
    do axis = 1, 2
      if (shift(axis) /= 0) lever(axis) = lever(axis)-real(shift(axis), dp)*lengths(axis)
    end do
  end function wheel_lever

  ! Velocity of the wheel surface at a lever: V + Omega e_y x lever, using the
  ! step means (mid) or the values at the current integer time.
  pure function wheel_surface_velocity(wheel, lever, mid) result(velocity)
    type(wheel_t), intent(in) :: wheel
    real(dp), intent(in) :: lever(3)
    logical, intent(in) :: mid
    real(dp) :: velocity(3)

    if (mid) then
      velocity = wheel%velocity_mid+wheel%spin_mid*[lever(3), 0.0_dp, -lever(1)]
    else
      velocity = wheel%velocity+wheel%spin*[lever(3), 0.0_dp, -lever(1)]
    end if
  end function wheel_surface_velocity

  ! Fraction of the target speed and spin at time t after placement:
  ! 0 before start_time, then linear up to 1 over ramp_time.
  pure real(dp) function wheel_drive_factor(wheel, t) result(factor)
    type(wheel_t), intent(in) :: wheel
    real(dp), intent(in) :: t

    if (t < wheel%start_time) then
      factor = 0.0_dp
    else if (wheel%ramp_time <= 0 .or. t >= wheel%start_time+wheel%ramp_time) then
      factor = 1.0_dp
    else
      factor = (t-wheel%start_time)/wheel%ramp_time
    end if
  end function wheel_drive_factor

  ! Exact integral of the drive factor over [t0, t1] = one step of length dt.
  pure real(dp) function drive_integral(wheel, t0, t1, dt) result(value)
    type(wheel_t), intent(in) :: wheel
    real(dp), intent(in) :: t0, t1, dt
    real(dp) :: ramp_end, a, b

    ramp_end = wheel%start_time+wheel%ramp_time
    value = 0.0_dp
    if (t1 <= wheel%start_time) return
    if (t0 >= ramp_end) then
      value = dt
      return
    end if
    if (wheel%ramp_time > 0) then
      a = max(t0, wheel%start_time)
      b = min(t1, ramp_end)
      if (b > a) value = (b-a)*((a-wheel%start_time)+(b-wheel%start_time))/(2*wheel%ramp_time)
    end if
    a = max(t0, ramp_end)
    if (t1 > a) value = value+(t1-a)
  end function drive_integral

  ! Put the wheel at its configured pose, at rest unless the drive starts at once.
  subroutine place_wheel(wheel, lengths, periodic)
    type(wheel_t), intent(inout) :: wheel
    real(dp), intent(in) :: lengths(3)
    logical, intent(in) :: periodic(3)
    real(dp) :: factor

    wheel%center = wheel%initial_center
    wheel%turns = 0
    if (periodic(1)) then
      wheel%turns = floor(wheel%center(1)/lengths(1), kind=i64)
      wheel%center(1) = modulo(wheel%center(1), lengths(1))
    end if
    wheel%angle = wheel%initial_angle
    wheel%step = 0
    factor = wheel_drive_factor(wheel, 0.0_dp)
    wheel%velocity = [wheel%speed*factor, 0.0_dp, 0.0_dp]
    wheel%spin = wheel%target_spin*factor
    wheel%velocity_mid = wheel%velocity
    wheel%spin_mid = wheel%spin
    wheel%force = 0
    wheel%torque = 0
    wheel%contacts = 0
    wheel%force_sum = 0
    wheel%torque_sum = 0
    wheel%samples = 0
  end subroutine place_wheel

  ! First part of a step, before the particles' first half kick: kick the
  ! height with the previous force, move the wheel to the end of the step
  ! (exact drive integral) and predict its final velocity.
  subroutine begin_wheel_step(wheel, lengths, periodic, dt)
    type(wheel_t), intent(inout) :: wheel
    real(dp), intent(in) :: lengths(3), dt
    logical, intent(in) :: periodic(3)
    real(dp) :: t0, t1, moved, vertical, factor

    t0 = real(wheel%step, dp)*dt
    t1 = real(wheel%step+1, dp)*dt
    moved = drive_integral(wheel, t0, t1, dt)
    vertical = 0.0_dp
    if (wheel%load_mode) vertical = wheel%velocity(3)+0.5_dp*dt*(wheel%force(3)-wheel%load)/wheel%mass
    wheel%center(1) = wheel%center(1)+wheel%speed*moved
    if (periodic(1)) then
      wheel%turns = wheel%turns+floor(wheel%center(1)/lengths(1), kind=i64)
      wheel%center(1) = modulo(wheel%center(1), lengths(1))
    end if
    wheel%center(3) = wheel%center(3)+dt*vertical
    wheel%angle = wheel%angle+wheel%target_spin*moved
    ! velocity_mid(3) keeps the half-step vertical velocity for end_wheel_step.
    wheel%velocity_mid = [wheel%speed*moved/dt, 0.0_dp, vertical]
    wheel%spin_mid = wheel%target_spin*moved/dt
    factor = wheel_drive_factor(wheel, t1)
    wheel%velocity = [wheel%speed*factor, 0.0_dp, vertical]
    if (wheel%load_mode) wheel%velocity(3) = vertical+0.5_dp*dt*(wheel%force(3)-wheel%load)/wheel%mass
    wheel%spin = wheel%target_spin*factor
    wheel%step = wheel%step+1
  end subroutine begin_wheel_step

  ! Final half kick of the height with the force at the end of the step.
  subroutine end_wheel_step(wheel, dt)
    type(wheel_t), intent(inout) :: wheel
    real(dp), intent(in) :: dt

    if (wheel%load_mode) wheel%velocity(3) = wheel%velocity_mid(3)+0.5_dp*dt*(wheel%force(3)-wheel%load)/wheel%mass
  end subroutine end_wheel_step

  ! The two-argument form is for use immediately after update_forces.
  ! A standalone contact list can still be reduced with the explicit geometry.
  subroutine accumulated_reaction(wheel, contacts)
    type(wheel_t), intent(inout) :: wheel
    type(contacts_t), intent(in) :: contacts
    wheel%force = contacts%wheel_force
    wheel%torque = contacts%wheel_torque
    wheel%contacts = contacts%wheel_contacts
  end subroutine accumulated_reaction

  ! Reaction of the current contact forces on the wheel, summed in contact
  ! order. The contact list and its forces are the same on every rank. Only
  ! the rows of spheres the search could pair with the wheel (the same reach,
  ! the same positions) are read; wheel contacts end each row. The threads only
  ! mark those rows, so the sum does not depend on the thread count.
  subroutine sum_wheel_contacts(wheel, lengths, periodic, particles, contacts)
    type(wheel_t), intent(inout) :: wheel
    real(dp), intent(in) :: lengths(3)
    logical, intent(in) :: periodic(3)
    type(particles_t), intent(in) :: particles
    type(contacts_t), intent(in) :: contacts
    real(dp) :: force(3), lever(3)
    logical, allocatable :: near(:)
    integer :: i, k, first, n, workers

    wheel%force = 0
    wheel%torque = 0
    wheel%contacts = 0
    if (contacts%n == 0 .or. .not. allocated(contacts%row)) return
    n = size(particles%id)
    allocate(near(n))
    workers = worker_count(n, 8192)
    !$omp parallel do default(none) num_threads(workers) if(workers > 1) schedule(static) &
    !$omp& shared(n, near, wheel, lengths, periodic, particles)
    do i = 1, n
      near(i) = wheel_near(wheel, lengths, periodic, particles%position(:, i), particles%radius(i)+wheel%reach_margin)
    end do
    !$omp end parallel do
    do i = 1, n
      if (.not. near(i)) cycle
      first = contacts%row(i+1)
      do while (first > contacts%row(i))
        if (contacts%item(first-1)%j >= 0) exit
        first = first-1
      end do
      do k = first, contacts%row(i+1)-1
        associate (contact => contacts%item(k))
          force = contact%fn*contact%normal+contact%ft
          lever = wheel_lever(wheel, lengths, particles%position(:, i), contact%shift, contact%arm_i, contact%normal)
          wheel%force = wheel%force-force
          wheel%torque = wheel%torque-cross(lever, force)-contact%mr
          wheel%contacts = wheel%contacts+1
        end associate
      end do
    end do
  end subroutine sum_wheel_contacts

  ! Add the reaction at the end of a step to the sums for the next output row.
  subroutine sample_wheel(wheel)
    type(wheel_t), intent(inout) :: wheel

    wheel%force_sum = wheel%force_sum+wheel%force
    wheel%torque_sum = wheel%torque_sum+wheel%torque
    wheel%samples = wheel%samples+1
  end subroutine sample_wheel

  ! Height of the wheel's lowest point above the floor (negative: below it).
  pure real(dp) function wheel_floor_clearance(wheel, floor) result(clearance)
    type(wheel_t), intent(in) :: wheel
    type(plane_t), intent(in) :: floor
    real(dp) :: down(3), radial(3), tangent(3), middle, half(3), reach, along
    integer :: k

    down = -floor%normal
    reach = wheel%radius*hypot(down(1), down(3))
    if (wheel%width > 0) then
      reach = reach+wheel%width/2*abs(down(2))
    else if (down(2) /= 0) then
      reach = huge(1.0_dp)
    end if
    call grouser_box(wheel, middle, half)
    do k = 1, wheel%grousers
      call grouser_axes(wheel, k, radial, tangent)
      along = dot_product(radial, down)
      reach = max(reach, middle*along+half(1)*abs(along)+half(2)*abs(dot_product(tangent, down)) &
        +half(3)*abs(down(2)))
    end do
    clearance = plane_distance(floor, wheel%center)-reach
  end function wheel_floor_clearance

  ! Slip of the current drive, (omega R - v)/max(|omega R|, |v|): 1 - v/(omega R)
  ! when the rim is faster than the axle (driving), 0 at rest.
  pure real(dp) function wheel_applied_slip(wheel) result(slip)
    type(wheel_t), intent(in) :: wheel
    real(dp) :: rim, scale

    rim = wheel%spin*wheel%radius
    scale = max(abs(rim), abs(wheel%velocity(1)))
    slip = 0.0_dp
    if (scale > 0) slip = (rim-wheel%velocity(1))/scale
  end function wheel_applied_slip

  ! Forward distance travelled since placement, across periodic x crossings.
  pure real(dp) function wheel_travel(wheel, lengths) result(travel)
    type(wheel_t), intent(in) :: wheel
    real(dp), intent(in) :: lengths(3)

    travel = wheel%center(1)-wheel%initial_center(1)
    if (wheel%turns /= 0) travel = travel+real(wheel%turns, dp)*lengths(1)
  end function wheel_travel
end module grain_wheel
