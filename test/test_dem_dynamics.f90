! SPDX-License-Identifier: MPL-2.0
program test_dem_dynamics
  use grain_kinds, only: dp, pi
  use grain_particles, only: particles_t, initialize_particles
  use grain_domain, only: domain_t
  use grain_contacts, only: contacts_t
  use grain_contact_force, only: contact_model_t, update_forces
  use grain_integrator, only: step_dem
  use grain_vectors, only: cross, norm
  use test_support, only: check, close_to, no_error
  implicit none

  call head_on('hertz', 1.0_dp)
  call head_on('linear', 1.0_dp)
  call head_on('hertz', 0.9_dp)
  call head_on('linear', 0.8_dp)
  call damped_oscillator()
  call oblique_sliding()
  call slope(.false.)
  call slope(.true.)
  call tangential_oscillator()
  print '(a)', 'PASS: V1, V2 sliding limit, V3 (no rolling resistance), V4 and tangential integration'
contains
  function material(normal, restitution, friction, young) result(model)
    character(len=*), intent(in) :: normal
    real(dp), intent(in) :: restitution, friction, young
    type(contact_model_t) :: model
    model%normal = normal
    model%young = young
    model%wall_young = young
    model%restitution = restitution
    model%friction = friction
  end function material

  subroutine head_on(normal, restitution)
    character(len=*), intent(in) :: normal
    real(dp), intent(in) :: restitution
    type(particles_t) :: p
    type(domain_t) :: d
    type(contact_model_t) :: model
    type(contacts_t) :: contacts
    character(len=:), allocatable :: error
    real(dp) :: x(3,2), v(3,2), w(3,2), radius, mass, effective_e, k, delta_max, tc, dt
    real(dp) :: speed, actual_e, expected_e, beta, max_overlap, tolerance, measured_tc
    integer :: step
    logical :: touched

    radius = 35e-6_dp
    speed = 0.02_dp
    x = 0.0_dp
    x(1,:) = [-radius, radius]
    v = 0.0_dp
    v(1,:) = [speed/2, -speed/2]
    w = 0.0_dp
    call initialize_particles(p, radius, 3000.0_dp, x, v, w)
    d%gravity = 0.0_dp
    model = material(normal, restitution, 0.0_dp, 1e8_dp)
    mass = p%mass(1)/2
    effective_e = model%young / (2*(1-model%poisson**2))
    k = (4.0_dp/3) * effective_e * sqrt(radius/2)
    delta_max = (5*mass*speed**2/(4*k))**0.4_dp
    tc = 0.8_dp*gamma(0.4_dp)*sqrt(pi)/gamma(0.9_dp) * delta_max/speed
    if (normal == 'linear') then
      k = k * sqrt(0.05_dp*radius)
      tc = pi * sqrt(mass/k)
      delta_max = speed * sqrt(mass/k)
    end if
    dt = tc/4000
    call update_forces(p, d, model, contacts, 0.0_dp, error)
    call no_error(error)
    touched = .false.
    max_overlap = 0.0_dp
    do step = 1, 12000
      call step_dem(p, d, model, contacts, dt, error)
      call no_error(error)
      if (contacts%n > 0) then
        touched = .true.
        max_overlap = max(max_overlap, contacts%item(1)%overlap)
        call check(contacts%item(1)%fn >= 0, 'no tensile force without adhesion')
      else if (touched) then
        exit
      end if
    end do
    call check(touched .and. step <= 12000, 'collision finishes')
    actual_e = (p%velocity(1,2)-p%velocity(1,1))/speed
    expected_e = restitution
    tolerance = 2e-5_dp
    if (restitution < 1) then
      if (normal == 'linear') then
        beta = -log(restitution)/sqrt(pi*pi+log(restitution)**2)
        ! Zero force at theta=pi-2*asin(beta), then ballistic separation.
        expected_e = exp(-beta*(pi-2*asin(beta))/sqrt(1-beta**2))
        tolerance = 3e-4_dp
      else
        ! Tsuji's empirical fit and non-tensile clipping are approximate.
        tolerance = 0.01_dp
      end if
    end if
    call close_to(actual_e, expected_e, tolerance, 'normal restitution')
    call close_to(sum(p%velocity(1,:)), 0.0_dp, 1e-14_dp, 'pair momentum conservation')
    measured_tc = real(step, dp)*dt
    if (restitution >= 1) then
      call close_to(measured_tc/tc, 1.0_dp, 0.001_dp, 'elastic contact duration')
      call close_to(max_overlap/delta_max, 1.0_dp, 2e-5_dp, 'elastic maximum overlap')
    end if
    print '(3a,3(a,es12.4))', 'V1 ', normal, ':', ' e=', actual_e, ' duration=', measured_tc, &
      ' max_overlap=', max_overlap
  end subroutine head_on

  subroutine damped_oscillator()
    type(particles_t) :: p
    type(domain_t) :: d
    type(contact_model_t) :: model
    type(contacts_t) :: contacts
    character(len=:), allocatable :: error
    real(dp) :: x(3,1), zero(3,1), k, equilibrium, amplitude, frequency, alpha, wd, dt, time
    real(dp) :: expected_z, expected_v, zerror, verror
    integer :: step

    model = material('linear', 0.8_dp, 0.0_dp, 1e5_dp)
    k = (4.0_dp/3) * model%young/(2*(1-model%poisson**2)) * sqrt(0.05_dp)
    equilibrium = 1/k
    amplitude = 0.1_dp * equilibrium
    frequency = sqrt(k)
    alpha = -log(0.8_dp)/sqrt(pi*pi+log(0.8_dp)**2) * frequency
    wd = sqrt(frequency**2-alpha**2)
    dt = (2*pi/frequency)/2000
    d%floor%enabled = .true.
    d%gravity = [0.0_dp, 0.0_dp, -1.0_dp]
    x(:,1) = [0.0_dp, 0.0_dp, 1-equilibrium-amplitude]
    zero = 0
    call initialize_particles(p, 1.0_dp, 3/(4*pi), x, zero, zero)
    call update_forces(p, d, model, contacts, 0.0_dp, error)
    call no_error(error)
    zerror = 0
    verror = 0
    do step = 1, 5000
      call step_dem(p, d, model, contacts, dt, error)
      call no_error(error)
      time = step*dt
      expected_z = 1-equilibrium-amplitude*exp(-alpha*time)*(cos(wd*time)+alpha/wd*sin(wd*time))
      expected_v = amplitude*exp(-alpha*time)*frequency**2/wd*sin(wd*time)
      zerror = max(zerror, abs(p%position(3,1)-expected_z)/amplitude)
      verror = max(verror, abs(p%velocity(3,1)-expected_v)/(amplitude*frequency))
    end do
    call close_to(zerror, 0.0_dp, 3e-5_dp, 'V4 damped displacement waveform')
    call close_to(verror, 0.0_dp, 3e-5_dp, 'V4 damped velocity waveform')
    print '(a,2es12.4)', 'V4 normalized maximum position/velocity errors: ', zerror, verror
  end subroutine damped_oscillator

  subroutine oblique_sliding()
    type(particles_t) :: p
    type(domain_t) :: d
    type(contact_model_t) :: model
    type(contacts_t) :: contacts
    character(len=:), allocatable :: error
    real(dp) :: x(3,1), v(3,1), w(3,1), dt, normal_impulse, predicted_spin, k, delta_max, mean_delta
    integer :: step
    logical :: touched

    ! Elastic gross sliding: the analytic Coulomb impulse assumes no dashpot
    ! transient or partial sticking during compression.
    model = material('hertz', 1.0_dp, 0.2_dp, 1e7_dp)
    d%gravity = 0
    d%floor%enabled = .true.
    x(:,1) = [0.0_dp, 0.0_dp, 1.0_dp]
    v(:,1) = [1.0_dp, 0.0_dp, -0.1_dp]
    w = 0
    call initialize_particles(p, 1.0_dp, 3/(4*pi), x, v, w)
    call update_forces(p, d, model, contacts, 0.0_dp, error)
    call no_error(error)
    dt = 1e-6_dp
    touched = .false.
    do step = 1, 10000
      call step_dem(p, d, model, contacts, dt, error)
      call no_error(error)
      if (contacts%n > 0) then
        touched = .true.
      else if (touched) then
        exit
      end if
    end do
    call check(touched .and. step <= 10000, 'V2 oblique collision finishes')
    normal_impulse = p%velocity(3,1) - v(3,1)
    ! The torque arm is R-delta. Hertz energy conservation gives the
    ! force-impulse-weighted mean overlap: delta_max * B(7/5,1/2)/2.
    k = (4.0_dp/3)*model%young/(2*(1-model%poisson**2))
    delta_max = (5*v(3,1)**2/(4*k))**0.4_dp
    mean_delta = delta_max * gamma(1.4_dp)*sqrt(pi)/(2*gamma(1.9_dp))
    predicted_spin = 2.5_dp * model%friction * normal_impulse * (1-mean_delta)
    call close_to(p%velocity(1,1), v(1,1)-model%friction*normal_impulse, 1e-5_dp, 'V2 sliding impulse')
    call close_to(p%omega(2,1), predicted_spin, 2e-6_dp, 'V2 sliding spin impulse with finite contact arm')
    call check(p%velocity(1,1)-p%omega(2,1) > 0, 'V2 remains in gross sliding regime')
    print '(a,3es12.4)', 'V2 outgoing vx, vz, wy: ', p%velocity(1,1), p%velocity(3,1), p%omega(2,1)
  end subroutine oblique_sliding

  subroutine slope(rolling)
    logical, intent(in) :: rolling
    type(particles_t) :: p
    type(domain_t) :: d
    type(contact_model_t) :: model
    type(contacts_t) :: contacts
    character(len=:), allocatable :: error
    real(dp) :: x(3,1), v(3,1), w(3,1), tangent(3), normal(3), k, kt, shear, overlap, arm
    real(dp) :: angle, acceleration, angular_accel, initial_speed, dt, time, fn, ft
    integer :: step

    angle = pi/6
    normal = [sin(angle), 0.0_dp, cos(angle)]
    tangent = [cos(angle), 0.0_dp, -sin(angle)]
    d%floor%enabled = .true.
    d%floor%normal = normal
    d%gravity = [0.0_dp, 0.0_dp, -1.0_dp]
    model = material('linear', 0.8_dp, 0.05_dp, 1e6_dp)
    if (rolling) model%friction = 0.5_dp
    k = (4.0_dp/3)*model%young/(2*(1-model%poisson**2))*sqrt(0.05_dp)
    fn = cos(angle)
    overlap = fn/k
    arm = 1-overlap
    initial_speed = 1
    if (rolling) initial_speed = 0
    x(:,1) = arm * normal
    v(:,1) = initial_speed*tangent
    w = 0
    call initialize_particles(p, 1.0_dp, 3/(4*pi), x, v, w)
    call update_forces(p, d, model, contacts, 0.0_dp, error)
    call no_error(error)
    call check(contacts%n == 1, 'V3 floor contact')
    if (rolling) then
      acceleration = sin(angle)/(1+0.4_dp/arm**2)
      ft = -0.4_dp*acceleration/arm**2
      shear = model%young/(2*(1+model%poisson))
      kt = 8*(shear/(2*(2-model%poisson)))*sqrt(overlap)
      contacts%item(1)%tangent = -ft/kt*tangent
      call update_forces(p, d, model, contacts, 0.0_dp, error)
      call no_error(error)
    else
      ft = -model%friction*fn
      acceleration = sin(angle) + ft
    end if
    angular_accel = -arm*ft/0.4_dp
    dt = 1e-5_dp
    time = 2000*dt
    do step = 1, 2000
      call step_dem(p, d, model, contacts, dt, error)
      call no_error(error)
    end do
    call close_to(dot_product(p%velocity(:,1), tangent), initial_speed+acceleration*time, &
      2e-7_dp, 'V3 slope translational acceleration')
    call close_to(dot_product(p%omega(:,1), cross(normal,tangent)), angular_accel*time, &
      5e-7_dp, 'V3 slope rotational acceleration')
    if (rolling) call close_to(norm(p%velocity(:,1)-cross(arm*p%omega(:,1),normal)), &
      0.0_dp, 2e-7_dp, 'V3 rolling without slip')
    print '(a,l1,a,es12.4)', 'V3 rolling=', rolling, ' speed=', dot_product(p%velocity(:,1),tangent)
  end subroutine slope

  subroutine tangential_oscillator()
    type(particles_t) :: p
    type(domain_t) :: d
    type(contact_model_t) :: model
    type(contacts_t) :: contacts
    character(len=:), allocatable :: error
    real(dp) :: x(3,1), v(3,1), w(3,1), k, kt, shear, arm, delta, frequency, dt, time, u0, expected
    integer :: step

    model = material('linear', 1.0_dp, 10.0_dp, 1e5_dp)
    d%floor%enabled = .true.
    d%gravity = [0.0_dp, 0.0_dp, -1.0_dp]
    k = (4.0_dp/3)*model%young/(2*(1-model%poisson**2))*sqrt(0.05_dp)
    delta = 1/k
    arm = 1-delta
    shear = model%young/(2*(1+model%poisson))
    kt = 8*(shear/(2*(2-model%poisson)))*sqrt(delta)
    frequency = sqrt(kt*(1+arm**2/0.4_dp))
    u0 = 0.001_dp
    x(:,1) = [0.0_dp, 0.0_dp, arm]
    v(:,1) = [u0, 0.0_dp, 0.0_dp]
    w = 0
    call initialize_particles(p, 1.0_dp, 3/(4*pi), x, v, w)
    call update_forces(p, d, model, contacts, 0.0_dp, error)
    call no_error(error)
    dt = 2*pi/frequency/2000
    do step = 1, 3500
      call step_dem(p, d, model, contacts, dt, error)
      call no_error(error)
      time = step*dt
      expected = u0/frequency*sin(frequency*time)
      call close_to(contacts%item(1)%tangent(1), expected, 6e-6_dp*u0/frequency, 'tangential spring phase')
    end do
  end subroutine tangential_oscillator
end program test_dem_dynamics
