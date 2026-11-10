! SPDX-License-Identifier: MPL-2.0
program test_adhesion_rolling
  use grain_kinds, only: dp, pi
  use grain_particles, only: particles_t, initialize_particles
  use grain_domain, only: domain_t
  use grain_contacts, only: contacts_t
  use grain_contact_force, only: contact_model_t, update_forces
  use grain_adhesion, only: jkr_potential
  use grain_integrator, only: step_dem
  use grain_vectors, only: cross, norm
  use test_support, only: check, close_to, no_error
  implicit none
  call pull_test('constant')
  call pull_test('jkr')
  call stick_bounce(0.8_dp)
  call stick_bounce(1.2_dp)
  call constant_stick_bounce(0.8_dp)
  call constant_stick_bounce(1.2_dp)
  call epsd_static()
  call rolling_limit('epsd')
  call rolling_limit('constant')
  print '(a)', 'PASS: V3 EPSD/static rolling, V6 pull-off and constant/JKR stick-bounce'
contains
  subroutine setup(p,d,m,c)
    type(particles_t), intent(out) :: p
    type(domain_t), intent(out) :: d
    type(contact_model_t), intent(out) :: m
    type(contacts_t), intent(out) :: c
    real(dp) :: x(3,1), zero(3,1)
    x(:,1) = [0.0_dp,0.0_dp,0.9999_dp]
    zero = 0
    call initialize_particles(p,1.0_dp,3/(4*pi),x,zero,zero)
    d%gravity = 0
    d%floor%enabled = .true.
    m%normal = 'hertz'
    m%young = 1e5_dp
    m%wall_young = m%young
    m%friction = 0.5_dp
    c%n = 0
  end subroutine

  subroutine constant_stick_bounce(factor)
    real(dp), intent(in) :: factor
    type(particles_t) :: p
    type(domain_t) :: d
    type(contact_model_t) :: m
    type(contacts_t) :: c
    character(len=:), allocatable :: error
    real(dp) :: beta, lo, hi, q, critical, expected, scale, dt, previous
    integer :: k, refinement
    logical :: touched, escaped
    beta = -log(0.5_dp)/sqrt(pi*pi+log(0.5_dp)**2)
    lo = 0
    hi = 20
    ! Independent closed-form damped oscillator until the tensile cap;
    ! thereafter stopping distance v^2/2 gives capture versus separation.
    do k=1,60
      q = (lo+hi)/2
      if (constant_rebound_squared(q,beta) > 0) then
        hi = q
      else
        lo = q
      end if
    end do
    critical = (lo+hi)/2
    scale = 1e-3_dp ! Fc/sqrt(m*kn), with m=1 and kn=1 below
    expected = scale*sqrt(max(0.0_dp,constant_rebound_squared(factor*critical,beta)))
    previous = 0
    do refinement=1,2
      call setup(p,d,m,c)
      m%normal = 'linear'
      m%young = 1.5_dp*(1-m%poisson**2)/sqrt(m%reference_overlap_ratio)
      m%wall_young = m%young
      m%restitution = 0.5_dp
      m%friction = 0
      m%adhesion%model = 'constant'
      m%adhesion%force = scale
      p%position(3,1) = 1
      p%velocity(3,1) = -factor*critical*scale
      dt = 1e-3_dp/refinement
      call update_forces(p,d,m,c,0.0_dp,error)
      call no_error(error)
      touched = .false.
      escaped = .false.
      do k=1,20000*refinement
        call step_dem(p,d,m,c,dt,error)
        call no_error(error)
        if (c%n > 0) touched = .true.
        if (touched .and. c%n == 0) then
          escaped = .true.
          exit
        end if
      end do
      call check(touched,'V6 constant-Fc collision touches')
      call check(escaped .eqv. (factor > 1),'V6 constant-Fc analytic sticking threshold')
      if (escaped) then
        call close_to(p%velocity(3,1),expected,0.003_dp*scale,'V6 constant-Fc analytic rebound')
        if (refinement == 2) call close_to(p%velocity(3,1),previous,0.002_dp*scale,'V6 constant-Fc dt refinement')
        previous = p%velocity(3,1)
      end if
    end do
    print '(a,f4.1,a,l1,a,es12.4)', 'V6 constant vin/vcrit=',factor,' escaped=',escaped,' vcrit=',critical*scale
  end subroutine

  real(dp) function constant_rebound_squared(q,beta) result(energy)
    real(dp), intent(in) :: q,beta
    real(dp) :: t,lo,hi,y,v
    integer :: k,j
    energy = -1
    ! Dimensionless y''+2 beta y'+y=1, y(0)=0, y'(0)=q.
    ! The exact solution first reaches the cap at y+2 beta y'=0.
    do k=1,4000
      t = k*(4*pi/4000)
      call oscillator(t,q,beta,y,v)
      if (y+2*beta*v >= 0) cycle
      lo = (k-1)*(4*pi/4000)
      hi = t
      do j=1,50
        t = (lo+hi)/2
        call oscillator(t,q,beta,y,v)
        if (y+2*beta*v > 0) then
          lo = t
        else
          hi = t
        end if
      end do
      call oscillator((lo+hi)/2,q,beta,y,v)
      energy = v*v-2*y
      return
    end do
  end function

  subroutine oscillator(t,q,beta,y,v)
    real(dp), intent(in) :: t,q,beta
    real(dp), intent(out) :: y,v
    real(dp) :: wd,a
    wd = sqrt(1-beta*beta)
    a = (q-beta)/wd
    y = 1+exp(-beta*t)*(-cos(wd*t)+a*sin(wd*t))
    v = exp(-beta*t)*(q*cos(wd*t)+(wd-beta*a)*sin(wd*t))
  end subroutine

  subroutine pull_test(kind)
    character(len=*), intent(in) :: kind
    type(particles_t) :: p
    type(domain_t) :: d
    type(contact_model_t) :: m
    type(contacts_t) :: c
    character(len=:), allocatable :: error
    real(dp) :: e, w, fc, ap, ac, delta, gap, radius, force_min
    integer :: k
    call setup(p,d,m,c)
    e = m%young/(2*(1-m%poisson**2))
    radius = p%radius(1)
    w = 0.01_dp
    fc = 1.5_dp*pi*w*radius
    m%adhesion%model = kind
    m%adhesion%force = fc
    m%adhesion%work = w
    call update_forces(p,d,m,c,0.0_dp,error)
    call no_error(error)
    if (kind == 'constant') then
      p%position(3,1) = 1-1e-12_dp
      call update_forces(p,d,m,c,0.0_dp,error)
      call no_error(error)
      call close_to(c%item(1)%fn,-fc,fc*1e-8_dp,'V6 constant pull-off')
      call check(norm(c%item(1)%ft) <= m%friction*fc, 'adhesive friction remains defined in tension')
      gap = 0
    else
      ! Johnson et al.: minimum load at a^3=9*pi*W*R^2/(8*E*).
      ap = (9*pi*w*radius**2/(8*e))**(1.0_dp/3)
      delta = ap**2/radius-sqrt(2*pi*w*ap/e)
      p%position(3,1) = radius-delta
      call update_forces(p,d,m,c,0.0_dp,error)
      call no_error(error)
      call check(c%n == 1, 'JKR retains a previously formed contact at negative overlap')
      call close_to(c%item(1)%fn,-fc,fc*1e-10_dp,'V6 JKR pull-off')
      ! Sample the entire stable force/displacement branch independently in a.
      ac = (pi*w*radius**2/(8*e))**(1.0_dp/3)
      gap = 3*ac**2/radius
      force_min = 0
      do k=1,1000
        delta = 1e-3_dp-(1e-3_dp+gap)*real(k,dp)/1001
        p%position(3,1) = radius-delta
        call update_forces(p,d,m,c,0.0_dp,error)
        call no_error(error)
        call check(c%n == 1, 'JKR stable branch does not break early')
        force_min = min(force_min,c%item(1)%fn)
      end do
      call close_to(force_min,-fc,fc*0.001_dp,'V6 sampled minimum tensile load')
    end if
    p%position(3,1) = radius+gap+1e-10_dp
    call update_forces(p,d,m,c,0.0_dp,error)
    call no_error(error)
    call check(c%n == 0,'adhesive contact ruptures')
    p%position(3,1) = radius+gap/2+1e-12_dp
    call update_forces(p,d,m,c,0.0_dp,error)
    call no_error(error)
    call check(c%n == 0,'no adhesive force before geometrical first touch')
    print '(3a,es12.4)', 'V6 ',kind,' pull-off=',fc
  end subroutine

  subroutine stick_bounce(factor)
    real(dp), intent(in) :: factor
    type(particles_t) :: p
    type(domain_t) :: d
    type(contact_model_t) :: m
    type(contacts_t) :: c
    character(len=:), allocatable :: error
    real(dp) :: e,w,a0,ac,barrier,critical,dt,expected,vin
    integer :: k
    logical :: touched, escaped
    call setup(p,d,m,c)
    m%friction = 0
    m%adhesion%model = 'jkr'
    w = 0.01_dp
    m%adhesion%work = w
    e = m%young/(2*(1-m%poisson**2))
    a0 = (2*pi*w/e)**(1.0_dp/3)
    ac = a0/4**(2.0_dp/3)
    ! Energy integral along the JKR stable branch, including snap-in/out.
    barrier = jkr_potential(ac,1.0_dp,e,w)-jkr_potential(a0,1.0_dp,e,w)
    critical = sqrt(2*barrier/p%mass(1))
    vin = factor*critical
    p%position(3,1) = 1
    p%velocity(3,1) = -vin
    dt = 1e-6_dp
    call update_forces(p,d,m,c,0.0_dp,error)
    call no_error(error)
    touched = .false.
    escaped = .false.
    do k=1,400000
      call step_dem(p,d,m,c,dt,error)
      call no_error(error)
      if (c%n > 0) touched = .true.
      if (touched .and. c%n == 0) then
        escaped = .true.
        exit
      end if
    end do
    call check(touched,'V6 adhesive collision touches')
    call check(escaped .eqv. (factor > 1),'V6 capture/bounce threshold from JKR energy barrier')
    if (escaped) then
      expected = sqrt(vin**2-critical**2)
      call close_to(p%velocity(3,1),expected,0.003_dp*critical,'V6 adhesive rebound speed')
    end if
    print '(a,f4.1,a,l1,a,es12.4)', 'V6 vin/vcrit=',factor,' escaped=',escaped,' vcrit=',critical
  end subroutine

  subroutine epsd_static()
    type(particles_t) :: p
    type(domain_t) :: d
    type(contact_model_t) :: m
    type(contacts_t) :: c
    character(len=:), allocatable :: error
    real(dp) :: normal(3), tangent(3), theta, e, overlap, arm
    integer :: k
    call setup(p,d,m,c)
    theta = 0.05_dp
    normal = [sin(theta),0.0_dp,cos(theta)]
    tangent = [cos(theta),0.0_dp,-sin(theta)]
    d%floor%normal = normal
    d%gravity = [0.0_dp,0.0_dp,-1.0_dp]
    m%rolling = 'epsd'
    m%rolling_friction = 0.2_dp
    m%rolling_damping = 0.5_dp
    m%restitution = 0.6_dp
    e = m%young/(2*(1-m%poisson**2))
    overlap = (cos(theta)/(4*e/3))**(2.0_dp/3)
    p%position(:,1) = (1-overlap)*normal
    call update_forces(p,d,m,c,0.0_dp,error)
    call no_error(error)
    do k=1,60000
      call step_dem(p,d,m,c,1e-4_dp,error)
      call no_error(error)
    end do
    arm = dot_product(p%position(:,1),normal)
    call close_to(norm(p%velocity(:,1)),0.0_dp,2e-6_dp,'V3 EPSD sphere comes to rest on slope')
    call close_to(norm(p%omega(:,1)),0.0_dp,2e-6_dp,'V3 EPSD angular velocity comes to rest')
    call close_to(dot_product(c%item(1)%ft,tangent),-sin(theta),2e-6_dp,'V3 static tangential force balance')
    call close_to(dot_product(c%item(1)%mr,cross(normal,tangent)),-arm*sin(theta), &
      2e-6_dp,'V3 static rolling torque balance')
    print '(a,es12.4)', 'V3 EPSD final speed=',norm(p%velocity(:,1))
  end subroutine

  subroutine rolling_limit(kind)
    character(len=*), intent(in) :: kind
    type(particles_t) :: p
    type(domain_t) :: d
    type(contact_model_t) :: m
    type(contacts_t) :: c
    character(len=:), allocatable :: error
    real(dp) :: limit
    call setup(p,d,m,c)
    m%friction = 0
    m%rolling = kind
    m%rolling_friction = 0.1_dp
    p%omega(:,1) = [1.0_dp,0.0_dp,3.0_dp]
    call update_forces(p,d,m,c,10.0_dp,error)
    call no_error(error)
    limit = m%rolling_friction*c%item(1)%fn
    call close_to(c%item(1)%mr(1),-limit,limit*1e-12_dp,'rolling mobilisation torque')
    call close_to(c%item(1)%mr(3),0.0_dp,1e-14_dp,'twisting resistance is disabled')
    call check(dot_product(c%item(1)%mr,p%omega(:,1)) < 0,'rolling torque dissipates energy')
    if (kind == 'epsd') then
      p%omega = 0
      call update_forces(p,d,m,c,0.0_dp,error)
      call no_error(error)
      call close_to(c%item(1)%mr(1),-limit,limit*1e-12_dp,'EPSD retains static moment')
    end if
  end subroutine
end program test_adhesion_rolling
