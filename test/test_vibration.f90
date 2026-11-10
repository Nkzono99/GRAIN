! SPDX-License-Identifier: MPL-2.0
program test_vibration
  use grain_kinds, only: dp, pi
  use grain_vibration, only: vibration_t, box_motion, vibration_end
  use grain_particles, only: particles_t, initialize_particles
  use grain_domain, only: domain_t
  use grain_contacts, only: contacts_t
  use grain_contact_force, only: contact_model_t, update_forces, contact_coefficients
  use grain_integrator, only: step_gravity, step_dem
  use test_support, only: check, close_to, no_error
  implicit none
  type(vibration_t) :: drive
  real(dp) :: x(3),v(3),a(3),xm(3),vm(3),am(3),xp(3),vp(3),ap(3),time,h,e1,e2
  integer :: k
  drive%enabled = .true.
  drive%amplitude = [0.01_dp,-0.02_dp,0.03_dp]
  drive%frequency_hz = 3
  drive%start_time = 0.1_dp
  drive%cycles = 6
  drive%ramp_cycles = 2
  h = 1.0e-6_dp
  do k=1,3
    time = drive%start_time+real(k,dp)*0.5_dp
    call box_motion(drive,time,x,v,a)
    call box_motion(drive,time-h,xm,vm,am)
    call box_motion(drive,time+h,xp,vp,ap)
    call check(maxval(abs((xp-xm)/(2*h)-v)) < 1e-8_dp,'analytic box velocity, including both ramps')
    call check(maxval(abs((vp-vm)/(2*h)-a)) < 1e-7_dp,'analytic box acceleration, including both ramps')
  end do
  call box_motion(drive,drive%start_time,x,v,a)
  call check(maxval(abs(x)+abs(v)+abs(a)) == 0,'smooth start at rest')
  call box_motion(drive,vibration_end(drive),x,v,a)
  call check(maxval(abs(x)+abs(v)+abs(a)) == 0,'smooth stop at rest')
  call free_particle_error(10000,.false.,e1)
  call free_particle_error(20000,.false.,e2)
  call check(e1 < 2e-5_dp .and. e2 < 0.26_dp*e1,'free-flight acceleration has second-order convergence')
  call free_particle_error(10000,.true.,e1)
  call free_particle_error(20000,.true.,e2)
  call check(e1 < 2e-5_dp .and. e2 < 0.26_dp*e1,'DEM kicks use old and new box acceleration')
  call driven_contact_error(1000,e1)
  call driven_contact_error(2000,e2)
  call check(e1 < 1e-6_dp .and. e2 < 0.27_dp*e1,'driven linear floor contact has second-order convergence')
  print '(a)', 'PASS: smooth box motion, inertial-force sign and free/contact second-order integration'
contains
  subroutine free_particle_error(n,use_dem,maximum_error)
    integer, intent(in) :: n
    logical, intent(in) :: use_dem
    real(dp), intent(out) :: maximum_error
    type(particles_t) :: p
    type(domain_t) :: domain
    type(contact_model_t) :: model
    type(contacts_t) :: contacts
    character(len=:), allocatable :: error
    real(dp) :: zeros(3,1),initial(3,1),base(3),old(3),dt,t,q(3),qd(3),qdd(3),expected(3)
    integer :: step
    zeros = 0
    initial(:,1) = [0.0_dp,0.0_dp,10.0_dp]
    base = [0.0_dp,0.0_dp,-1.62_dp]
    domain%gravity = base
    model%normal = 'none'
    call initialize_particles(p,1.0_dp,1.0_dp,initial,zeros,zeros)
    call update_forces(p,domain,model,contacts,0.0_dp,error)
    call no_error(error)
    dt = 2.5_dp/n
    maximum_error = 0
    do step=1,n
      old = domain%gravity
      t = step*dt
      call box_motion(drive,t,q,qd,qdd)
      domain%gravity = base-qdd
      if (use_dem) then
        call step_dem(p,domain,model,contacts,dt,error)
        call no_error(error)
      else
        call step_gravity(p,old,dt,domain%gravity)
      end if
      expected = initial(:,1)+0.5_dp*base*t*t-q
      maximum_error = max(maximum_error,maxval(abs(p%position(:,1)-expected)), &
        maxval(abs(p%velocity(:,1)-(base*t-qd))))
    end do
  end subroutine

  subroutine driven_contact_error(n,maximum_error)
    integer, intent(in) :: n
    real(dp), intent(out) :: maximum_error
    type(particles_t) :: p
    type(domain_t) :: domain
    type(contact_model_t) :: model
    type(contacts_t) :: contacts
    type(vibration_t) :: motion
    character(len=:), allocatable :: error
    real(dp) :: zeros(3,1),initial(3,1),dt,t,t0,q(3),qd(3),qdd(3),kn,kt,cn,ct
    real(dp) :: omega,omega0,particular,equilibrium,expected_z,expected_v
    integer :: step
    zeros = 0
    model%normal = 'linear'
    model%young = 1e5_dp
    model%wall_young = model%young
    domain%floor%enabled = .true.
    call contact_coefficients(model,.true.,1.0_dp,1.0_dp,1.0_dp,model%reference_overlap_ratio,kn,kt,cn,ct)
    equilibrium = 1-1/kn
    initial(:,1) = [0.0_dp,0.0_dp,equilibrium]
    call initialize_particles(p,1.0_dp,3/(4*pi),initial,zeros,zeros)
    motion%enabled = .true.
    motion%amplitude = [0.0_dp,0.0_dp,1e-5_dp]
    motion%frequency_hz = 10
    motion%ramp_cycles = 1
    t0 = 0.2_dp ! Stay in the constant-envelope part; start at rest in equilibrium.
    omega = 2*pi*motion%frequency_hz
    omega0 = sqrt(kn)
    particular = motion%amplitude(3)*omega**2/(kn-omega**2)
    call box_motion(motion,t0,q,qd,qdd)
    domain%gravity = [0.0_dp,0.0_dp,-1.0_dp]-qdd
    call update_forces(p,domain,model,contacts,0.0_dp,error)
    call no_error(error)
    dt = 0.05_dp/n
    maximum_error = 0
    do step=1,n
      t = t0+step*dt
      call box_motion(motion,t,q,qd,qdd)
      domain%gravity = [0.0_dp,0.0_dp,-1.0_dp]-qdd
      call step_dem(p,domain,model,contacts,dt,error)
      call no_error(error)
      call check(contacts%n == 1,'driven contact stays compressed')
      expected_z = equilibrium+particular*(sin(omega*t)-omega/omega0*sin(omega0*(t-t0)))
      expected_v = particular*omega*(cos(omega*t)-cos(omega0*(t-t0)))
      maximum_error = max(maximum_error,abs(p%position(3,1)-expected_z),abs(p%velocity(3,1)-expected_v))
    end do
  end subroutine
end program test_vibration
