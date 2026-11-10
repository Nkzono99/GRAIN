! SPDX-License-Identifier: MPL-2.0
program test_oblique_maw
  use grain_kinds, only: dp,pi
  use grain_particles, only: particles_t,initialize_particles
  use grain_domain, only: domain_t
  use grain_contacts, only: contacts_t
  use grain_contact_force, only: contact_model_t,update_forces
  use grain_integrator, only: step_dem
  use test_support, only: check,close_to,no_error
  implicit none
  ! Maw, Barber & Fawcett (1976), Fig. 2, homogeneous sphere nu=0.3.
  ! Digitised graph readings (~0.04 uncertainty), plus finite spring-grid error:
  ! acceptance: |psi_out - reference| <= 0.06 over stick/slip transitions.
  real(dp), parameter :: incident(12) = [0.25_dp,0.5_dp,1.0_dp,1.5_dp,2.0_dp,2.5_dp, &
    3.0_dp,3.5_dp,4.0_dp,4.5_dp,4.765_dp,5.5_dp]
  real(dp), parameter :: reference(12) = [0.03_dp,0.06_dp,-0.05_dp,-0.45_dp,-0.88_dp,-1.18_dp, &
    -1.40_dp,-1.48_dp,-1.45_dp,-1.22_dp,-1.0_dp,-0.265_dp]
  real(dp) :: values(12), coarse(12)
  integer :: i
  do i=1,size(incident)
    call impact(incident(i),2000,coarse(i))
    call impact(incident(i),4000,values(i))
    print '(a,4f12.6)', 'V2 psi_in, psi_out, Maw, error: ',incident(i),values(i),reference(i),values(i)-reference(i)
    call close_to(values(i),coarse(i),0.003_dp,'V2 time-step convergence')
  end do
  call check(maxval(abs(values-reference)) <= 0.06_dp,'V2 Maw oblique impact curve (MDR plus graph uncertainty)')
contains
  subroutine impact(psi,resolution,output)
    real(dp), intent(in) :: psi
    integer, intent(in) :: resolution
    real(dp), intent(out) :: output
    type(particles_t) :: p
    type(domain_t) :: d
    type(contacts_t) :: c
    type(contact_model_t) :: m
    character(len=:), allocatable :: error
    real(dp) :: x(3,1),v(3,1),w(3,1),scale,k,delta,tc,dt
    integer :: step
    logical :: touched
    m%normal = 'hertz'
    m%tangential = 'mdr'
    m%young = 1e10_dp
    m%wall_young = m%young
    m%poisson = 0.3_dp
    m%wall_poisson = 0.3_dp
    m%friction = 0.2_dp
    d%gravity = 0
    d%floor%enabled = .true.
    scale = 2*(1-m%poisson)/(m%friction*(2-m%poisson))
    x(:,1) = [0.0_dp,0.0_dp,1.0_dp]
    v(:,1) = [psi*0.1_dp/scale,0.0_dp,-0.1_dp]
    w = 0
    call initialize_particles(p,1.0_dp,3/(4*pi),x,v,w)
    k = (4.0_dp/3)*m%young/(2*(1-m%poisson**2))
    delta = (5*0.1_dp**2/(4*k))**0.4_dp
    tc = 0.8_dp*gamma(0.4_dp)*sqrt(pi)/gamma(0.9_dp)*delta/0.1_dp
    dt = tc/resolution
    call update_forces(p,d,m,c,0.0_dp,error)
    call no_error(error)
    touched = .false.
    do step=1,2*resolution
      call step_dem(p,d,m,c,dt,error)
      call no_error(error)
      if (c%n > 0) touched = .true.
      if (touched .and. c%n == 0) exit
    end do
    call check(touched .and. c%n == 0,'V2 impact finishes')
    output = scale*(p%velocity(1,1)-p%omega(2,1))/0.1_dp
  end subroutine
end program
