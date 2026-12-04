! SPDX-License-Identifier: MPL-2.0
module grain_deposition
  use grain_kinds, only: dp, i64, pi
  use grain_particles, only: particles_t, initialize_particles, set_radii, append_particle
  use grain_domain, only: domain_t
  use grain_contact_types, only: contacts_t
  use grain_vectors, only: norm
  implicit none
  private
  public :: deposition_t, deposition_state_t, initialize_deposition, insert_rain, measure_state, uniform
  public :: check_settling

  type :: deposition_t
    character(len=24) :: mode = 'explicit', distribution = 'fixed'
    character(len=8) :: bounds_mode = 'truncate'
    character(len=12) :: kinetic_scope = 'total'
    integer :: count = 0, seed = 42
    real(dp) :: radius_min = 0, radius_max = 0, radius_std = 0, log_sigma = 0.2_dp
    real(dp), allocatable :: radius_edges(:), radius_cdf(:)
    real(dp) :: interval = 0.001_dp, height = 1e-4_dp, speed = 0.0_dp
    real(dp) :: kinetic_tolerance = 1e-20_dp, force_tolerance = 1e-3_dp, overlap_tolerance = 1e-3_dp
    real(dp) :: pre_adhesion_kinetic_tolerance = 1e-20_dp, pre_adhesion_force_tolerance = 1e-3_dp
    integer :: check_interval = 1000, quiet_checks = 20, min_steps = 0
  end type

  type :: deposition_state_t
    integer(i64) :: rng = 42_i64
    real(dp) :: next_release = 0
    integer :: inserted = 0, quiet = 0
    logical :: adhesion_active = .true., converged = .false.
  end type
contains
  ! Both sphere and rigid-body runners use the same adhesion and rest criteria.
  ! The caller supplies the kinetic energy appropriate to the configured scope.
  subroutine check_settling(settings, state, step, time, ready_time, n, kinetic, overlap, force_ratio, enable_adhesion)
    type(deposition_t), intent(in) :: settings
    type(deposition_state_t), intent(inout) :: state
    integer(i64), intent(in) :: step
    real(dp), intent(in) :: time, ready_time, kinetic, overlap, force_ratio
    integer, intent(in) :: n
    logical, intent(out) :: enable_adhesion
    real(dp) :: kinetic_limit, force_limit

    enable_adhesion = .false.
    if (time < ready_time) then
      state%quiet = 0
      return
    end if
    if (settings%mode == 'explicit' .or. n /= settings%count .or. step < settings%min_steps) return

    kinetic_limit = settings%kinetic_tolerance
    force_limit = settings%force_tolerance
    if (.not. state%adhesion_active) then
      kinetic_limit = settings%pre_adhesion_kinetic_tolerance
      force_limit = settings%pre_adhesion_force_tolerance
    end if
    if (kinetic <= kinetic_limit .and. overlap <= settings%overlap_tolerance .and. force_ratio <= force_limit) then
      state%quiet = state%quiet+1
    else
      state%quiet = 0
    end if
    if (state%quiet < settings%quiet_checks) return

    if (state%adhesion_active) then
      state%converged = .true.
    else
      state%adhesion_active = .true.
      state%quiet = 0
      enable_adhesion = .true.
    end if
  end subroutine check_settling

  ! Park-Miller with int64 multiplication (no signed overflow); independent
  ! of compiler random_number implementation. State range: 1 .. 2147483646.
  real(dp) function uniform(state) result(u)
    integer(i64), intent(inout) :: state
    state = modulo(16807_i64*state,2147483647_i64)
    u = real(state,dp)/2147483647.0_dp
  end function

  real(dp) function draw_radius(settings, radius, rng) result(r)
    type(deposition_t), intent(in) :: settings
    real(dp), intent(in) :: radius
    integer(i64), intent(inout) :: rng
    real(dp) :: u, v, lower, upper, log_radius
    integer :: left, right, middle
    r = radius
    select case (settings%distribution)
    case ('uniform')
      r = settings%radius_min+(settings%radius_max-settings%radius_min)*uniform(rng)
    case ('loguniform')
      lower = log(settings%radius_min)
      upper = log(settings%radius_max)
      r = exp(lower+(upper-lower)*uniform(rng))
    case ('normal')
      r = bounded_normal(radius,settings%radius_std,settings%radius_min,settings%radius_max, &
        settings%bounds_mode,rng)
    case ('lognormal')
      if (settings%bounds_mode == 'clip') then
        ! Clip in log space before exp, including very broad distributions.
        lower = log(settings%radius_min)
        upper = log(settings%radius_max)
        log_radius = bounded_normal(log(radius),settings%log_sigma,lower,upper,'clip',rng)
        if (log_radius <= lower) then
          r = settings%radius_min
        else if (log_radius >= upper) then
          r = settings%radius_max
        else
          r = exp(log_radius)
        end if
      else
        ! Keep the existing truncated sampler and its seed sequence unchanged.
        lower = log(settings%radius_min/radius)
        upper = log(settings%radius_max/radius)
        do
          u = uniform(rng)
          v = uniform(rng)
          if (upper-lower <= 4*settings%log_sigma) then
            ! Uniform-in-log rejection handles arbitrarily narrow truncations
            ! without an impractically small Gaussian acceptance probability.
            log_radius = lower+(upper-lower)*u
            if (log(v) > -0.5_dp*(log_radius/settings%log_sigma)**2) cycle
            r = radius*exp(log_radius)
          else
            r = radius*exp(settings%log_sigma*sqrt(-2*log(u))*cos(2*pi*v))
          end if
          if (r >= settings%radius_min .and. r <= settings%radius_max) exit
        end do
      end if
    case ('histogram')
      u = uniform(rng)
      left = 1
      right = size(settings%radius_cdf)
      do while (left < right)
        middle = left+(right-left)/2
        if (u < settings%radius_cdf(middle)) then
          right = middle
        else
          left = middle+1
        end if
      end do
      lower = settings%radius_edges(left)
      upper = settings%radius_edges(left+1)
      if (settings%bounds_mode == 'truncate') then
        lower = max(lower,settings%radius_min)
        upper = min(upper,settings%radius_max)
      end if
      r = lower+(upper-lower)*uniform(rng)
    end select
    if (settings%distribution /= 'fixed') r = max(settings%radius_min,min(settings%radius_max,r))
  end function

  real(dp) function bounded_normal(center,sigma,lower,upper,mode,rng) result(value)
    real(dp), intent(in) :: center,sigma,lower,upper
    character(len=*), intent(in) :: mode
    integer(i64), intent(inout) :: rng
    real(dp) :: u,v,z,lo,hi
    lo = (lower-center)/sigma
    hi = (upper-center)/sigma
    do
      u = uniform(rng)
      v = uniform(rng)
      if (mode == 'truncate' .and. (upper-lower)/sigma <= 4) then
        ! The center is in range: a uniform proposal avoids slow rejection
        ! when the permitted interval is much narrower than sigma.
        value = lower+(upper-lower)*u
        if (log(v) > -0.5_dp*((value-center)/sigma)**2) cycle
      else
        z = sqrt(-2*log(u))*cos(2*pi*v)
        if (mode == 'clip') then
          if (z <= lo) then
            value = lower
            return
          else if (z >= hi) then
            value = upper
            return
          end if
        else if (z < lo .or. z > hi) then
          cycle
        end if
        ! The comparisons above also prevent overflow for large sigma.
        value = center+sigma*z
      end if
      value = max(lower,min(upper,value))
      return
    end do
  end function

  subroutine initialize_deposition(settings, domain, radius, density, p, state)
    type(deposition_t), intent(in) :: settings
    type(domain_t), intent(in) :: domain
    real(dp), intent(in) :: radius, density
    type(particles_t), intent(out) :: p
    type(deposition_state_t), intent(out) :: state
    real(dp), allocatable :: x(:,:), v(:,:), w(:,:), radii(:)
    real(dp) :: spacing, rmax, jitter(3), sx, sy
    integer :: n, nx, ny, i, ix, iy, iz, axis
    state%rng = int(settings%seed,i64)
    state%adhesion_active = settings%mode /= 'settle_then_adhere'
    n = settings%count
    if (settings%mode == 'rain') n = 1
    allocate(x(3,n),v(3,n),w(3,n),radii(n))
    v = 0
    v(3,:) = -settings%speed
    w = 0
    rmax = radius
    if (settings%distribution /= 'fixed') rmax = settings%radius_max
    spacing = 2.5_dp*rmax
    nx = max(1,int(domain%lengths(1)/spacing))
    ny = max(1,int(domain%lengths(2)/spacing))
    sx = domain%lengths(1)/nx
    sy = domain%lengths(2)/ny
    do i=1,n
      radii(i) = draw_radius(settings,radius,state%rng)
      if (settings%mode == 'rain') then
        x(1,i) = domain%lengths(1)*uniform(state%rng)
        x(2,i) = domain%lengths(2)*uniform(state%rng)
        x(3,i) = domain%floor%offset+radii(i)+settings%height
      else
        ix = modulo(i-1,nx)
        iy = modulo((i-1)/nx,ny)
        iz = (i-1)/(nx*ny)
        do axis=1,3
          jitter(axis) = (uniform(state%rng)-0.5_dp)*0.1_dp*spacing
        end do
        jitter(3) = abs(jitter(3))*min(1.0_dp,settings%height/spacing)
        x(:,i) = [(ix+0.5_dp)*sx,(iy+0.5_dp)*sy, &
          domain%floor%offset+rmax+settings%height+iz*spacing]+jitter
      end if
    end do
    call initialize_particles(p,rmax,density,x,v,w)
    call set_radii(p,radii,density)
    state%inserted = n
    state%next_release = settings%interval
  end subroutine

  subroutine insert_rain(settings,domain,radius,density,time,p,state,changed)
    type(deposition_t), intent(in) :: settings
    type(domain_t), intent(in) :: domain
    real(dp), intent(in) :: radius,density,time
    type(particles_t), intent(inout) :: p
    type(deposition_state_t), intent(inout) :: state
    logical, intent(out) :: changed
    real(dp) :: r, x(3), v(3)
    changed = .false.
    if (settings%mode /= 'rain') return
    do while (state%inserted < settings%count .and. time >= state%next_release)
      r = draw_radius(settings,radius,state%rng)
      x(1) = domain%lengths(1)*uniform(state%rng)
      x(2) = domain%lengths(2)*uniform(state%rng)
      x(3) = max(domain%floor%offset,maxval(p%position(3,:)+p%radius))+settings%height+r
      v = [0.0_dp,0.0_dp,-settings%speed]
      call append_particle(p,r,density,x,v)
      state%inserted = state%inserted+1
      state%next_release = state%next_release+settings%interval
      changed = .true.
    end do
  end subroutine

  subroutine measure_state(p,d,c,kinetic,overlap,force_ratio,translation,rotation)
    type(particles_t), intent(in) :: p
    type(domain_t), intent(in) :: d
    type(contacts_t), intent(in) :: c
    real(dp), intent(out) :: kinetic, overlap, force_ratio
    real(dp), intent(out), optional :: translation,rotation
    real(dp) :: r, weight, kt,kr
    integer :: i,j,k
    kinetic = 0
    kt = 0
    kr = 0
    force_ratio = 0
    overlap = 0
    do i=1,size(p%id)
      kinetic = kinetic+0.5_dp*(p%mass(i)*sum(p%velocity(:,i)**2)+p%inertia(i)*sum(p%omega(:,i)**2))
      kt = kt+0.5_dp*p%mass(i)*sum(p%velocity(:,i)**2)
      kr = kr+0.5_dp*p%inertia(i)*sum(p%omega(:,i)**2)
      weight = max(tiny(1.0_dp),p%mass(i)*norm(d%gravity))
      force_ratio = max(force_ratio,norm(p%force(:,i))/weight,norm(p%torque(:,i))/(weight*p%radius(i)))
    end do
    do k=1,c%n
      i = c%item(k)%i
      j = c%item(k)%j
      r = p%radius(i)
      if (j > 0) r = min(r,p%radius(j))
      overlap = max(overlap,c%item(k)%overlap/r)
    end do
    if (present(translation)) translation = kt
    if (present(rotation)) rotation = kr
  end subroutine
end module grain_deposition
