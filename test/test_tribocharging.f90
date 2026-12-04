! SPDX-License-Identifier: MPL-2.0
program test_tribocharging
  use grain_kinds, only: dp, i64, pi
  use grain_particles, only: particles_t, initialize_particles, set_radii, append_particle
  use grain_domain, only: domain_t
  use grain_contacts, only: contacts_t
  use grain_contact_force, only: contact_model_t, update_forces
  use grain_integrator, only: step_dem
  use grain_deposition, only: deposition_state_t
  use grain_checkpoint, only: write_checkpoint, read_checkpoint
  use grain_config, only: config_t, parse_config
  use grain_tribocharging, only: tribocharging_t, initialize_tribocharging, tribocharge_step, event_uniforms
  use tribocharging, only: elementary_charge
  use test_support, only: check, close_to, no_error
  implicit none
  real(dp), parameter :: r1 = 20e-6_dp, r2 = 40e-6_dp, speed = 0.02_dp

  call random_stream()
  call collision_transfer()
  call floor_and_rain()
  call area_rules()
  call checkpoint_round_trip()
  call electrostatics()
  call configuration()
  print '(a)', 'PASS: event RNG, collision charge transfer, step independence, floor, checkpoint, '// &
    'Coulomb force, local field and input'
contains
  function settings() result(t)
    type(tribocharging_t) :: t
    t%model = 'donor_acceptor'
    t%site_length = 1e-9_dp
    t%patch_length = 20e-9_dp
    t%donor_fraction = 0.3_dp
    t%acceptor_fraction = 0.5_dp
    t%floor_donor_fraction = 0.3_dp
    t%floor_acceptor_fraction = 0.5_dp
    t%transfer_probability = 0.1_dp
  end function settings

  subroutine random_stream()
    real(dp) :: u(4), v(4), total
    real(dp) :: first(1)
    integer(i64) :: step, image(3)
    image = 0
    total = 0
    do step = 1, 5000
      call event_uniforms(7, 3, 9, image, step, 1, u)
      call check(all(u > 0 .and. u < 1), 'uniforms lie strictly inside (0,1)')
      total = total+sum(u)
    end do
    call close_to(total/20000, 0.5_dp, 0.01_dp, 'uniform mean')
    call event_uniforms(7, 3, 9, image, 11_i64, 1, u)
    call event_uniforms(7, 3, 9, image, 11_i64, 1, v)
    call check(all(abs(u-v) <= 0), 'same event gives the same draws')
    call event_uniforms(7, 3, 9, image, 11_i64, 1, first)
    call close_to(first(1), u(1), 0.0_dp, 'short PCG draw is the prefix of the same event stream')
    call event_uniforms(7, 3, 9, image, 12_i64, 1, v)
    call check(all(abs(u-v) > 0), 'next step gives new draws')
    call event_uniforms(7, 3, 9, image, 11_i64+2_i64**32, 1, v)
    call check(all(abs(u-v) > 0), 'high bits of the step change the stream')
    call event_uniforms(8, 3, 9, image, 11_i64, 1, v)
    call check(all(abs(u-v) > 0), 'seed changes the draws')
    call event_uniforms(7, 9, 3, image, 11_i64, 1, v)
    call check(all(abs(u-v) > 0), 'pair order is part of the key')
    call event_uniforms(7, 3, 9, image, 11_i64, 2, v)
    call check(all(abs(u-v) > 0), 'batch is part of the key')
    image = [0_i64, -1_i64, 0_i64]
    call event_uniforms(7, 3, 9, image, 11_i64, 1, v)
    call check(all(abs(u-v) > 0), 'periodic image is part of the key')
  end subroutine random_stream

  ! One elastic Hertz collision of unequal spheres. Returns the charge of the
  ! small sphere and the contact time and maximum overlap from Hertz theory.
  subroutine collide(t, substeps, mixed, q, area_max)
    type(tribocharging_t), intent(inout) :: t
    integer, intent(in) :: substeps
    logical, intent(in) :: mixed
    real(dp), intent(out) :: q(2), area_max
    type(particles_t) :: p
    type(domain_t) :: d
    type(contact_model_t) :: model
    type(contacts_t) :: contacts
    character(len=:), allocatable :: error
    real(dp) :: x(3,2), v(3,2), w(3,2), mass, radius, effective_e, k, delta_max, tc, dt, gap, before
    integer(i64) :: step, steps

    gap = 1e-8_dp
    x = 0
    x(1,:) = [-r1-gap, r2]
    v = 0
    v(1,1) = speed
    w = 0
    call initialize_particles(p, r1, 3000.0_dp, x, v, w)
    call set_radii(p, [r1, r2], 3000.0_dp)
    d%gravity = 0
    model%normal = 'hertz'
    model%young = 1e8_dp
    model%wall_young = 1e8_dp
    mass = p%mass(1)*p%mass(2)/(p%mass(1)+p%mass(2))
    radius = r1*r2/(r1+r2)
    effective_e = model%young/(2*(1-model%poisson**2))
    k = (4.0_dp/3)*effective_e*sqrt(radius)
    delta_max = (5*mass*speed**2/(4*k))**0.4_dp
    area_max = pi*radius*delta_max
    tc = 0.8_dp*gamma(0.4_dp)*sqrt(pi)/gamma(0.9_dp)*delta_max/speed
    dt = tc/substeps
    call initialize_tribocharging(t, p)
    call check(all(abs(p%charge) <= 0), 'particles start neutral')
    ! A second material: the large sphere has no donors, so transfer is one-way.
    if (mixed) p%donors(2) = 0
    call update_forces(p, d, model, contacts, 0.0_dp, error)
    call no_error(error)
    steps = int((gap/speed+3*tc)/dt, i64)
    do step = 1, steps
      call step_dem(p, d, model, contacts, dt, error)
      call no_error(error)
      call tribocharge_step(t, step, p, contacts, d, error)
      call close_to(sum(p%charge), 0.0_dp, 1e-30_dp, 'pair charge is conserved every step')
    end do
    call check(contacts%n == 0, 'spheres separated')
    before = p%charge(1)
    call tribocharge_step(t, steps+1, p, contacts, d, error)
    call close_to(p%charge(1), before, 0.0_dp, 'no exchange without contact')
    call check(all(p%donors >= 0) .and. all(p%acceptors >= 0), 'site counts stay nonnegative')
    q = p%charge
  end subroutine collide

  subroutine collision_transfer()
    type(tribocharging_t) :: t
    real(dp) :: q(2), fine(2), again(2), other(2), area, expected, limit

    t = settings()
    t%stochastic = .false.
    call collide(t, 2000, .true., q, area)
    ! Eq. 11 over the maximum Hertz area: area/l0^2 sites.
    expected = elementary_charge*area/t%site_length**2*t%transfer_probability*t%donor_fraction*t%acceptor_fraction
    call check(q(1) > 0, 'losing electrons leaves the donor positive')
    call close_to(q(1), expected, 5e-3_dp*expected, 'mean transfer follows the maximum contact area')
    call collide(t, 500, .true., fine, area)
    call close_to(fine(1), q(1), 5e-3_dp*q(1), 'transfer is independent of the time step')
    t%area_scale = 0.25_dp
    call collide(t, 2000, .true., fine, area)
    call close_to(fine(1), q(1)/4, 5e-3_dp*q(1), 'area_scale rescales the exchanged area')
    t%area_scale = 1
    t%carrier_sign = 1
    call collide(t, 2000, .true., fine, area)
    call close_to(fine(1), -q(1), 1e-12_dp*q(1), 'carrier sign flips the polarity')
    t%carrier_sign = -1
    ! Eq. 12: electrons stop leaving the small sphere once the contact field
    ! reaches E_r. A tiny E_r stops the transfer after the first patches.
    t%repelling_field = 1e-2_dp
    call collide(t, 2000, .true., fine, area)
    call check(fine(1) > 0 .and. fine(1) < 0.05_dp*q(1), 'repelling field limits the transfer')
    ! A reachable limit: the charge approaches it whatever the time step.
    t%repelling_field = 2e4_dp
    limit = 4*pi*8.8541878128e-12_dp*t%repelling_field*r1**2*r2**2/(r1**2+r2**2)
    call collide(t, 2000, .true., fine, area)
    call collide(t, 250, .true., again, area)
    call check(fine(1) > 0.5_dp*limit .and. fine(1) < 1.1_dp*limit, 'charge saturates near the repelling limit')
    call close_to(again(1), fine(1), 0.05_dp*fine(1), 'saturated charge is nearly independent of the time step')
    t%repelling_field = 0

    ! Eqs. 14-16: breakdown caps the contact field at E_bd.
    t%breakdown_field = 1e4_dp
    limit = 4*pi*8.8541878128e-12_dp*t%breakdown_field*r1**2*r2**2/(r1**2+r2**2)
    t%breakdown = 'upper'
    call collide(t, 2000, .true., fine, area)
    call close_to(fine(1), limit, 1e-9_dp*limit, 'upper-limit breakdown leaves the saturation charge')
    t%breakdown = 'lower'
    call collide(t, 2000, .true., fine, area)
    call check(fine(1) >= 0 .and. fine(1) <= limit*(1+1e-9_dp), 'lower-limit breakdown stays below saturation')
    t%breakdown = 'stochastic'
    call collide(t, 2000, .true., fine, area)
    call collide(t, 2000, .true., again, area)
    call check(fine(1) >= 0 .and. fine(1) <= limit*(1+1e-9_dp), 'stochastic breakdown stays below saturation')
    call check(all(abs(fine-again) <= 0), 'stochastic breakdown is reproducible')
    t%breakdown_field = 0

    call collide(t, 2000, .false., fine, area)
    ! Only the second-order size effect of one collision remains.
    call close_to(fine(1), 0.0_dp, 1e-4_dp*q(1), 'identical neutral surfaces have no mean transfer')

    t%stochastic = .true.
    call collide(t, 2000, .false., q, area)
    call collide(t, 2000, .false., again, area)
    call check(all(abs(q-again) <= 0), 'fixed seed reproduces the stochastic run')
    call check(abs(q(1)) > 0, 'identical surfaces still exchange charge stochastically')
    call close_to(q(1)/elementary_charge, anint(q(1)/elementary_charge), 1e-6_dp, 'whole carriers')
    t%seed = 2
    call collide(t, 2000, .false., other, area)
    call check(abs(other(1)-q(1)) > 0, 'another seed gives another realization')

    t%model = 'none'
    call collide_disabled(t)
  end subroutine collision_transfer

  subroutine collide_disabled(t)
    type(tribocharging_t), intent(inout) :: t
    type(particles_t) :: p
    type(contacts_t) :: contacts
    type(domain_t) :: d
    character(len=:), allocatable :: error
    real(dp) :: x(3,1), zero(3,1)
    x = 0
    zero = 0
    call initialize_particles(p, r1, 3000.0_dp, x, zero, zero)
    call initialize_tribocharging(t, p)
    call tribocharge_step(t, 1_i64, p, contacts, d, error)
    call check(.not. allocated(p%charge), 'disabled model allocates no state')
  end subroutine collide_disabled

  subroutine floor_and_rain()
    type(tribocharging_t) :: t
    type(particles_t) :: p
    type(domain_t) :: d
    type(contact_model_t) :: model
    type(contacts_t) :: contacts
    character(len=:), allocatable :: error
    real(dp) :: x(3,1), v(3,1), w(3,1), q
    integer(i64) :: step
    integer :: pass

    do pass = 1, 2
      t = settings()
      t%stochastic = .false.
      t%floor_donor_fraction = 0
      t%floor_acceptor_fraction = 1
      t%floor_exchange = pass == 1
      x(:,1) = [0.0_dp, 0.0_dp, r1+1e-8_dp]
      v(:,1) = [0.0_dp, 0.0_dp, -speed]
      w = 0
      call initialize_particles(p, r1, 3000.0_dp, x, v, w)
      d%gravity = 0
      d%floor%enabled = .true.
      model%normal = 'hertz'
      model%young = 1e8_dp
      model%wall_young = 1e8_dp
      contacts = contacts_t()
      call initialize_tribocharging(t, p)
      call update_forces(p, d, model, contacts, 0.0_dp, error)
      call no_error(error)
      do step = 1, 20000
        call step_dem(p, d, model, contacts, 2e-9_dp, error)
        call no_error(error)
        call tribocharge_step(t, step, p, contacts, d, error)
      end do
      call check(p%velocity(3,1) > 0 .and. contacts%n == 0, 'sphere rebounded from the floor')
      if (pass == 1) then
        call check(p%charge(1) > 0, 'acceptor floor takes electrons')
        call close_to(t%floor_charge, -p%charge(1), 0.0_dp, 'floor ledger balances the particle')
      else
        call check(abs(p%charge(1)) <= 0 .and. abs(t%floor_charge) <= 0, 'floor exchange can be disabled')
      end if
    end do

    ! A grain added by rain keeps the existing charges and starts neutral.
    t = settings()
    call initialize_tribocharging(t, p)
    p%charge(1) = 3e-15_dp
    q = p%donors(1)
    call append_particle(p, r2, 3000.0_dp, [1e-3_dp, 0.0_dp, 1e-3_dp], [0.0_dp, 0.0_dp, 0.0_dp])
    call check(size(p%charge) == 1, 'append_particle keeps the old state')
    call initialize_tribocharging(t, p)
    call check(size(p%charge) == 2 .and. size(p%donors) == 2 .and. size(p%acceptors) == 2, 'state extended')
    call close_to(p%charge(1), 3e-15_dp, 0.0_dp, 'existing charge kept')
    call close_to(p%donors(1), q, 0.0_dp, 'existing donors kept')
    call close_to(p%charge(2), 0.0_dp, 0.0_dp, 'new grain is neutral')
    call close_to(p%donors(2), anint(0.3_dp*4*pi*r2**2/1e-18_dp), 0.0_dp, 'new grain donors from its area')
    call close_to(p%acceptors(2), anint(0.5_dp*4*pi*r2**2/1e-18_dp), 0.0_dp, 'new grain acceptors from its area')
  end subroutine floor_and_rain

  ! A resting pair is unloaded and reloaded to the same overlap.
  subroutine area_rules()
    type(tribocharging_t) :: t
    type(particles_t) :: p
    type(domain_t) :: d
    type(contact_model_t) :: model
    type(contacts_t) :: contacts
    character(len=:), allocatable :: error
    real(dp) :: x(3,2), zero(3,2), first, charge(2)
    integer :: pass, cycle_id
    integer(i64) :: step

    do pass = 1, 2
      t = settings()
      t%stochastic = .false.
      if (pass == 2) t%area_increment = 'any_increase'
      x = 0
      x(1,:) = [-r1+1e-8_dp, r2]
      zero = 0
      call initialize_particles(p, r1, 3000.0_dp, x, zero, zero)
      call set_radii(p, [r1, r2], 3000.0_dp)
      d%gravity = 0
      model%normal = 'hertz'
      model%young = 1e8_dp
      model%wall_young = 1e8_dp
      contacts = contacts_t()
      call initialize_tribocharging(t, p)
      p%donors(2) = 0
      step = 0
      first = 0
      do cycle_id = 1, 3
        p%position(1,1) = -r1+1e-8_dp
        call update_forces(p, d, model, contacts, 0.0_dp, error)
        call no_error(error)
        step = step+1
        call tribocharge_step(t, step, p, contacts, d, error)
        if (cycle_id == 1) first = p%charge(1)
        p%position(1,1) = -r1+0.5e-8_dp
        call update_forces(p, d, model, contacts, 0.0_dp, error)
        call no_error(error)
        step = step+1
        call tribocharge_step(t, step, p, contacts, d, error)
      end do
      call check(contacts%n == 1 .and. first > 0, 'pair stays in contact and exchanged charge')
      charge(pass) = p%charge(1)
      if (pass == 1) call close_to(charge(1), first, 0.0_dp, 'new_maximum ignores reloading of the same area')
    end do
    call close_to(charge(2), 2*charge(1), 0.01_dp*charge(1), 'any_increase counts each reloading')
  end subroutine area_rules

  subroutine checkpoint_round_trip()
    type(tribocharging_t) :: t
    type(particles_t) :: p, loaded
    type(domain_t) :: d
    type(contact_model_t) :: model
    type(contacts_t) :: contacts, loaded_contacts
    type(deposition_state_t) :: state, loaded_state
    character(len=:), allocatable :: error
    character(len=*), parameter :: path = 'test_tribocharging.ckpt'
    real(dp) :: x(3,2), zero(3,2), floor_charge
    integer(i64) :: step
    integer :: unit, stat

    t = settings()
    x = 0
    x(1,:) = [-r1+1e-8_dp, r2]
    zero = 0
    call initialize_particles(p, r1, 3000.0_dp, x, zero, zero)
    call set_radii(p, [r1, r2], 3000.0_dp)
    d%gravity = 0
    model%normal = 'hertz'
    model%young = 1e8_dp
    model%wall_young = 1e8_dp
    call initialize_tribocharging(t, p)
    call update_forces(p, d, model, contacts, 0.0_dp, error)
    call no_error(error)
    call tribocharge_step(t, 1_i64, p, contacts, d, error)
    call check(contacts%n == 1 .and. contacts%item(1)%area_charged > 0, 'overlapping pair exchanged charge')
    t%floor_charge = -2e-16_dp
    call write_checkpoint(path, 'signature', 5_i64, p, contacts, state, error, t%floor_charge)
    call no_error(error)
    call read_checkpoint(path, 'signature', 2, step, loaded, loaded_contacts, loaded_state, error, floor_charge)
    call no_error(error)
    call check(step == 5, 'checkpoint step')
    call close_to(floor_charge, t%floor_charge, 0.0_dp, 'floor charge restored')
    call check(all(abs(loaded%charge-p%charge) <= 0) .and. all(abs(loaded%donors-p%donors) <= 0) .and. &
      all(abs(loaded%acceptors-p%acceptors) <= 0), 'particle charge state restored')
    call close_to(loaded_contacts%item(1)%area_charged, contacts%item(1)%area_charged, 0.0_dp, &
      'used contact area restored')
    ! The contact is unchanged, so its area has been used: nothing more moves.
    call update_forces(loaded, d, model, loaded_contacts, 0.0_dp, error)
    call no_error(error)
    call tribocharge_step(t, 6_i64, loaded, loaded_contacts, d, error)
    call check(all(abs(loaded%charge-p%charge) <= 0), 'restart does not exchange the same area twice')
    ! On the next loading increment both runs must draw the same PCG variates.
    contacts%item(1)%area = contacts%item(1)%area+100*t%patch_length**2
    loaded_contacts%item(1)%area = contacts%item(1)%area
    call tribocharge_step(t, 7_i64, p, contacts, d, error)
    call no_error(error)
    call tribocharge_step(t, 7_i64, loaded, loaded_contacts, d, error)
    call no_error(error)
    call check(all(abs(loaded%charge-p%charge) <= 0) .and. all(abs(loaded%donors-p%donors) <= 0) .and. &
      all(abs(loaded%acceptors-p%acceptors) <= 0), 'restart gives identical stochastic transfer for new area')
    call read_checkpoint(path, 'signature', 2, step, loaded, loaded_contacts, loaded_state, error)
    call check(allocated(error), 'charged checkpoint is rejected without [tribocharging]')
    deallocate(p%charge, p%donors, p%acceptors)
    call write_checkpoint(path, 'signature', 5_i64, p, contacts, state, error)
    call no_error(error)
    call read_checkpoint(path, 'signature', 2, step, loaded, loaded_contacts, loaded_state, error, floor_charge)
    call check(allocated(error), 'uncharged checkpoint is rejected with [tribocharging]')
    open(newunit=unit, file=path, status='old', iostat=stat)
    if (stat == 0) close(unit, status='delete')
  end subroutine checkpoint_round_trip

  ! Coulomb forces within the cutoff and the local contact field.
  subroutine electrostatics()
    type(tribocharging_t) :: t
    type(particles_t) :: p
    type(domain_t) :: d
    type(contact_model_t) :: model
    type(contacts_t) :: contacts
    character(len=:), allocatable :: error
    real(dp), parameter :: q = 1e-13_dp, k = 1/(4*pi*8.8541878128e-12_dp)
    real(dp) :: x(3,3), zero(3,3), expected, pair, before, separation
    x = 0
    separation = 4*r1
    x(1,:) = [0.0_dp, separation, 1.0_dp]
    zero = 0
    call initialize_particles(p, r1, 3000.0_dp, x, zero, zero)
    d%gravity = 0
    model%normal = 'hertz'
    model%young = 1e8_dp
    model%wall_young = 1e8_dp
    t = settings()
    call initialize_tribocharging(t, p)
    p%charge = [q, -2*q, 5*q]
    model%coulomb = .true.
    call update_forces(p, d, model, contacts, 0.0_dp, error)
    call no_error(error)
    ! Particles 1 and 2 attract; particle 3 is far outside the default 5 R cutoff.
    expected = k*2*q*q/separation**2
    call close_to(p%force(1,1), expected, 1e-9_dp*expected, 'Coulomb attraction on 1')
    call close_to(p%force(1,2), -expected, 1e-9_dp*expected, 'equal and opposite force on 2')
    call close_to(sum(abs(p%force(:,3))), 0.0_dp, 0.0_dp, 'no force beyond the cutoff')
    model%coulomb_cutoff = 0.5_dp*separation
    call update_forces(p, d, model, contacts, 0.0_dp, error)
    call no_error(error)
    call close_to(p%force(1,1), 0.0_dp, 0.0_dp, 'explicit cutoff respected')
    model%coulomb = .false.
    p%charge = 0

    ! Two touching spheres and a charged neighbour beside the contact point.
    x = 0
    x(1,:) = [-r1+1e-8_dp, r1, 0.0_dp]
    x(2,3) = 3*r1
    deallocate(p%charge, p%donors, p%acceptors)
    call initialize_particles(p, r1, 3000.0_dp, x, zero, zero)
    call initialize_tribocharging(t, p)
    p%charge = [q, -q, 0.0_dp]
    contacts = contacts_t()
    call update_forces(p, d, model, contacts, 0.0_dp, error)
    call no_error(error)
    call check(contacts%n == 1, 'one contact for the field test')
    t%stochastic = .false.
    t%transfer_probability = 0
    t%breakdown_field = 1e30_dp
    pair = k*(-q/r1**2 - q/r1**2)
    t%field = 'local'
    before = p%charge(1)
    call tribocharge_step(t, 1_i64, p, contacts, d, error)
    call no_error(error)
    call close_to(p%charge(1), before, 0.0_dp, 'no transfer with zero probability')
    ! With a neutral neighbour the local field equals the pair field: probe it
    ! through a breakdown strength just below and just above |pair|.
    t%breakdown_field = 1.001_dp*abs(pair)
    t%breakdown = 'upper'
    call tribocharge_step(t, 2_i64, p, contacts, d, error)
    call no_error(error)
    call close_to(p%charge(1), before, 0.0_dp, 'neutral neighbour does not add to the field')
    ! A neighbour of charge q at distance 3 r1 above the contact point has no
    ! component along the contact normal (x): still no discharge. Move it onto
    ! the axis behind particle 2 so that it pushes the field over the limit.
    p%charge(3) = -20*q
    p%position(:,3) = [r1+3*r1, 0.0_dp, 0.0_dp]
    call tribocharge_step(t, 3_i64, p, contacts, d, error)
    call no_error(error)
    call check(p%charge(1) < before, 'a charged neighbour raises the local field to breakdown')
    t%field = 'pair'
    p%charge(1) = before
    p%charge(2) = -before
    call tribocharge_step(t, 4_i64, p, contacts, d, error)
    call no_error(error)
    call close_to(p%charge(1), before, 0.0_dp, 'the pair field ignores neighbours')

    ! A neutral pair crosses the breakdown threshold during a multi-batch
    ! one-way exchange. Discharge must see the field after the last transfer.
    p%charge = 0.0_dp
    p%donors(2) = 0.0_dp
    contacts%item(1)%area_charged = 0.0_dp
    t%field = 'local'
    t%transfer_probability = 0.1_dp
    t%repelling_field = 1e6_dp
    t%breakdown_field = 1e4_dp
    call tribocharge_step(t, 5_i64, p, contacts, d, error)
    call no_error(error)
    expected = 0.5_dp*t%breakdown_field*r1**2/k
    call close_to(p%charge(1), expected, 1e-26_dp, 'breakdown uses the field after the final transfer')
    call close_to(p%charge(2), -expected, 1e-26_dp, 'breakdown conserves the pair charge')
  end subroutine electrostatics

  subroutine configuration()
    type(config_t) :: config
    character(len=:), allocatable :: error
    character(len=1), parameter :: nl = new_line('a')
    character(len=*), parameter :: base = '[run]'//nl//'dt = 1e-8'//nl//'steps = 10'//nl &
      //'[particles]'//nl//'radius = 35e-6'//nl//'density = 3000'//nl//'positions = [[0, 0, 0.0005]]'//nl
    character(len=*), parameter :: dem = base//'[contact]'//nl//'normal = "hertz"'//nl &
      //'restitution = 0.9'//nl//'friction = 0.5'//nl//'[material]'//nl//'young_modulus = 1e8'//nl//'poisson_ratio = 0.25'//nl
    character(len=*), parameter :: section = '[tribocharging]'//nl//'model = "donor_acceptor"'//nl &
      //'site_length = 1e-9'//nl//'donor_fraction = 0.2'//nl//'acceptor_fraction = 0.6'//nl &
      //'transfer_probability = 0.1'//nl

    call parse_config(dem, config, error)
    call no_error(error)
    call check(config%tribocharging%model == 'none', 'charging is off by default')
    call parse_config(dem//section, config, error)
    call no_error(error)
    associate (t => config%tribocharging)
      call check(t%model == 'donor_acceptor' .and. t%stochastic .and. t%floor_exchange, 'defaults')
      call close_to(t%patch_length, 1e-9_dp, 0.0_dp, 'patch defaults to one site')
      call close_to(t%floor_donor_fraction, 0.2_dp, 0.0_dp, 'floor defaults to the particle material')
      call close_to(t%floor_acceptor_fraction, 0.6_dp, 0.0_dp, 'floor acceptors default')
      call check(t%carrier_sign == -1 .and. t%seed == 1, 'electron carriers and default seed')
      call check(t%breakdown == 'stochastic' .and. t%area_increment == 'new_maximum', 'default treatments')
      call close_to(t%repelling_field+t%breakdown_field, 0.0_dp, 0.0_dp, 'field effects are off by default')
    end associate
    call parse_config(dem//section//'patch_length = 7e-8'//nl//'carrier_sign = 1'//nl//'seed = 9'//nl &
      //'stochastic = false'//nl//'area_scale = 0.1'//nl//'repelling_field = 1e7'//nl &
      //'breakdown_field = 1.5e6'//nl//'breakdown = "lower"'//nl//'area_increment = "any_increase"'//nl &
      //'floor_donor_fraction = 0'//nl//'floor_acceptor_fraction = 1'//nl, config, error)
    call no_error(error)
    associate (t => config%tribocharging)
      call check(t%carrier_sign == 1 .and. t%seed == 9 .and. .not. t%stochastic, 'overrides')
      call close_to(t%patch_length, 7e-8_dp, 0.0_dp, 'patch length')
      call close_to(t%area_scale, 0.1_dp, 0.0_dp, 'area scale')
      call close_to(t%repelling_field, 1e7_dp, 0.0_dp, 'repelling field')
      call close_to(t%breakdown_field, 1.5e6_dp, 0.0_dp, 'breakdown field')
      call check(t%breakdown == 'lower' .and. t%area_increment == 'any_increase', 'breakdown and area rules')
      call close_to(t%floor_acceptor_fraction, 1.0_dp, 0.0_dp, 'floor acceptors')
    end associate
    call parse_config(dem//section//'field = "local"'//nl//'coulomb_force = true'//nl//'cutoff = 4e-4'//nl, &
      config, error)
    call no_error(error)
    associate (t => config%tribocharging)
      call check(t%field == 'local' .and. t%coulomb_force, 'local field and Coulomb force')
      call close_to(t%cutoff, 4e-4_dp, 0.0_dp, 'cutoff')
    end associate
    call rejected(dem//section//'field = "global"'//nl, 'unknown field', 'must be "pair" or "local"')
    call rejected(dem//section//'cutoff = 1e-4'//nl, 'unused cutoff', 'requires field')
    call rejected(dem//section//'field = "local"'//nl//'cutoff = -1'//nl, 'negative cutoff')
    call parse_config(dem//'[tribocharging]'//nl//'model = "none"'//nl, config, error)
    call no_error(error)
    call rejected(base//section, 'needs a contact model', 'requires an active contact.normal')
    call rejected(dem//'[tribocharging]'//nl//'model = "condenser"'//nl, 'unknown model')
    call rejected(dem//'[tribocharging]'//nl//'model = "none"'//nl//'seed = 2'//nl, 'parameters with none')
    call rejected(dem//'[tribocharging]'//nl//'model = "donor_acceptor"'//nl, 'missing parameters')
    call rejected(dem//section//'acceptor_site = 1'//nl, 'unknown key')
    call rejected(dem//section//'patch_length = 1e-10'//nl, 'patch shorter than a site')
    call rejected(dem//section//'floor_donor_fraction = 0.9'//nl, 'floor fractions above one')
    call rejected(dem//section//'carrier_sign = 2'//nl, 'carrier sign')
    call rejected(dem//section//'area_scale = 0'//nl, 'area scale')
    call rejected(dem//section//'repelling_field = -1'//nl, 'negative repelling field')
    call rejected(dem//section//'breakdown = "upper"'//nl, 'breakdown without a field', 'requires a positive breakdown_field')
    call rejected(dem//section//'breakdown_field = 1e6'//nl//'breakdown = "none"'//nl, 'unknown breakdown treatment')
    call rejected(dem//section//'area_increment = "always"'//nl, 'unknown area rule')
    call rejected(dem//section//'floor_exchange = false'//nl//'floor_donor_fraction = 0.1'//nl, 'unused floor')
    call rejected(replace(dem//section, 'acceptor_fraction = 0.6', 'acceptor_fraction = 0.9'), 'fractions above one')
    call rejected(replace(dem//section, 'transfer_probability = 0.1', 'transfer_probability = 1.5'), 'probability')
    call rejected(replace(dem//section, 'density = 3000', 'density = 3000'//nl//'shape_file = "shape.clump"'), &
      'rigid clumps', 'spheres only')
  end subroutine configuration

  subroutine rejected(source, label, reason)
    character(len=*), intent(in) :: source, label
    character(len=*), intent(in), optional :: reason
    type(config_t) :: config
    character(len=:), allocatable :: error
    call parse_config(source, config, error)
    call check(allocated(error), 'rejects '//label)
    if (present(reason)) call check(index(error, reason) > 0, 'rejects '//label//' for the stated reason: '//error)
  end subroutine rejected

  function replace(source, old, new) result(text)
    character(len=*), intent(in) :: source, old, new
    character(len=:), allocatable :: text
    integer :: at
    at = index(source, old)
    call check(at > 0, 'test fixture contains '//old)
    text = source(:at-1)//new//source(at+len(old):)
  end function replace
end program test_tribocharging
