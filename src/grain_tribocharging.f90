! SPDX-License-Identifier: MPL-2.0
! Contact electrification of spheres: connects the DEM contact list to the
! host-independent kernels in tribocharging.f90. The force solver can use
! the resulting particle charges. See docs/guide/tribocharging.md.
module grain_tribocharging
  use, intrinsic :: iso_c_binding, only: c_ptr, c_int64_t, c_associated
  use m_pcg64_bind, only: pcg64_create, pcg64_destroy, pcg64_random_double53
  use grain_kinds, only: dp, i64, pi
  use grain_particles, only: particles_t
  use grain_contact_types, only: contacts_t
  use grain_domain, only: domain_t
  use grain_cells, only: cells_t
  use grain_electrostatics, only: coulomb_cutoff, build_field_cells, local_contact_field
  use tribocharging, only: da_model, da_surface, da_uniform_count, init_da_surface, da_exchange, da_discharge, &
    sphere_area, pair_contact_field, breakdown_upper, breakdown_lower, breakdown_stochastic, &
    elementary_charge, eps0
  implicit none
  private
  public :: tribocharging_t, initialize_tribocharging, tribocharge_step, event_uniforms, kernel_model

  type :: tribocharging_t
    character(len=16) :: model = 'none'   ! 'none' or 'donor_acceptor'
    logical :: stochastic = .true.
    integer :: seed = 1
    real(dp) :: site_length = 0.0_dp      ! l0 [m]
    real(dp) :: patch_length = 0.0_dp     ! l [m], correlation length of the mosaic
    real(dp) :: donor_fraction = 0.0_dp, acceptor_fraction = 0.0_dp
    real(dp) :: transfer_probability = 0.0_dp
    integer :: carrier_sign = -1          ! -1: electrons, +1: positive carriers
    real(dp) :: area_scale = 1.0_dp       ! physical contact area / DEM contact area
    real(dp) :: repelling_field = 0.0_dp  ! E_r [V/m], 0: transfer ignores the field
    real(dp) :: breakdown_field = 0.0_dp  ! E_bd [V/m], 0: no discharge
    character(len=16) :: breakdown = 'stochastic'       ! 'upper', 'lower' or 'stochastic'
    character(len=16) :: area_increment = 'new_maximum' ! or 'any_increase'
    character(len=8) :: field = 'pair'    ! 'pair': the two bodies; 'local': all charges within cutoff
    logical :: coulomb_force = .false.    ! Coulomb forces between particles within cutoff
    real(dp) :: cutoff = 0.0_dp           ! [m]; 0: five times the largest radius
    logical :: floor_exchange = .true.
    real(dp) :: floor_donor_fraction = 0.0_dp, floor_acceptor_fraction = 0.0_dp
    ! Net charge handed to the fixed floor [C]; particles + floor is conserved.
    real(dp) :: floor_charge = 0.0_dp
  end type tribocharging_t

  integer(i64), parameter :: mask32 = 4294967295_i64
  integer, parameter :: max_batches = 64

contains

  ! Kernel parameters of the configured model.
  pure function kernel_model(settings) result(model)
    type(tribocharging_t), intent(in) :: settings
    type(da_model) :: model
    model%site_length = settings%site_length
    model%patch_length = settings%patch_length
    model%transfer_probability = settings%transfer_probability
    model%carrier_charge = real(settings%carrier_sign, dp)*elementary_charge
    model%repelling_field = settings%repelling_field
    model%breakdown_field = settings%breakdown_field
    model%stochastic = settings%stochastic
    select case (settings%breakdown)
    case ('upper')
      model%breakdown = breakdown_upper
    case ('lower')
      model%breakdown = breakdown_lower
    case default
      model%breakdown = breakdown_stochastic
    end select
  end function kernel_model

  ! Allocate or extend the per-particle state. Particles without state (the
  ! initial set, or grains just inserted by rain) start neutral and unused.
  subroutine initialize_tribocharging(settings, particles)
    type(tribocharging_t), intent(in) :: settings
    type(particles_t), intent(inout) :: particles
    real(dp), allocatable :: charge(:), donors(:), acceptors(:)
    type(da_surface) :: surface
    integer :: n, old, i

    if (settings%model == 'none') return
    n = size(particles%id)
    old = 0
    if (allocated(particles%charge)) old = size(particles%charge)
    if (old == n) return
    allocate(charge(n), donors(n), acceptors(n))
    if (old > 0) then
      charge(:old) = particles%charge
      donors(:old) = particles%donors
      acceptors(:old) = particles%acceptors
    end if
    do i = old+1, n
      surface = init_da_surface(sphere_area(particles%radius(i)), settings%site_length, &
        settings%donor_fraction, settings%acceptor_fraction)
      charge(i) = 0.0_dp
      donors(i) = surface%donors
      acceptors(i) = surface%acceptors
    end do
    call move_alloc(charge, particles%charge)
    call move_alloc(donors, particles%donors)
    call move_alloc(acceptors, particles%acceptors)
  end subroutine initialize_tribocharging

  ! Call once per completed DEM step, after the forces (and therefore the
  ! contact areas) of the new configuration are known. Charge is exchanged
  ! over newly formed contact area. With area_increment = 'new_maximum' only
  ! area beyond the largest value this contact has reached counts, so that
  ! load fluctuations of a resting contact exchange nothing; 'any_increase'
  ! counts every growth of the area, as in Zhang et al. (2024), Eq. 11. The
  ! deterministic model uses all new area; the stochastic one whole patches,
  ! carrying the remainder to later steps. Then the contact field is checked
  ! against the breakdown strength (Eqs. 14-16).
  subroutine tribocharge_step(settings, step, particles, contacts, domain, error)
    type(tribocharging_t), intent(inout) :: settings
    integer(i64), intent(in) :: step
    type(particles_t), intent(inout) :: particles
    type(contacts_t), intent(inout) :: contacts
    type(domain_t), intent(in) :: domain
    character(len=:), allocatable, intent(out) :: error
    type(da_model) :: model
    type(cells_t) :: cells
    real(dp) :: field, cutoff, patch_area, ri, rj
    integer :: i, j, k, id_j
    logical :: local, repulsion, field_current

    if (settings%model == 'none') return
    call initialize_tribocharging(settings, particles)
    model = kernel_model(settings)
    patch_area = settings%patch_length**2
    if (.not. model%stochastic) patch_area = 0.0_dp
    local = settings%field == 'local'
    repulsion = model%repelling_field > 0.0_dp
    if (local) then
      cutoff = coulomb_cutoff(settings%cutoff, particles)
      call build_field_cells(particles, domain, cutoff+maxval(particles%radius), cells, error)
      if (allocated(error)) return
    end if
    do k = 1, contacts%n
      i = contacts%item(k)%i
      j = contacts%item(k)%j
      ! Wheel parts (j < 0) carry no charge; [wheel] excludes [tribocharging].
      if (j < 0) cycle
      if (j == 0 .and. .not. settings%floor_exchange) cycle
      field = 0.0_dp
      field_current = .false.
      ri = particles%radius(i)
      rj = 0.0_dp   ! the floor carries no localized charge
      id_j = 0
      if (j > 0) then
        rj = particles%radius(j)
        id_j = particles%id(j)
      end if
      call exchange_area()
      if (model%breakdown_field > 0) call discharge_contact()
    end do
  contains
    subroutine exchange_area()
      real(dp), parameter :: floor_sites = huge(1.0_dp)/4
      type(da_surface) :: si, sj
      real(dp) :: area, pending, part, field_per_carrier, dq, used, uniforms(da_uniform_count)
      integer :: batches, b

      area = settings%area_scale*contacts%item(k)%area
      if (settings%area_increment == 'any_increase' .and. area < contacts%item(k)%area_charged) &
        contacts%item(k)%area_charged = area
      pending = area - contacts%item(k)%area_charged
      if (.not. (pending > 0.0_dp .and. pending >= patch_area)) return
      si = da_surface(sphere_area(ri)/settings%site_length**2, particles%donors(i), particles%acceptors(i))
      if (j > 0) then
        sj = da_surface(sphere_area(rj)/settings%site_length**2, particles%donors(j), particles%acceptors(j))
      end if
      ! With a repelling field the probabilities must follow the transfer, so
      ! a large increment is exchanged in parts that each change the contact
      ! field by at most about a tenth of E_r (bounded at max_batches per step).
      batches = 1
      if (repulsion .and. model%transfer_probability > 0) then
        field_per_carrier = elementary_charge/(4*pi*eps0*ri**2)
        if (j > 0) field_per_carrier = field_per_carrier + elementary_charge/(4*pi*eps0*rj**2)
        part = 0.1_dp*model%repelling_field/(field_per_carrier*model%transfer_probability)*settings%site_length**2
        batches = int(min(real(max_batches, dp), max(1.0_dp, aint(pending/part)+1.0_dp)))
      end if
      do b = 1, batches
        part = (area - contacts%item(k)%area_charged)/real(batches-b+1, dp)
        if (part <= 0.0_dp .or. part < patch_area) cycle
        if (j == 0) sj = da_surface(floor_sites, floor_sites*settings%floor_donor_fraction, &
          floor_sites*settings%floor_acceptor_fraction)
        ! Only a nonzero charge transfer changes the field within this contact.
        if (repulsion .and. .not. field_current) then
          field = contact_field()
          field_current = .true.
        end if
        if (model%stochastic) then
          call event_uniforms(settings%seed, particles%id(i), id_j, contacts%item(k)%key, step, b, uniforms)
          call da_exchange(model, si, sj, part, field, dq, used, uniforms)
        else
          call da_exchange(model, si, sj, part, field, dq, used)
        end if
        contacts%item(k)%area_charged = contacts%item(k)%area_charged + used
        if (dq /= 0.0_dp) then
          call move_charge(dq)
          field_current = .false.
        end if
      end do
      particles%donors(i) = si%donors
      particles%acceptors(i) = si%acceptors
      if (j > 0) then
        particles%donors(j) = sj%donors
        particles%acceptors(j) = sj%acceptors
      end if
    end subroutine exchange_area

    subroutine discharge_contact()
      real(dp) :: dq, draw(1)

      if (.not. field_current) field = contact_field()
      if (abs(field) > model%breakdown_field) then
        draw = 0.0_dp
        if (model%breakdown == breakdown_stochastic) &
          call event_uniforms(settings%seed, particles%id(i), id_j, contacts%item(k)%key, step, 0, draw)
        dq = da_discharge(model, particles%charge(i), ri, charge_of(j), rj, field, draw(1))
        if (dq /= 0.0_dp) call move_charge(dq)
      end if
    end subroutine discharge_contact

    ! E.n at the contact (j -> i) with the current charges.
    real(dp) function contact_field()
      if (local) then
        contact_field = local_contact_field(particles, domain, cells, i, j, contacts%item(k)%normal, &
          contacts%item(k)%arm_i, cutoff)
      else
        contact_field = pair_contact_field(particles%charge(i), ri, charge_of(j), rj)
      end if
    end function contact_field

    real(dp) function charge_of(index)
      integer, intent(in) :: index
      charge_of = 0.0_dp
      if (index > 0) charge_of = particles%charge(index)
    end function charge_of

    subroutine move_charge(amount)
      real(dp), intent(in) :: amount
      particles%charge(i) = particles%charge(i) + amount
      if (j > 0) then
        particles%charge(j) = particles%charge(j) - amount
      else
        settings%floor_charge = settings%floor_charge - amount
      end if
    end subroutine move_charge
  end subroutine tribocharge_step

  ! PCG64 stream keyed by the event, with no generator state between calls.
  ! Restarts and changes in contact order reproduce the draws for each event.
  subroutine event_uniforms(seed, id_i, id_j, image, step, batch, uniforms)
    integer, intent(in) :: seed, id_i, id_j, batch
    integer(i64), intent(in) :: image(3), step
    real(dp), intent(out) :: uniforms(:)
    integer(i64) :: h(2), stream
    type(c_ptr) :: rng
    real(dp), parameter :: half_step = 0.5_dp/9007199254740992.0_dp
    integer :: m

    h = [2166136261_i64, 1779033703_i64]
    h = combine(h, int(id_i, i64))
    h = combine(h, int(id_j, i64))
    do m = 1, 3
      h = combine(h, image(m))
    end do
    h = combine(h, step)
    h = combine(h, int(batch, i64))
    stream = ior(ishft(h(1), 32), h(2))
    rng = pcg64_create(int(seed, c_int64_t), int(stream, c_int64_t))
    if (.not. c_associated(rng)) error stop 'Cannot create PCG64 for a charging event.'
    do m = 1, size(uniforms)
      uniforms(m) = min(pcg64_random_double53(rng)+half_step, nearest(1.0_dp, -1.0_dp))
    end do
    call pcg64_destroy(rng)
  end subroutine event_uniforms

  elemental function combine(h, word) result(mixed)
    integer(i64), intent(in) :: h, word
    integer(i64) :: mixed
    mixed = fmix32(iand(ieor(h, iand(word, mask32)) + 2654435769_i64, mask32))
    mixed = fmix32(iand(ieor(mixed, iand(ishft(word, -32), mask32)) + 2654435769_i64, mask32))
  end function combine

  ! MurmurHash3 32-bit finalizer on values held in 64-bit integers.
  pure function fmix32(value) result(h)
    integer(i64), intent(in) :: value
    integer(i64) :: h
    h = ieor(value, ishft(value, -16))
    h = multiply32(h, 2246822507_i64)
    h = ieor(h, ishft(h, -13))
    h = multiply32(h, 3266489909_i64)
    h = ieor(h, ishft(h, -16))
  end function fmix32

  ! (a*b) mod 2**32 for 0 <= a, b < 2**32 without exceeding 2**49.
  pure function multiply32(a, b) result(c)
    integer(i64), intent(in) :: a, b
    integer(i64) :: c
    c = iand(iand(a, 65535_i64)*b + ishft(iand(ishft(a, -16)*b, 65535_i64), 16), mask32)
  end function multiply32
end module grain_tribocharging
