! SPDX-License-Identifier: MPL-2.0
! Contact electrification of spheres: connects the DEM contact list to the
! host-independent kernels in tribocharging.f90. Charge is only transported;
! it does not act back on the dynamics. See docs/guide/tribocharging.md.
module grain_tribocharging
  use grain_kinds, only: dp, i64, pi
  use grain_particles, only: particles_t
  use grain_contacts, only: contacts_t
  use tribocharging, only: da_surface, da_transfer, da_uniform_count, init_da_surface, da_patch_count, &
    da_expected, da_sample, da_apply, sphere_area, pair_contact_field, repelled_probabilities, &
    breakdown_adjustment, breakdown_upper, breakdown_lower, breakdown_stochastic, elementary_charge, eps0
  implicit none
  private
  public :: tribocharging_t, initialize_tribocharging, tribocharge_step, event_uniforms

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
    logical :: floor_exchange = .true.
    real(dp) :: floor_donor_fraction = 0.0_dp, floor_acceptor_fraction = 0.0_dp
    ! Net charge handed to the fixed floor [C]; particles + floor is conserved.
    real(dp) :: floor_charge = 0.0_dp
  end type tribocharging_t

  integer(i64), parameter :: mask32 = 4294967295_i64
  integer, parameter :: max_batches = 64

contains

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
  ! over newly formed contact area, in whole patches. With area_increment =
  ! 'new_maximum' only area beyond the largest value this contact has reached
  ! counts, so that load fluctuations of a resting contact exchange nothing;
  ! 'any_increase' counts every growth of the area, as in Zhang et al. (2024),
  ! Eq. 11. Both give the same result for a single approach and separation,
  ! independent of the time step.
  subroutine tribocharge_step(settings, step, particles, contacts)
    type(tribocharging_t), intent(inout) :: settings
    integer(i64), intent(in) :: step
    type(particles_t), intent(inout) :: particles
    type(contacts_t), intent(inout) :: contacts
    type(da_surface) :: si, sj
    type(da_transfer) :: transfer
    real(dp) :: patch_area, sites_per_patch, area, pending, patches, alpha_ij, alpha_ji, dq, carrier
    real(dp) :: uniforms(da_uniform_count), draw(1), ri, rj, qj, field_per_carrier, batch, remaining
    integer :: i, j, k, batches, b, mode, id_j

    if (settings%model == 'none') return
    call initialize_tribocharging(settings, particles)
    patch_area = settings%patch_length**2
    sites_per_patch = max(1.0_dp, anint((settings%patch_length/settings%site_length)**2))
    carrier = real(settings%carrier_sign, dp)*elementary_charge
    mode = breakdown_stochastic
    if (settings%breakdown == 'upper') mode = breakdown_upper
    if (settings%breakdown == 'lower') mode = breakdown_lower
    do k = 1, contacts%n
      i = contacts%item(k)%i
      j = contacts%item(k)%j
      if (j == 0 .and. .not. settings%floor_exchange) cycle
      ri = particles%radius(i)
      rj = 0.0_dp   ! the floor carries no localized charge
      id_j = 0
      if (j > 0) then
        rj = particles%radius(j)
        id_j = particles%id(j)
      end if
      area = settings%area_scale*contacts%item(k)%area
      if (settings%area_increment == 'any_increase' .and. area < contacts%item(k)%area_charged) &
        contacts%item(k)%area_charged = area
      pending = area - contacts%item(k)%area_charged
      if (pending >= patch_area) then
        patches = da_patch_count(pending, settings%patch_length)
        contacts%item(k)%area_charged = contacts%item(k)%area_charged + patches*patch_area
        si%sites = sphere_area(ri)/settings%site_length**2
        si%donors = particles%donors(i)
        si%acceptors = particles%acceptors(i)
        if (j > 0) then
          sj%sites = sphere_area(rj)/settings%site_length**2
          sj%donors = particles%donors(j)
          sj%acceptors = particles%acceptors(j)
        else
          ! The floor is an undepleted reservoir at fixed fractions.
          sj%sites = huge(1.0_dp)/4
        end if
        ! With a repelling field the probabilities must follow the transfer, so
        ! the patches are exchanged in batches that each change the contact
        ! field by at most about a tenth of E_r (bounded at max_batches per step).
        batches = 1
        if (settings%repelling_field > 0 .and. settings%transfer_probability > 0) then
          field_per_carrier = elementary_charge/(4*pi*eps0*ri**2)
          if (j > 0) field_per_carrier = field_per_carrier + elementary_charge/(4*pi*eps0*rj**2)
          batch = max(1.0_dp, aint(0.1_dp*settings%repelling_field/ &
            (field_per_carrier*sites_per_patch*settings%transfer_probability)))
          batches = int(min(real(max_batches, dp), max(1.0_dp, patches/batch+1.0_dp)))
        end if
        remaining = patches
        do b = 1, batches
          batch = aint(remaining/real(batches-b+1, dp))
          remaining = remaining-batch
          if (batch < 1) cycle
          qj = 0.0_dp
          if (j > 0) then
            qj = particles%charge(j)
          else
            sj%donors = sj%sites*settings%floor_donor_fraction
            sj%acceptors = sj%sites*settings%floor_acceptor_fraction
          end if
          call repelled_probabilities(settings%transfer_probability, carrier, &
            pair_contact_field(particles%charge(i), ri, qj, rj), settings%repelling_field, alpha_ij, alpha_ji)
          if (settings%stochastic) then
            call event_uniforms(settings%seed, particles%id(i), id_j, contacts%item(k)%key, step, b, uniforms)
            transfer = da_sample(si, sj, batch, sites_per_patch, alpha_ij, alpha_ji, uniforms)
          else
            transfer = da_expected(si, sj, batch, sites_per_patch, alpha_ij, alpha_ji)
          end if
          call da_apply(si, sj, transfer, carrier, dq)
          call move_charge(dq)
        end do
        particles%donors(i) = si%donors
        particles%acceptors(i) = si%acceptors
        if (j > 0) then
          particles%donors(j) = sj%donors
          particles%acceptors(j) = sj%acceptors
        end if
      end if
      if (settings%breakdown_field > 0) then
        qj = 0.0_dp
        if (j > 0) qj = particles%charge(j)
        draw = 0.0_dp
        if (mode == breakdown_stochastic) &
          call event_uniforms(settings%seed, particles%id(i), id_j, contacts%item(k)%key, step, 0, draw)
        dq = breakdown_adjustment(particles%charge(i), ri, qj, rj, settings%breakdown_field, mode, draw(1))
        if (abs(dq) > 0) call move_charge(dq)
      end if
    end do
  contains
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

  ! Stateless uniforms in (0,1) keyed by the event. The stream depends only on
  ! the seed, the particle IDs, the periodic image, the step and the batch
  ! within the step, so restarts
  ! and reordered contact lists reproduce the same draws. All arithmetic stays
  ! below 2**49: no signed overflow.
  pure subroutine event_uniforms(seed, id_i, id_j, image, step, batch, uniforms)
    integer, intent(in) :: seed, id_i, id_j, batch
    integer(i64), intent(in) :: image(3), step
    real(dp), intent(out) :: uniforms(:)
    integer(i64) :: h, high, low
    integer :: m

    h = combine(2166136261_i64, int(seed, i64))
    h = combine(h, int(id_i, i64))
    h = combine(h, int(id_j, i64))
    do m = 1, 3
      h = combine(h, image(m))
    end do
    h = combine(h, step)
    h = combine(h, int(batch, i64))
    do m = 1, size(uniforms)
      high = fmix32(iand(h + 2_i64*m - 1_i64, mask32))
      low = fmix32(iand(ieor(h, 1779033703_i64) + 2_i64*m, mask32))
      ! 52 bits, so that adding one half is exact and the result stays inside (0,1).
      uniforms(m) = (real(high, dp)*1048576.0_dp + real(ishft(low, -12), dp) + 0.5_dp)/4503599627370496.0_dp
    end do
  end subroutine event_uniforms

  pure function combine(h, word) result(mixed)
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
