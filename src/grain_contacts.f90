! SPDX-License-Identifier: MPL-2.0
module grain_contacts
  use grain_kinds, only: dp, i64
  use grain_vectors, only: norm
  use grain_particles, only: particles_t
  use grain_domain, only: domain_t, minimum_image
  use grain_walls, only: plane_distance
  use grain_cells, only: cells_t, build_cells, neighbor_cells
  use grain_adhesion, only: jkr_gap
  implicit none
  private
  public :: contact_t, contacts_t, rebuild_contacts

  type :: contact_t
    integer :: i = 0, j = 0             ! j=0: fixed floor; otherwise i<j
    integer :: shift(3) = 0            ! image translation applied to wrapped j
    integer(i64) :: key(3) = 0_i64     ! image relative to unwrapped pair IDs
    real(dp) :: normal(3) = 0.0_dp     ! j -> i (floor -> particle)
    real(dp) :: overlap = 0.0_dp, arm_i = 0.0_dp, arm_j = 0.0_dp
    real(dp) :: tangent(3) = 0.0_dp    ! elastic tangential displacement
    real(dp) :: stiffness = 0.0_dp   ! previous k_t for force-history transport
    real(dp) :: micro_span = 0.0_dp, micro_radius = 0.0_dp
    real(dp), allocatable :: micro(:,:) ! MDR spring displacement, allocated only when selected
    real(dp) :: rolling(3) = 0.0_dp    ! elastic rolling moment (EPSD)
    real(dp) :: mr(3) = 0.0_dp         ! total rolling torque on i
    real(dp) :: fn = 0.0_dp, ft(3) = 0.0_dp
    real(dp) :: previous_normal(3) = 0.0_dp
    real(dp) :: previous_arm_i = 0.0_dp, previous_arm_j = 0.0_dp
  end type contact_t

  type :: contacts_t
    integer :: n = 0
    integer, allocatable :: row(:)      ! CSR: row(i):row(i+1)-1 owns i's contacts
    type(contact_t), allocatable :: item(:)
  end type contacts_t
contains
  subroutine rebuild_contacts(particles, domain, contacts, error, work, young, wall_young)
    type(particles_t), intent(in) :: particles
    type(domain_t), intent(in) :: domain
    type(contacts_t), intent(inout) :: contacts
    character(len=:), allocatable, intent(out) :: error
    real(dp), intent(in), optional :: work, young, wall_young
    type(cells_t) :: cells
    type(contacts_t) :: old
    type(contact_t) :: entry
    real(dp) :: separation(3), distance, radius_sum, gap, radius, search_gap, adhesion_work
    integer :: i, j, cell, nneighbors, neighbors(27), n, capacity, shift(3)
    integer(i64) :: key(3)

    adhesion_work = 0.0_dp
    if (present(work)) adhesion_work = work
    search_gap = 0.0_dp
    if (adhesion_work > 0) search_gap = jkr_gap(maxval(particles%radius)/2, young, adhesion_work)
    call build_cells(particles, domain, cells, error, search_gap)
    if (allocated(error)) return
    n = size(particles%id)
    old%n = contacts%n
    call move_alloc(contacts%item, old%item)
    call move_alloc(contacts%row, old%row)
    capacity = max(16, 2*old%n)
    allocate(contacts%item(capacity), contacts%row(n+1))
    contacts%n = 0
    do i = 1, n
      contacts%row(i) = contacts%n + 1
      call neighbor_cells(cells, domain, i, neighbors, nneighbors)
      do cell = 1, nneighbors
        j = cells%head(neighbors(cell))
        do while (j > 0)
          if (j > i) then
            if (allocated(particles%owner)) then
              if (particles%owner(i) == particles%owner(j)) then
                j = cells%next(j)
                cycle
              end if
              if (allocated(particles%owner_neighbors)) then
                if (.not. particles%owner_neighbors(particles%owner(i),particles%owner(j))) then
                  j = cells%next(j)
                  cycle
                end if
              end if
            end if
            call minimum_image(particles, domain, i, j, separation, shift, key)
            radius_sum = particles%radius(i) + particles%radius(j)
            ! Reject non-adhesive distant pairs before constructing the large
            ! history object. Clumps generate many such candidate bead pairs.
            if (adhesion_work<=0) then
              if (any(abs(separation)>=radius_sum)) then
                j=cells%next(j)
                cycle
              end if
              if (sum(separation**2)>=radius_sum**2) then
                j=cells%next(j)
                cycle
              end if
            end if
            distance = norm(separation)
            entry = contact_t()
            entry%i = i
            entry%j = j
            entry%shift=shift
            entry%key=key
            gap = 0.0_dp
            if (adhesion_work > 0 .and. old_index(old, entry) > 0) then
              radius = particles%radius(i)*particles%radius(j)/radius_sum
              gap = jkr_gap(radius, young, adhesion_work)
            end if
            if (distance < radius_sum+gap) then
              if (distance <= epsilon(1.0_dp) * radius_sum) then
                error = 'Coincident particle centers; contact normal is undefined.'
                return
              end if
              entry%normal = -separation / distance
              entry%overlap = radius_sum - distance
              ! Both torques act at one shared point: arms sum to separation.
              entry%arm_i = distance * particles%radius(i) / radius_sum
              entry%arm_j = distance - entry%arm_i
              call append_contact(contacts, old, entry)
            end if
          end if
          j = cells%next(j)
        end do
      end do
      if (domain%floor%enabled) then
        distance = plane_distance(domain%floor, particles%position(:, i))
        if (distance <= 0.0_dp) then
          error = 'Particle center is behind the floor; check positions or reduce dt.'
          return
        end if
        entry = contact_t()
        entry%i = i
        gap = 0.0_dp
        if (adhesion_work > 0 .and. old_index(old, entry) > 0) &
          gap = jkr_gap(particles%radius(i), wall_young, adhesion_work)
        if (distance < particles%radius(i)+gap) then
          entry%normal = domain%floor%normal
          entry%overlap = particles%radius(i) - distance
          entry%arm_i = distance
          call append_contact(contacts, old, entry)
        end if
      end if
    end do
    contacts%row(n+1) = contacts%n + 1
  end subroutine rebuild_contacts

  subroutine append_contact(contacts, old, entry)
    type(contacts_t), intent(inout) :: contacts
    type(contacts_t), intent(in) :: old
    type(contact_t), intent(inout) :: entry
    type(contact_t), allocatable :: grown(:)
    integer :: k

    entry%previous_normal = entry%normal
    entry%previous_arm_i = entry%arm_i
    entry%previous_arm_j = entry%arm_j
    k = old_index(old, entry)
    if (k > 0) then
        entry%tangent = old%item(k)%tangent
        entry%stiffness = old%item(k)%stiffness
        entry%micro_span = old%item(k)%micro_span
        entry%micro_radius = old%item(k)%micro_radius
        if (allocated(old%item(k)%micro)) entry%micro = old%item(k)%micro
        entry%rolling = old%item(k)%rolling
        entry%previous_normal = old%item(k)%normal
        entry%previous_arm_i = old%item(k)%arm_i
        entry%previous_arm_j = old%item(k)%arm_j
    end if
    if (contacts%n == size(contacts%item)) then
      allocate(grown(2*size(contacts%item)))
      grown(:contacts%n) = contacts%item(:contacts%n)
      call move_alloc(grown, contacts%item)
    end if
    contacts%n = contacts%n + 1
    contacts%item(contacts%n) = entry
  end subroutine append_contact

  integer function old_index(old, entry) result(found)
    type(contacts_t), intent(in) :: old
    type(contact_t), intent(in) :: entry
    integer :: k
    found = 0
    if (.not. allocated(old%row)) return
    ! Newly deposited particles have no row in the previous contact list.
    if (entry%i >= size(old%row)) return
    do k = old%row(entry%i), old%row(entry%i+1)-1
      if (old%item(k)%j /= entry%j) cycle
      if (any(old%item(k)%key /= entry%key)) cycle
      found = k
      return
    end do
  end function old_index
end module grain_contacts
