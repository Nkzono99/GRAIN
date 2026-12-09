! SPDX-License-Identifier: MPL-2.0
module grain_contacts
  use grain_kinds, only: dp, i64
  use grain_vectors, only: norm
  use grain_particles, only: particles_t
  use grain_domain, only: domain_t, minimum_image
  use grain_walls, only: plane_distance
  use grain_cells, only: cells_t, build_cells, neighbor_cells
  use grain_adhesion, only: jkr_gap
  use grain_parallel, only: worker_count
  use grain_mpi, only: mpi_size, mpi_rows, gather_mpi_pairs
  implicit none
  private
  public :: contact_t, contacts_t, rebuild_contacts, share_clump_adhesion
  integer, parameter :: search_ok = 0, coincident_centers = 1, behind_floor = 2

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
    ! Share of the pull-off force; spheres keep 1, rigid-clump proxies may split it.
    real(dp) :: adhesion_scale = 1.0_dp
    ! Current contact area and the part of it already used for charge exchange.
    real(dp) :: area = 0.0_dp, area_charged = 0.0_dp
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
    real(dp) :: search_gap, adhesion_work
    integer :: n, status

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
    if (mpi_size == 1) then
      call search_range(1, n, contacts, .true.)
    else
      call search_mpi()
    end if
    if (status == search_ok) return
    call move_alloc(old%item, contacts%item)
    call move_alloc(old%row, contacts%row)
    contacts%n = old%n
    select case (status)
    case (coincident_centers)
      error = 'Coincident particle centers; contact normal is undefined.'
    case (behind_floor)
      error = 'Particle center is behind the floor; check positions or reduce dt.'
    end select
  contains
    subroutine search_range(first, last, found, keep_history)
      integer, intent(in) :: first, last
      type(contacts_t), intent(inout) :: found
      logical, intent(in) :: keep_history
      integer :: workers, capacity

      workers = worker_count(last-first+1, 512)
      capacity = max(16, 2*old%n/(mpi_size*workers))
      if (workers == 1) then
        call search_contact_rows(particles, domain, cells, old, found, first, last, capacity, &
          adhesion_work, young, wall_young, keep_history, status)
      else
        call search_parallel(first, last, workers, capacity, found, keep_history)
      end if
    end subroutine search_range

    subroutine search_parallel(first, last, workers, capacity, found, keep_history)
      integer, intent(in) :: first, last, workers, capacity
      type(contacts_t), intent(inout) :: found
      logical, intent(in) :: keep_history
      type(contacts_t) :: blocks(workers)
      integer :: ends(0:workers), offsets(0:workers), statuses(workers), block, k, nrows

      nrows = last-first+1
      do block = 0, workers
        ends(block) = int(int(nrows, i64)*block/workers)
      end do
      !$omp parallel do default(none) num_threads(workers) schedule(static) &
      !$omp& shared(particles, domain, cells, old, blocks, ends, capacity, adhesion_work, young, wall_young, &
      !$omp& keep_history, statuses, workers, first)
      do block = 1, workers
        call search_contact_rows(particles, domain, cells, old, blocks(block), first+ends(block-1), &
          first+ends(block)-1, capacity, adhesion_work, young, wall_young, keep_history, statuses(block))
      end do
      !$omp end parallel do

      ! Concatenate contiguous rows in particle order to preserve contact order
      ! for the force sums, charging events and restart files.
      offsets(0) = 0
      do block = 1, workers
        status = statuses(block)
        if (status /= search_ok) return
        offsets(block) = offsets(block-1)+blocks(block)%n
      end do
      found%n = offsets(workers)
      ! The old histories have already been copied into the blocks. Reuse their
      ! storage for the assembled list so a steady bed does not allocate it again.
      if (keep_history) then
        if (allocated(old%item)) then
          if (size(old%item) >= found%n) call move_alloc(old%item, found%item)
        end if
        if (allocated(old%row)) then
          if (size(old%row) == nrows+1) call move_alloc(old%row, found%row)
        end if
      end if
      if (.not. allocated(found%item)) allocate(found%item(max(16, found%n, capacity*workers)))
      if (.not. allocated(found%row)) allocate(found%row(nrows+1))
      !$omp parallel do default(none) num_threads(workers) schedule(static) &
      !$omp& shared(found, blocks, ends, offsets, workers) private(k)
      do block = 1, workers
        do k = 1, blocks(block)%n
          found%item(offsets(block-1)+k) = blocks(block)%item(k)
        end do
        found%row(ends(block-1)+1:ends(block)) = blocks(block)%row(:ends(block)-ends(block-1))+offsets(block-1)
        deallocate(blocks(block)%item, blocks(block)%row)
      end do
      !$omp end parallel do
      found%row(nrows+1) = found%n+1
    end subroutine search_parallel

    subroutine search_mpi()
      type(contacts_t) :: local
      integer, allocatable :: owned(:,:), pairs(:,:)
      integer :: first, last, i, k, workers

      call mpi_rows(n, first, last)
      call search_range(first, last, local, .false.)
      allocate(owned(2, local%n))
      do k = 1, local%n
        owned(:, k) = [local%item(k)%i, local%item(k)%j]
      end do
      call gather_mpi_pairs(owned, status, pairs)
      if (status /= search_ok) return
      contacts%n = size(pairs, 2)
      allocate(contacts%item(contacts%n), contacts%row(n+1))

      ! The state is replicated. Only the accepted pair indices cross ranks;
      ! minimum-image geometry and history are reconstructed locally.
      k = 1
      do i = 1, n
        contacts%row(i) = k
        do while (k <= contacts%n)
          if (pairs(1, k) /= i) exit
          k = k+1
        end do
      end do
      contacts%row(n+1) = contacts%n+1
      workers = worker_count(contacts%n, 512)
      !$omp parallel do default(none) num_threads(workers) if(workers > 1) schedule(static) &
      !$omp& shared(contacts, pairs, particles, domain, old)
      do k = 1, contacts%n
        call reconstruct_contact(contacts%item(k), pairs(:, k), particles, domain, old)
      end do
      !$omp end parallel do
    end subroutine search_mpi
  end subroutine rebuild_contacts

  subroutine search_contact_rows(particles, domain, cells, old, contacts, first, last, capacity, &
      adhesion_work, young, wall_young, keep_history, status)
    type(particles_t), intent(in) :: particles
    type(domain_t), intent(in) :: domain
    type(cells_t), intent(in) :: cells
    type(contacts_t), intent(in) :: old
    type(contacts_t), intent(out) :: contacts
    integer, intent(in) :: first, last, capacity
    real(dp), intent(in) :: adhesion_work
    real(dp), intent(in), optional :: young, wall_young
    logical, intent(in) :: keep_history
    integer, intent(out) :: status
    type(contact_t) :: entry
    real(dp) :: separation(3), distance, radius_sum, gap, radius
    integer :: i, j, cell, nneighbors, neighbors(27), shift(3)
    integer(i64) :: key(3)

    status = search_ok
    allocate(contacts%item(capacity), contacts%row(last-first+2))
    do i = first, last
      contacts%row(i-first+1) = contacts%n + 1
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
                status = coincident_centers
                return
              end if
              if (keep_history) then
                call pair_geometry(entry, separation, distance, particles%radius(i), radius_sum)
                call restore_history(old, entry)
              end if
              call append_contact(contacts, entry)
            end if
          end if
          j = cells%next(j)
        end do
      end do
      if (domain%floor%enabled) then
        distance = plane_distance(domain%floor, particles%position(:, i))
        if (distance <= 0.0_dp) then
          status = behind_floor
          return
        end if
        entry = contact_t()
        entry%i = i
        gap = 0.0_dp
        if (adhesion_work > 0 .and. old_index(old, entry) > 0) &
          gap = jkr_gap(particles%radius(i), wall_young, adhesion_work)
        if (distance < particles%radius(i)+gap) then
          if (keep_history) then
            call floor_geometry(entry, domain, distance, particles%radius(i))
            call restore_history(old, entry)
          end if
          call append_contact(contacts, entry)
        end if
      end if
    end do
    contacts%row(last-first+2) = contacts%n + 1
  end subroutine search_contact_rows

  subroutine append_contact(contacts, entry)
    type(contacts_t), intent(inout) :: contacts
    type(contact_t), intent(in) :: entry
    type(contact_t), allocatable :: grown(:)

    if (contacts%n == size(contacts%item)) then
      allocate(grown(2*size(contacts%item)))
      grown(:contacts%n) = contacts%item(:contacts%n)
      call move_alloc(grown, contacts%item)
    end if
    contacts%n = contacts%n + 1
    contacts%item(contacts%n) = entry
  end subroutine append_contact

  pure subroutine pair_geometry(entry, separation, distance, radius_i, radius_sum)
    type(contact_t), intent(inout) :: entry
    real(dp), intent(in) :: separation(3), distance, radius_i, radius_sum

    entry%normal = -separation / distance
    entry%overlap = radius_sum - distance
    ! Both torques act at one shared point: arms sum to separation.
    entry%arm_i = distance * radius_i / radius_sum
    entry%arm_j = distance - entry%arm_i
  end subroutine pair_geometry

  pure subroutine floor_geometry(entry, domain, distance, radius)
    type(contact_t), intent(inout) :: entry
    type(domain_t), intent(in) :: domain
    real(dp), intent(in) :: distance, radius

    entry%normal = domain%floor%normal
    entry%overlap = radius - distance
    entry%arm_i = distance
  end subroutine floor_geometry

  subroutine reconstruct_contact(entry, pair, particles, domain, old)
    type(contact_t), intent(out) :: entry
    integer, intent(in) :: pair(2)
    type(particles_t), intent(in) :: particles
    type(domain_t), intent(in) :: domain
    type(contacts_t), intent(in) :: old
    integer :: i, j
    real(dp) :: separation(3), distance, radius_sum

    i = pair(1)
    j = pair(2)
    entry%i = i
    entry%j = j
    if (j == 0) then
      distance = plane_distance(domain%floor, particles%position(:, i))
      call floor_geometry(entry, domain, distance, particles%radius(i))
    else
      call minimum_image(particles, domain, i, j, separation, entry%shift, entry%key)
      distance = norm(separation)
      radius_sum = particles%radius(i) + particles%radius(j)
      call pair_geometry(entry, separation, distance, particles%radius(i), radius_sum)
    end if
    call restore_history(old, entry)
  end subroutine reconstruct_contact

  subroutine restore_history(old, entry)
    type(contacts_t), intent(in) :: old
    type(contact_t), intent(inout) :: entry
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
        entry%area_charged = old%item(k)%area_charged
    end if
  end subroutine restore_history

  ! Rigid clumps: proxy contacts of one body pair (or one body and the floor) whose
  ! contact points lie closer than ratio x the smaller body radius are one physical
  ! contact, so each of the m linked proxy contacts carries 1/m of the pull-off force.
  ! Links are transitive (single linkage). Contacts of a body pair always have i in the
  ! lower body, and bead indices are contiguous per body, so each body's contacts form
  ! one contiguous block of the list.
  subroutine share_clump_adhesion(particles, domain, contacts, ratio)
    type(particles_t), intent(in) :: particles
    type(domain_t), intent(in) :: domain
    type(contacts_t), intent(inout) :: contacts
    real(dp), intent(in) :: ratio
    real(dp), allocatable :: point(:,:)
    integer, allocatable :: partner(:), label(:)
    real(dp) :: d(3), limit
    integer :: k, l, first, last, owner, axis
    logical :: changed

    if (contacts%n == 0) return
    contacts%item(:contacts%n)%adhesion_scale = 1.0_dp
    if (ratio <= 0 .or. .not. allocated(particles%owner) .or. .not. allocated(particles%owner_radius)) return
    allocate(point(3,contacts%n), partner(contacts%n), label(contacts%n))
    do k = 1, contacts%n
      point(:,k) = particles%position(:,contacts%item(k)%i) - contacts%item(k)%arm_i*contacts%item(k)%normal
      partner(k) = 0
      if (contacts%item(k)%j > 0) partner(k) = particles%owner(contacts%item(k)%j)
      label(k) = k
    end do
    first = 1
    do while (first <= contacts%n)
      owner = particles%owner(contacts%item(first)%i)
      last = first
      do while (last < contacts%n)
        if (particles%owner(contacts%item(last+1)%i) /= owner) exit
        last = last+1
      end do
      changed = .true.
      do while (changed)
        changed = .false.
        do k = first, last
          do l = k+1, last
            if (partner(k) /= partner(l) .or. label(k) == label(l)) cycle
            limit = particles%owner_radius(owner)
            if (partner(k) > 0) limit = min(limit, particles%owner_radius(partner(k)))
            d = point(:,k)-point(:,l)
            do axis = 1, 3
              if (domain%periodic(axis) .and. domain%lengths(axis) > 0) &
                d(axis) = d(axis)-domain%lengths(axis)*anint(d(axis)/domain%lengths(axis))
            end do
            if (sum(d**2) < (ratio*limit)**2) then
              label(k) = min(label(k),label(l))
              label(l) = label(k)
              changed = .true.
            end if
          end do
        end do
      end do
      do k = first, last
        contacts%item(k)%adhesion_scale = 1.0_dp/real(count(label(first:last) == label(k)), dp)
      end do
      first = last+1
    end do
  end subroutine share_clump_adhesion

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
