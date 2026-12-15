! SPDX-License-Identifier: MPL-2.0
module grain_contacts
  use grain_kinds, only: dp, i64
  use grain_vectors, only: norm
  use grain_particles, only: particles_t
  use grain_domain, only: domain_t, minimum_image
  use grain_walls, only: plane_distance
  use grain_cells, only: cells_t, build_cells, neighbor_cells, estimate_stencil_work, order_neighbors, refresh_neighbors
  use grain_adhesion, only: jkr_gap
  use grain_parallel, only: worker_count, partition_rows
  use grain_mpi, only: mpi_size, mpi_rank, mpi_rows, gather_mpi_pairs, contact_owner
  use grain_contact_types, only: contact_t, contacts_t, mdr_spring_count, current_geometry_as_previous
  use grain_clump_contacts, only: share_clump_adhesion
  use grain_wheel, only: wheel_parts, wheel_near, wheel_part_geometry, wheel_wall_radius
  implicit none
  private
  public :: contact_t, contacts_t, rebuild_contacts, share_clump_adhesion
  public :: contact_owner, mdr_spring_count
  integer, parameter :: search_ok = 0, coincident_centers = 1, behind_floor = 2, inside_wheel = 3

  type :: pair_list_t
    integer, allocatable :: item(:,:)
  end type pair_list_t

contains
  ! wheel_work is the work of adhesion with the wheel parts (default: work).
  subroutine rebuild_contacts(particles, domain, contacts, error, work, young, wall_young, reuse_mdr_history, wheel_work)
    type(particles_t), intent(in) :: particles
    type(domain_t), intent(in) :: domain
    type(contacts_t), intent(inout) :: contacts
    character(len=:), allocatable, intent(out) :: error
    real(dp), intent(in), optional :: work, young, wall_young, wheel_work
    logical, intent(in), optional :: reuse_mdr_history
    type(cells_t) :: cells
    type(contacts_t) :: old
    integer(i64), allocatable :: search_work(:)
    real(dp) :: search_gap, adhesion_work, wheel_adhesion_work
    integer :: n, status
    logical :: move_springs, index_only

    adhesion_work = 0.0_dp
    if (present(work)) adhesion_work = work
    wheel_adhesion_work = adhesion_work
    if (present(wheel_work)) wheel_adhesion_work = wheel_work
    search_gap = 0.0_dp
    if (adhesion_work > 0) search_gap = jkr_gap(maxval(particles%radius)/2, young, adhesion_work)
    n = size(particles%id)
    index_only = .false.
    ! Lists start to pay off on large single-rank beds. The regular
    ! stencil also handles long-range JKR contacts, MPI work estimates and
    ! the small-clump mask. A preallocated list opts a small bed in, too.
    if (mpi_size == 1 .and. adhesion_work <= 0 .and. .not. allocated(particles%owner_neighbors) .and. &
        (n >= 2048 .or. allocated(contacts%neighbors))) then
      call move_alloc(contacts%neighbors, old%neighbors)
      if (.not. allocated(old%neighbors)) allocate(old%neighbors)
      call refresh_neighbors(particles, domain, old%neighbors, error)
      if (allocated(error)) return
      index_only = old%neighbors%complete
    else if (allocated(contacts%neighbors)) then
      deallocate(contacts%neighbors)
    end if
    call build_cells(particles, domain, cells, error, search_gap, index_only)
    if (allocated(error)) return
    ! MPI ranks need a static work estimate. Within one rank the thread
    ! team already takes blocks dynamically; avoid a serial stencil pass.
    if (n >= 512 .and. mpi_size > 1) call estimate_stencil_work(cells, domain, search_work)
    move_springs = .false.
    if (present(reuse_mdr_history)) move_springs = mpi_size == 1 .and. reuse_mdr_history .and. contacts%n > 0
    old%n = contacts%n
    old%history_distributed = contacts%history_distributed
    call move_alloc(contacts%item, old%item)
    call move_alloc(contacts%row, old%row)
    if (mpi_size == 1) then
      call search_range(1, n, contacts, .true.)
    else
      call search_mpi()
    end if
    call move_alloc(old%neighbors, contacts%neighbors)
    if (status == search_ok) then
      if (move_springs) call transfer_local_springs()
      return
    end if
    call move_alloc(old%item, contacts%item)
    call move_alloc(old%row, contacts%row)
    contacts%n = old%n
    contacts%history_distributed = old%history_distributed
    select case (status)
    case (coincident_centers)
      error = 'Coincident particle centers; contact normal is undefined.'
    case (behind_floor)
      error = 'Particle center is behind the floor; check positions or reduce dt.'
    case (inside_wheel)
      error = 'Particle center is inside the wheel; check positions or reduce dt.'
    end select
  contains
    ! Transfer the large spring arrays only after all rows have succeeded.
    ! This keeps the previous histories available if the search rolls back.
    subroutine transfer_local_springs()
      integer :: k, previous, workers

      workers = worker_count(contacts%n, 512)
      !$omp parallel do default(none) num_threads(workers) if(workers > 1) schedule(static) &
      !$omp& shared(old, contacts) private(previous)
      do k = 1, contacts%n
        previous = old_index(old, contacts%item(k))
        ! A previous contact can match at most one new (i,j,image) entry.
        if (previous > 0) call move_alloc(old%item(previous)%micro, contacts%item(k)%micro)
      end do
      !$omp end parallel do
    end subroutine transfer_local_springs

    subroutine search_range(first, last, found, keep_history, pairs)
      integer, intent(in) :: first, last
      type(contacts_t), intent(inout) :: found
      logical, intent(in) :: keep_history
      type(pair_list_t), optional, intent(out) :: pairs
      integer :: workers, capacity

      workers = worker_count(last-first+1, 512)
      capacity = max(16, 2*old%n/(mpi_size*workers))
      if (workers == 1) then
        call search_contact_rows(particles, domain, cells, old, found, first, last, capacity, &
          adhesion_work, wheel_adhesion_work, young, wall_young, keep_history, move_springs, status, pairs)
      else
        call search_parallel(first, last, workers, capacity, found, keep_history, pairs)
      end if
    end subroutine search_range

    subroutine search_parallel(first, last, workers, capacity, found, keep_history, pairs)
      integer, intent(in) :: first, last, workers, capacity
      type(contacts_t), intent(inout) :: found
      logical, intent(in) :: keep_history
      type(pair_list_t), optional, intent(out) :: pairs
      type(contacts_t), allocatable :: blocks(:)
      type(pair_list_t), allocatable :: compact(:)
      integer, allocatable :: ends(:), offsets(:), statuses(:)
      integer :: block, k, nrows, tiles, tile_capacity

      nrows = last-first+1
      tiles = min(nrows, merge(4, 8, allocated(search_work))*workers)
      tile_capacity = max(16, (capacity-1)*workers/tiles+1)
      allocate(blocks(tiles), compact(tiles), ends(0:tiles), offsets(0:tiles), statuses(tiles))
      if (allocated(search_work)) then
        call partition_rows(search_work, first, last, ends)
      else
        do block = 0, tiles
          ends(block) = first-1+int(int(nrows, i64)*block/tiles)
        end do
      end if
      !$omp parallel do default(none) num_threads(workers) schedule(dynamic, 1) &
      !$omp& shared(particles, domain, cells, old, blocks, compact, ends, tile_capacity, adhesion_work, &
      !$omp& wheel_adhesion_work, young, wall_young, keep_history, move_springs, statuses, tiles)
      do block = 1, tiles
        call search_contact_rows(particles, domain, cells, old, blocks(block), ends(block-1)+1, &
          ends(block), tile_capacity, adhesion_work, wheel_adhesion_work, young, wall_young, keep_history, &
          move_springs, statuses(block), compact(block))
      end do
      !$omp end parallel do

      ! Concatenate contiguous rows in particle order to preserve contact order
      ! for the force sums, charging events and restart files.
      offsets(0) = 0
      do block = 1, tiles
        status = statuses(block)
        if (status /= search_ok) return
        offsets(block) = offsets(block-1)+blocks(block)%n
      end do
      found%n = offsets(tiles)
      if (.not. keep_history) then
        allocate(pairs%item(2, found%n))
        do block = 1, tiles
          pairs%item(:, offsets(block-1)+1:offsets(block)) = compact(block)%item(:, :blocks(block)%n)
        end do
        return
      end if
      ! The assembled list can reuse the old storage once its history has
      ! been copied. A deferred MDR transfer still needs the old list.
      if (.not. move_springs) then
        if (allocated(old%item)) then
          if (size(old%item) >= found%n) call move_alloc(old%item, found%item)
        end if
        if (allocated(old%row)) then
          if (size(old%row) == nrows+1) call move_alloc(old%row, found%row)
        end if
      end if
      if (.not. allocated(found%item)) allocate(found%item(max(16, found%n, capacity*workers)))
      if (.not. allocated(found%row)) allocate(found%row(nrows+1))
      !$omp parallel do default(none) num_threads(workers) schedule(dynamic, 1) &
      !$omp& shared(found, blocks, ends, offsets, tiles, first) private(k)
      do block = 1, tiles
        do k = 1, blocks(block)%n
          found%item(offsets(block-1)+k) = blocks(block)%item(k)
        end do
        found%row(ends(block-1)-first+2:ends(block)-first+1) = &
          blocks(block)%row(:ends(block)-ends(block-1))+offsets(block-1)
        deallocate(blocks(block)%item, blocks(block)%row)
      end do
      !$omp end parallel do
      found%row(nrows+1) = found%n+1
    end subroutine search_parallel

    subroutine search_mpi()
      type(contacts_t) :: local
      type(pair_list_t) :: owned
      integer, allocatable :: pairs(:,:)
      integer :: first, last, i, k, workers, ends(0:mpi_size)

      if (allocated(search_work)) then
        call partition_rows(search_work, 1, n, ends)
        first = ends(mpi_rank)+1
        last = ends(mpi_rank+1)
      else
        call mpi_rows(n, first, last)
      end if
      call search_range(first, last, local, .false., owned)
      if (.not. allocated(owned%item)) allocate(owned%item(2, 0))
      call gather_mpi_pairs(owned%item(:, :local%n), status, pairs)
      if (status /= search_ok) return
      contacts%n = size(pairs, 2)
      contacts%history_distributed = old%history_distributed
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
      adhesion_work, wheel_work, young, wall_young, keep_history, move_springs, status, pairs)
    type(particles_t), intent(in) :: particles
    type(domain_t), intent(in) :: domain
    type(cells_t), intent(in) :: cells
    type(contacts_t), intent(in) :: old
    type(contacts_t), intent(out) :: contacts
    integer, intent(in) :: first, last, capacity
    real(dp), intent(in) :: adhesion_work, wheel_work
    real(dp), intent(in), optional :: young, wall_young
    logical, intent(in) :: keep_history, move_springs
    integer, intent(out) :: status
    type(pair_list_t), optional, intent(out) :: pairs
    type(contact_t) :: entry
    real(dp) :: separation(3), distance, radius_sum, gap, radius, normal(3), reach
    integer :: i, j, cell, nneighbors, neighbors(27), shift(3), part, next
    integer(i64) :: key(3)
    logical :: active, listed

    status = search_ok
    if (keep_history) then
      allocate(contacts%item(capacity), contacts%row(last-first+2))
    else
      allocate(pairs%item(2, capacity))
    end if
    do i = first, last
      if (keep_history) contacts%row(i-first+1) = contacts%n + 1
      listed = allocated(old%neighbors)
      if (listed) listed = old%neighbors%partner(0,i) >= 0
      if (listed) then
        nneighbors = old%neighbors%partner(0,i)
        neighbors(:nneighbors) = old%neighbors%partner(1:nneighbors,i)
        call order_neighbors(cells, domain, i, neighbors, nneighbors)
      else
        call neighbor_cells(cells, domain, i, neighbors, nneighbors)
      end if
      do cell = 1, nneighbors
        if (listed) then
          next = neighbors(cell)
        else
          next = cells%head(neighbors(cell))
        end if
        ! A listed partner is a single candidate. In the full stencil the
        ! linked list descends, so all entries after j <= i are redundant.
        do while (next > i)
          j = next
          next = 0
          if (.not. listed) next = cells%next(j)
          if (allocated(particles%owner)) then
            if (particles%owner(i) == particles%owner(j)) cycle
            if (allocated(particles%owner_neighbors)) then
              if (.not. particles%owner_neighbors(particles%owner(i),particles%owner(j))) cycle
            end if
          end if
          call minimum_image(particles, domain, i, j, separation, shift, key)
          radius_sum = particles%radius(i) + particles%radius(j)
          ! Reject non-adhesive distant pairs before constructing the large
          ! history object. Clumps generate many such candidate bead pairs.
          if (adhesion_work <= 0) then
            if (any(abs(separation) >= radius_sum)) cycle
            if (sum(separation**2) >= radius_sum**2) cycle
          end if
          distance = norm(separation)
          gap = 0.0_dp
          if (adhesion_work > 0) then
            entry%i = i
            entry%j = j
            entry%key = key
            if (old_index(old, entry) > 0) then
              radius = particles%radius(i)*particles%radius(j)/radius_sum
              gap = jkr_gap(radius, young, adhesion_work)
            end if
          end if
          if (distance < radius_sum+gap) then
            if (distance <= epsilon(1.0_dp) * radius_sum) then
              status = coincident_centers
              return
            end if
            if (keep_history) then
              entry = contact_t(i=i, j=j, shift=shift, key=key)
              call pair_geometry(entry, separation, distance, particles%radius(i), radius_sum)
              call restore_history(old, entry, copy_micro=.not. move_springs)
              call append_contact(contacts, entry)
            else
              call append_pair(pairs, contacts%n, i, j)
            end if
          end if
        end do
      end do
      if (domain%floor%enabled) then
        distance = plane_distance(domain%floor, particles%position(:, i))
        if (distance <= 0.0_dp) then
          status = behind_floor
          return
        end if
        gap = 0.0_dp
        if (adhesion_work > 0) then
          entry%i = i
          entry%j = 0
          entry%key = 0
          if (old_index(old, entry) > 0) gap = jkr_gap(particles%radius(i), wall_young, adhesion_work)
        end if
        if (distance < particles%radius(i)+gap) then
          if (keep_history) then
            entry = contact_t(i=i)
            call floor_geometry(entry, domain, distance, particles%radius(i))
            call restore_history(old, entry, copy_micro=.not. move_springs)
            call append_contact(contacts, entry)
          else
            call append_pair(pairs, contacts%n, i, 0)
          end if
        end if
      end if
      if (domain%wheel%enabled) then
        ! After the floor: the rim (j = -1), then grouser k (j = -1-k). Each part
        ! keeps its own history, so a sphere in a rim-grouser corner has two contacts.
        reach = particles%radius(i)+domain%wheel%reach_margin
        if (wheel_near(domain%wheel, domain%lengths, domain%periodic, particles%position(:, i), reach)) then
          do part = 1, wheel_parts(domain%wheel)
            call wheel_part_geometry(domain%wheel, domain%lengths, domain%periodic, part, particles%position(:, i), &
              distance, normal, shift, active)
            if (distance <= 0.0_dp) then
              status = inside_wheel
              return
            end if
            if (.not. active) cycle
            gap = 0.0_dp
            if (wheel_work > 0) then
              entry%i = i
              entry%j = -part
              entry%key = 0
              if (old_index(old, entry) > 0) then
                radius = wall_radius(particles%radius(i), wheel_wall_radius(domain%wheel, -part, normal))
                gap = jkr_gap(radius, wall_young, wheel_work)
              end if
            end if
            if (distance < particles%radius(i)+gap) then
              if (keep_history) then
                entry = contact_t(i=i, j=-part, shift=shift)
                call wall_geometry(entry, normal, distance, particles%radius(i))
                call restore_history(old, entry, copy_micro=.not. move_springs)
                call append_contact(contacts, entry)
              else
                call append_pair(pairs, contacts%n, i, -part)
              end if
            end if
          end do
        end if
      end if
    end do
    if (keep_history) contacts%row(last-first+2) = contacts%n + 1
  end subroutine search_contact_rows

  ! Effective radius of a sphere on a wall of curvature radius curvature (0: flat).
  pure real(dp) function wall_radius(radius, curvature) result(effective)
    real(dp), intent(in) :: radius, curvature

    effective = radius
    if (curvature > 0) effective = radius*curvature/(radius+curvature)
  end function wall_radius

  subroutine append_pair(pairs, n, i, j)
    type(pair_list_t), intent(inout) :: pairs
    integer, intent(inout) :: n
    integer, intent(in) :: i, j
    integer, allocatable :: grown(:,:)

    if (n == size(pairs%item, 2)) then
      allocate(grown(2, 2*n))
      grown(:, :n) = pairs%item
      call move_alloc(grown, pairs%item)
    end if
    n = n+1
    pairs%item(:, n) = [i, j]
  end subroutine append_pair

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

    call wall_geometry(entry, domain%floor%normal, distance, radius)
  end subroutine floor_geometry

  ! A wall (floor or wheel part) contacts the sphere at its surface point along
  ! -normal; the whole arm belongs to the sphere.
  pure subroutine wall_geometry(entry, normal, distance, radius)
    type(contact_t), intent(inout) :: entry
    real(dp), intent(in) :: normal(3), distance, radius

    entry%normal = normal
    entry%overlap = radius - distance
    entry%arm_i = distance
  end subroutine wall_geometry

  subroutine reconstruct_contact(entry, pair, particles, domain, old)
    type(contact_t), intent(out) :: entry
    integer, intent(in) :: pair(2)
    type(particles_t), intent(in) :: particles
    type(domain_t), intent(in) :: domain
    type(contacts_t), intent(inout) :: old
    integer :: i, j, previous
    real(dp) :: separation(3), distance, radius_sum, normal(3)
    logical :: active

    i = pair(1)
    j = pair(2)
    entry%i = i
    entry%j = j
    if (j == 0) then
      distance = plane_distance(domain%floor, particles%position(:, i))
      call floor_geometry(entry, domain, distance, particles%radius(i))
    else if (j < 0) then
      call wheel_part_geometry(domain%wheel, domain%lengths, domain%periodic, -j, particles%position(:, i), &
        distance, normal, entry%shift, active)
      call wall_geometry(entry, normal, distance, particles%radius(i))
    else
      call minimum_image(particles, domain, i, j, separation, entry%shift, entry%key)
      distance = norm(separation)
      radius_sum = particles%radius(i) + particles%radius(j)
      call pair_geometry(entry, separation, distance, particles%radius(i), radius_sum)
    end if
    call restore_history(old, entry, copy_micro=.not. old%history_distributed, previous=previous)
    if (old%history_distributed .and. previous > 0 .and. contact_owner(i) == mpi_rank) then
      ! A previous (i,j,image) entry belongs to at most one new contact, so
      ! the owner can move its spring array even during threaded reconstruction.
      call move_alloc(old%item(previous)%micro, entry%micro)
    end if
  end subroutine reconstruct_contact

  subroutine restore_history(old, entry, copy_micro, previous)
    type(contacts_t), intent(in) :: old
    type(contact_t), intent(inout) :: entry
    logical, intent(in), optional :: copy_micro
    integer, intent(out), optional :: previous
    integer :: k
    logical :: copy_springs

    call current_geometry_as_previous(entry)
    k = old_index(old, entry)
    if (present(previous)) previous = k
    if (k > 0) then
        entry%tangent = old%item(k)%tangent
        entry%stiffness = old%item(k)%stiffness
        entry%micro_span = old%item(k)%micro_span
        entry%micro_radius = old%item(k)%micro_radius
      copy_springs = .true.
      if (present(copy_micro)) copy_springs = copy_micro
      if (copy_springs .and. allocated(old%item(k)%micro)) entry%micro = old%item(k)%micro
        entry%rolling = old%item(k)%rolling
        entry%previous_normal = old%item(k)%normal
        entry%previous_arm_i = old%item(k)%arm_i
        entry%previous_arm_j = old%item(k)%arm_j
        entry%area_charged = old%item(k)%area_charged
    end if
  end subroutine restore_history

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
