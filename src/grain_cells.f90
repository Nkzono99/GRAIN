! SPDX-License-Identifier: MPL-2.0
module grain_cells
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use grain_kinds, only: dp, i64
  use grain_contact_types, only: neighbor_list_t
  use grain_particles, only: particles_t
  use grain_domain, only: domain_t, minimum_image
  use grain_parallel, only: worker_count
  implicit none
  private
  public :: cells_t, build_cells, neighbor_cells, estimate_stencil_work
  public :: refresh_neighbors, order_neighbors
  integer, parameter :: pair_capacity = 12

  type :: cells_t
    integer :: count(3) = 1
    real(dp) :: origin(3) = 0.0_dp, width(3) = 1.0_dp
    integer, allocatable :: head(:), next(:), index(:, :)
  end type cells_t
contains
  subroutine build_cells(particles, domain, cells, error, extra_range, index_only)
    type(particles_t), intent(in) :: particles
    type(domain_t), intent(in) :: domain
    type(cells_t), intent(out) :: cells
    character(len=:), allocatable, intent(out) :: error
    real(dp), intent(in), optional :: extra_range
    logical, intent(in), optional :: index_only
    logical :: link_cells
    real(dp) :: cutoff, span(3), requested
    integer :: n, budget, axis, i, cell, workers

    n = size(particles%id)
    cutoff = 2.0_dp * maxval(particles%radius)
    if (present(extra_range)) cutoff = cutoff + extra_range
    budget = max(27, 8*n)
    do axis = 1, 3
      if (domain%periodic(axis)) then
        cells%origin(axis) = 0.0_dp
        span(axis) = domain%lengths(axis)
        requested = span(axis)/cutoff
      else
        cells%origin(axis) = minval(particles%position(axis, :))
        span(axis) = maxval(particles%position(axis, :)) - cells%origin(axis)
        requested = span(axis)/cutoff + 1.0_dp
      end if
      if (.not. ieee_is_finite(requested)) then
        error = 'Cell extent is not finite; check particle coordinates and radii.'
        return
      end if
      cells%count(axis) = max(1, int(min(real(budget, dp), requested)))
    end do
    ! Bound empty-cell storage by O(N), including sparse/unbounded domains.
    ! Coarsening only enlarges cells, so a 27-cell stencil remains sufficient.
    do while (product(int(cells%count, i64)) > int(budget, i64))
      axis = maxloc(cells%count, dim=1)
      cells%count(axis) = max(1, cells%count(axis)/2)
    end do
    cells%width = max(cutoff, span / real(cells%count, dp))
    do axis = 1, 3
      if (domain%periodic(axis)) cells%width(axis) = span(axis)/real(cells%count(axis), dp)
    end do
    ! With complete Verlet rows only the current cell coordinates are
    ! needed for sorting. Avoid building the large ordered linked lists.
    link_cells = .true.
    if (present(index_only)) link_cells = .not. index_only
    if (link_cells) then
      allocate(cells%head(product(cells%count)), source=0)
      allocate(cells%next(n))
    end if
    allocate(cells%index(3, n))
    workers = worker_count(n, 2048)
    ! Store each particle's cell in next until the ordered link pass.
    !$omp parallel do default(none) if(workers > 1) num_threads(workers) schedule(static) &
    !$omp& shared(n, cells, particles, link_cells)
    do i = 1, n
      cells%index(:, i) = 1 + int((particles%position(:, i)-cells%origin) / cells%width)
      cells%index(:, i) = max(1, min(cells%count, cells%index(:, i)))
      if (link_cells) cells%next(i) = flatten(cells%index(:, i), cells%count)
    end do
    !$omp end parallel do
    if (.not. link_cells) return
    do i = 1, n
      cell = cells%next(i)
      ! Prepending in index order keeps each list in descending index order.
      cells%next(i) = cells%head(cell)
      cells%head(cell) = i
    end do
  end subroutine build_cells

  ! A cached row is conservative while each sphere has moved at most
  ! 0.45 skin on the periodic torus. Check the geometry and rigid ownership
  ! as well, including after insertion, a radius change or a restart.
  logical function reusable(p, domain, list) result(ok)
    type(particles_t), intent(in) :: p
    type(domain_t), intent(in) :: domain
    type(neighbor_list_t), intent(in) :: list
    integer :: i, axis, workers, n
    real(dp) :: d(3)
    logical :: moved

    ok = .false.
    if (.not. allocated(list%partner)) return
    n = size(p%id)
    if (size(list%partner,2) /= n) return
    if (allocated(list%owner) .neqv. allocated(p%owner)) return
    if (any(list%periodic .neqv. domain%periodic)) return
    if (any(list%lengths /= domain%lengths)) return
    workers = worker_count(n, 512)
    moved = .false.
    !$omp parallel do default(none) if(workers > 1) num_threads(workers) schedule(static) &
    !$omp& shared(p, domain, list, n) private(d, axis) reduction(.or.:moved)
    do i = 1, n
      if (allocated(p%owner)) then
        if (list%owner(i) /= p%owner(i)) moved = .true.
      end if
      if (p%radius(i) /= list%radius(i)) moved = .true.
      d = abs(p%position(:,i)-list%position(:,i))
      do axis = 1, 3
        if (domain%periodic(axis)) d(axis) = min(d(axis), domain%lengths(axis)-d(axis))
      end do
      if (sum(d*d) > (0.45_dp*list%skin)**2) moved = .true.
    end do
    !$omp end parallel do
    ok = .not. moved
  end function

  subroutine refresh_neighbors(p, domain, list, error)
    type(particles_t), intent(in) :: p
    type(domain_t), intent(in) :: domain
    type(neighbor_list_t), intent(inout) :: list
    character(len=:), allocatable, intent(out) :: error
    type(cells_t) :: wide
    integer :: n, i, j, cell, nearby(27), ncell, shift(3), count, workers
    integer(i64) :: key(3)
    real(dp) :: d(3), cutoff
    logical :: complete, same_owner

    if (reusable(p, domain, list)) return
    n = size(p%id)
    list%skin = 0.25_dp*maxval(p%radius)
    call build_cells(p, domain, wide, error, list%skin)
    if (allocated(error)) return
    if (allocated(list%partner)) then
      if (size(list%partner,2) /= n) deallocate(list%partner)
    end if
    if (.not. allocated(list%partner)) allocate(list%partner(0:pair_capacity,n))
    if (allocated(p%owner)) then
      list%owner = p%owner
    else if (allocated(list%owner)) then
      deallocate(list%owner)
    end if
    list%position = p%position
    list%radius = p%radius
    list%lengths = domain%lengths
    list%periodic = domain%periodic
    workers = worker_count(n, 512)
    complete = .true.
    !$omp parallel do default(none) if(workers > 1) num_threads(workers) schedule(dynamic,128) &
    !$omp& shared(p, list, domain, wide, n) reduction(.and.:complete) &
    !$omp& private(j, shift, key, d, cutoff, cell, nearby, ncell, count, same_owner)
    do i = 1, n
      count = 0
      call neighbor_cells(wide, domain, i, nearby, ncell)
      stencil: do cell = 1, ncell
        j = wide%head(nearby(cell))
        do while (j > i)
          same_owner = .false.
          if (allocated(p%owner)) same_owner = p%owner(i) == p%owner(j)
          if (.not. same_owner) then
            call minimum_image(p, domain, i, j, d, shift, key)
            cutoff = p%radius(i)+p%radius(j)+list%skin
            if (sum(d*d) <= cutoff**2) then
              if (count == pair_capacity) then
                ! Bound memory for polydisperse and crowded beds. This row
                ! will search the normal cells, never a truncated list.
                complete = .false.
                count = -1
                exit stencil
              end if
              count = count+1
              list%partner(count,i) = j
            end if
          end if
          j = wide%next(j)
        end do
      end do stencil
      list%partner(0,i) = count
    end do
    !$omp end parallel do
    list%complete = complete
  end subroutine refresh_neighbors

  ! Match neighbor_cells in the CURRENT unpadded cells, including at a
  ! periodic seam. x runs fastest, then y then z. Within a cell j decreases.
  pure subroutine order_neighbors(cells, domain, i, partners, n)
    type(cells_t), intent(in) :: cells
    type(domain_t), intent(in) :: domain
    integer, intent(in) :: i, n
    integer, intent(inout) :: partners(:)
    integer :: start(3), d(3), rank(pair_capacity), slot, k, r, j

    if (n < 2) return
    start = cells%index(:,i)-1
    where (start == 0) start = merge(cells%count, 1, domain%periodic)
    do k = 1, n
      j = partners(k)
      d = cells%index(:,j)-start
      where (d < 0) d = d+cells%count
      r = d(1)+3*d(2)+9*d(3)
      slot = k
      do while (slot > 1)
        if (rank(slot-1) < r) exit
        if (rank(slot-1) == r .and. partners(slot-1) > j) exit
        rank(slot) = rank(slot-1)
        partners(slot) = partners(slot-1)
        slot = slot-1
      end do
      rank(slot) = r
      partners(slot) = j
    end do
  end subroutine order_neighbors

  subroutine neighbor_cells(cells, domain, particle, neighbors, n)
    type(cells_t), intent(in) :: cells
    type(domain_t), intent(in) :: domain
    integer, intent(in) :: particle
    integer, intent(out) :: neighbors(27), n
    integer :: adjacent(3,3), counts(3), axis, x, y, z, row

    ! Deduplicate on each axis before forming the stencil. Taking the first
    ! occurrence on each axis keeps the cell traversal order at periodic seams.
    do axis = 1, 3
      call axis_neighbors(cells%index(axis, particle), cells%count(axis), domain%periodic(axis), &
        adjacent(:, axis), counts(axis))
    end do
    n = 0
    do z = 1, counts(3)
      do y = 1, counts(2)
        row = cells%count(1)*(adjacent(y,2)-1 + cells%count(2)*(adjacent(z,3)-1))
        do x = 1, counts(1)
          n = n + 1
          neighbors(n) = row + adjacent(x,1)
        end do
      end do
    end do
  end subroutine neighbor_cells

  ! Count only pairs the search will examine (j > i). While sweeping
  ! backwards, each cell count contains its particles in later rows.
  subroutine estimate_stencil_work(cells, domain, prefix)
    type(cells_t), intent(in) :: cells
    type(domain_t), intent(in) :: domain
    integer(i64), allocatable, intent(out) :: prefix(:)
    integer, allocatable :: later(:)
    integer :: n, i, cell, neighbors(27), count

    n = size(cells%next)
    allocate(later(size(cells%head)), source=0)
    allocate(prefix(0:n))
    prefix(0) = 0
    do i = n, 1, -1
      call neighbor_cells(cells, domain, i, neighbors, count)
      prefix(i) = 1_i64+sum(later(neighbors(:count)))
      cell = flatten(cells%index(:, i), cells%count)
      later(cell) = later(cell)+1
    end do
    do i = 1, n
      prefix(i) = prefix(i)+prefix(i-1)
    end do
  end subroutine estimate_stencil_work

  pure subroutine axis_neighbors(index, count, periodic, adjacent, n)
    integer, intent(in) :: index, count
    logical, intent(in) :: periodic
    integer, intent(out) :: adjacent(3), n
    integer :: j, first

    first = index-1
    if (periodic) then
      if (first == 0) first = count
      n = min(3, count)
    else
      first = max(1, first)
      n = min(count, index+1)-first+1
    end if
    do j = 1, n
      adjacent(j) = first
      first = first+1
      if (first > count) first = 1
    end do
  end subroutine axis_neighbors

  pure function flatten(index, count) result(cell)
    integer, intent(in) :: index(3), count(3)
    integer :: cell
    cell = index(1) + count(1) * (index(2)-1 + count(2)*(index(3)-1))
  end function flatten
end module grain_cells
