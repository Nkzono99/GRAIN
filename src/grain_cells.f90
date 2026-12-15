! SPDX-License-Identifier: MPL-2.0
module grain_cells
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use grain_kinds, only: dp, i64
  use grain_particles, only: particles_t
  use grain_domain, only: domain_t
  use grain_parallel, only: worker_count
  implicit none
  private
  public :: cells_t, build_cells, neighbor_cells, estimate_stencil_work

  type :: cells_t
    integer :: count(3) = 1
    real(dp) :: origin(3) = 0.0_dp, width(3) = 1.0_dp
    integer, allocatable :: head(:), next(:), index(:, :)
  end type cells_t
contains
  subroutine build_cells(particles, domain, cells, error, extra_range)
    type(particles_t), intent(in) :: particles
    type(domain_t), intent(in) :: domain
    type(cells_t), intent(out) :: cells
    character(len=:), allocatable, intent(out) :: error
    real(dp), intent(in), optional :: extra_range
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
    allocate(cells%head(product(cells%count)), source=0)
    allocate(cells%next(n))
    allocate(cells%index(3, n))
    workers = worker_count(n, 2048)
    ! Store each particle's cell in next until the ordered link pass.
    !$omp parallel do default(none) if(workers > 1) num_threads(workers) schedule(static) shared(n, cells, particles)
    do i = 1, n
      cells%index(:, i) = 1 + int((particles%position(:, i)-cells%origin) / cells%width)
      cells%index(:, i) = max(1, min(cells%count, cells%index(:, i)))
      cells%next(i) = flatten(cells%index(:, i), cells%count)
    end do
    !$omp end parallel do
    do i = 1, n
      cell = cells%next(i)
      ! Prepending in index order keeps each list in descending index order.
      cells%next(i) = cells%head(cell)
      cells%head(cell) = i
    end do
  end subroutine build_cells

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
