! SPDX-License-Identifier: MPL-2.0
module grain_cells
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use grain_kinds, only: dp, i64
  use grain_particles, only: particles_t
  use grain_domain, only: domain_t
  implicit none
  private
  public :: cells_t, build_cells, neighbor_cells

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
    integer :: n, budget, axis, i, cell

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
    allocate(cells%next(n), source=0)
    allocate(cells%index(3, n))
    do i = 1, n
      cells%index(:, i) = 1 + int((particles%position(:, i)-cells%origin) / cells%width)
      cells%index(:, i) = max(1, min(cells%count, cells%index(:, i)))
      cell = flatten(cells%index(:, i), cells%count)
      cells%next(i) = cells%head(cell)
      cells%head(cell) = i
    end do
  end subroutine build_cells

  subroutine neighbor_cells(cells, domain, particle, neighbors, n)
    type(cells_t), intent(in) :: cells
    type(domain_t), intent(in) :: domain
    integer, intent(in) :: particle
    integer, intent(out) :: neighbors(27), n
    integer :: dx, dy, dz, index(3), axis, cell
    logical :: valid

    n = 0
    do dz = -1, 1
      do dy = -1, 1
        do dx = -1, 1
          index = cells%index(:, particle) + [dx, dy, dz]
          valid = .true.
          do axis = 1, 3
            if (domain%periodic(axis)) then
              index(axis) = 1 + modulo(index(axis)-1, cells%count(axis))
            else if (index(axis) < 1 .or. index(axis) > cells%count(axis)) then
              valid = .false.
            end if
          end do
          if (.not. valid) cycle
          cell = flatten(index, cells%count)
          ! Counts of one or two make different stencil offsets alias.
          if (any(neighbors(:n) == cell)) cycle
          n = n + 1
          neighbors(n) = cell
        end do
      end do
    end do
  end subroutine neighbor_cells

  pure function flatten(index, count) result(cell)
    integer, intent(in) :: index(3), count(3)
    integer :: cell
    cell = index(1) + count(1) * (index(2)-1 + count(2)*(index(3)-1))
  end function flatten
end module grain_cells
