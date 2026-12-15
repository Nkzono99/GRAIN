! SPDX-License-Identifier: MPL-2.0
module grain_domain
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use grain_kinds, only: dp, i64
  use grain_particles, only: particles_t
  use grain_walls, only: plane_t
  use grain_wheel, only: wheel_t
  implicit none
  private
  public :: domain_t, wrap_particles, minimum_image

  type :: domain_t
    real(dp) :: lengths(3) = 0.0_dp
    logical :: periodic(3) = .false.
    real(dp) :: gravity(3) = [0.0_dp, 0.0_dp, -1.62_dp]
    type(plane_t) :: floor
    ! Optional kinematic wheel; its parts are walls like the floor (grain_wheel).
    type(wheel_t) :: wheel
  end type domain_t
contains
  subroutine wrap_particles(particles, domain, error)
    type(particles_t), intent(inout) :: particles
    type(domain_t), intent(in) :: domain
    character(len=:), allocatable, intent(out) :: error
    integer :: axis, i
    integer(i64) :: turns
    real(dp) :: ratio

    if (any(.not. ieee_is_finite(particles%position))) then
      error = 'Non-finite particle position; reduce dt or check input magnitudes.'
      return
    end if
    do axis = 1, 3
      if (.not. domain%periodic(axis)) cycle
      do i = 1, size(particles%id)
        if (abs(particles%image(axis, i)) > huge(0_i64)/2_i64) then
          error = 'Periodic image counter exhausted.'
          return
        end if
        ! Avoid division and floating-point modulo for interior points.
        ! Keep the zero case on the original path to canonicalise signed zeros.
        if (particles%position(axis, i) > 0 .and. particles%position(axis, i) < domain%lengths(axis)) cycle
        ratio = particles%position(axis, i) / domain%lengths(axis)
        if (.not. ieee_is_finite(ratio)) then
          error = 'Periodic displacement is not finite.'
          return
        end if
        if (abs(ratio) > real(huge(0_i64)/4_i64, dp)) then
          error = 'Periodic displacement exceeds image counter range.'
          return
        end if
        turns = floor(ratio, kind=i64)
        particles%image(axis, i) = particles%image(axis, i) + turns
        particles%position(axis, i) = modulo(particles%position(axis, i), domain%lengths(axis))
      end do
    end do
  end subroutine wrap_particles

  ! shift is added to j's wrapped position. Key is relative to unwrapped IDs.
  pure subroutine minimum_image(particles, domain, i, j, separation, shift, key)
    type(particles_t), intent(in) :: particles
    type(domain_t), intent(in) :: domain
    integer, intent(in) :: i, j
    real(dp), intent(out) :: separation(3)
    integer, intent(out) :: shift(3)
    integer(i64), intent(out) :: key(3)
    integer :: axis

    separation = particles%position(:, j) - particles%position(:, i)
    shift = 0
    do axis = 1, 3
      if (.not. domain%periodic(axis)) cycle
      if (abs(separation(axis)) < 0.5_dp*domain%lengths(axis)) cycle
      shift(axis) = -nint(separation(axis) / domain%lengths(axis))
      separation(axis) = separation(axis) + real(shift(axis), dp) * domain%lengths(axis)
    end do
    key = int(shift, i64) + particles%image(:, i) - particles%image(:, j)
  end subroutine minimum_image
end module grain_domain
