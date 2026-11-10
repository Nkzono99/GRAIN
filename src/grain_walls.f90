! SPDX-License-Identifier: MPL-2.0
module grain_walls
  use grain_kinds, only: dp
  implicit none
  private
  public :: plane_t, plane_distance

  ! Stationary, infinite half-space: normal.position >= offset is accessible.
  type :: plane_t
    logical :: enabled = .false.
    real(dp) :: normal(3) = [0.0_dp, 0.0_dp, 1.0_dp]
    real(dp) :: offset = 0.0_dp
  end type plane_t
contains
  pure function plane_distance(plane, position) result(distance)
    type(plane_t), intent(in) :: plane
    real(dp), intent(in) :: position(3)
    real(dp) :: distance
    distance = dot_product(plane%normal, position) - plane%offset
  end function plane_distance
end module grain_walls
