! SPDX-License-Identifier: MPL-2.0
module grain_orientation
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use grain_kinds, only: dp
  use grain_vectors, only: cross
  implicit none
  private
  public :: advance_orientation, valid_orientation

contains

  ! Scalar-first unit quaternion (w,x,y,z), active body-to-world rotation.
  pure logical function valid_orientation(q) result(valid)
    real(dp), intent(in) :: q(4)
    valid = .false.
    if (any(.not. ieee_is_finite(q))) return
    if (any(abs(q) > 1.0_dp + 1.0e-10_dp)) return
    valid = abs(sum(q*q)-1.0_dp) <= 1.0e-10_dp
  end function

  ! omega is in world coordinates and sampled at the drift midpoint.
  ! Left multiplication by exp(dt*[0,omega]/2) avoids Euler-angle singularities.
  pure subroutine advance_orientation(q, omega, dt)
    real(dp), intent(inout) :: q(4)
    real(dp), intent(in) :: omega(3), dt
    real(dp) :: half_rotation(3), angle, sinc, scalar, vector(3), next(4)

    half_rotation = (0.5_dp*dt)*omega
    angle = norm2(half_rotation)
    if (angle < 1.0e-8_dp) then
      sinc = 1.0_dp-angle**2/6.0_dp
    else
      sinc = sin(angle)/angle
    end if
    scalar = cos(angle)
    vector = sinc*half_rotation
    next(1) = scalar*q(1)-dot_product(vector,q(2:4))
    next(2:4) = scalar*q(2:4)+q(1)*vector+cross(vector,q(2:4))
    q = next/norm2(next)
  end subroutine
end module grain_orientation
