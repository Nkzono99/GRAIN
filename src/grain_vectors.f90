! SPDX-License-Identifier: MPL-2.0
module grain_vectors
  use grain_kinds, only: dp
  implicit none
  private
  public :: cross, norm, transport_tangent, spin_tangent
contains
  pure function cross(a, b) result(c)
    real(dp), intent(in) :: a(3), b(3)
    real(dp) :: c(3)
    c = [a(2)*b(3)-a(3)*b(2), a(3)*b(1)-a(1)*b(3), a(1)*b(2)-a(2)*b(1)]
  end function cross

  pure function norm(a) result(length)
    real(dp), intent(in) :: a(3)
    real(dp) :: length
    length = norm2(a)
  end function norm

  ! Minimal rotation mapping unit normal a to b; preserves spring length.
  pure function transport_tangent(vector, a, b) result(rotated)
    real(dp), intent(in) :: vector(3), a(3), b(3)
    real(dp) :: rotated(3), k(3), cosine, axis(3)
    integer :: component
    cosine = max(-1.0_dp, min(1.0_dp, dot_product(a, b)))
    k = cross(a, b)
    if (cosine > -1.0_dp + 1.0e-12_dp) then
      rotated = vector + cross(k, vector) + cross(k, cross(k, vector))/(1.0_dp+cosine)
    else
      ! Deterministic half turn for the degenerate antiparallel case.
      component = minloc(abs(a), dim=1)
      axis = 0.0_dp
      axis(component) = 1.0_dp
      axis = cross(a, axis)
      axis = axis / norm(axis)
      rotated = 2.0_dp * dot_product(axis, vector) * axis - vector
    end if
    rotated = rotated - dot_product(rotated, b) * b
  end function transport_tangent

  pure function spin_tangent(vector, normal, angle) result(rotated)
    real(dp), intent(in) :: vector(3), normal(3), angle
    real(dp) :: rotated(3)
    rotated = cos(angle) * vector + sin(angle) * cross(normal, vector)
  end function spin_tangent
end module grain_vectors
