! SPDX-License-Identifier: MPL-2.0
module grain_adhesion
  use grain_kinds, only: dp, pi
  implicit none
  private
  public :: adhesion_t, jkr_gap, jkr_radius, jkr_force, jkr_potential, pull_off

  type :: adhesion_t
    character(len=8) :: model = 'none'
    real(dp) :: force = 0.0_dp
    ! Work of adhesion W (J/m^2), i.e. twice the single-surface energy.
    real(dp) :: work = 0.0_dp
    ! Rigid clumps only: proxy contacts of one body pair closer than this ratio x the
    ! smaller body radius are one physical contact and share one pull-off force.
    real(dp) :: clump_merge_ratio = 0.3_dp
    logical :: clump_merge_given = .false.
  end type
contains
  pure function pull_off(adhesion, radius) result(force)
    type(adhesion_t), intent(in) :: adhesion
    real(dp), intent(in) :: radius
    real(dp) :: force
    force = 0.0_dp
    if (adhesion%model == 'constant') force = adhesion%force
    if (adhesion%model == 'jkr') force = 1.5_dp*pi*adhesion%work*radius
  end function

  ! Displacement-controlled instability: d(delta)/da = 0. This differs
  ! from the load-controlled pull-off point (minimum F = -3*pi*W*R/2).
  pure function jkr_gap(radius, young, work) result(gap)
    real(dp), intent(in) :: radius, young, work
    real(dp) :: gap, x
    x = (sqrt(2*pi*work/young)*radius/4)**(1.0_dp/3)
    gap = 3*x**4/radius
  end function

  pure function jkr_radius(overlap, radius, young, work) result(a)
    real(dp), intent(in) :: overlap, radius, young, work
    real(dp) :: a, lo, hi, mid, c, residual
    integer :: k
    if (work <= 0.0_dp) then
      a = sqrt(radius*max(0.0_dp, overlap))
      return
    end if
    c = sqrt(2*pi*work/young)
    lo = (c*radius/4)**(1.0_dp/3)
    hi = max((4*c*radius)**(1.0_dp/3), (4*radius*max(0.0_dp, overlap))**0.25_dp)
    ! Solve in sqrt(a) on the stable branch, with a bracket valid at snap-off.
    do k = 1, 60
      mid = (lo+hi)/2
      residual = mid**4/radius-c*mid-overlap
      if (residual > 0) then
        hi = mid
      else
        lo = mid
      end if
    end do
    a = ((lo+hi)/2)**2
  end function

  pure function jkr_force(a, radius, young, work) result(force)
    real(dp), intent(in) :: a, radius, young, work
    real(dp) :: force
    force = 4*young*a**3/(3*radius) - sqrt(8*pi*work*young*a**3)
  end function

  ! Antiderivative of F(delta), expressed in contact radius a; U(0)=0.
  pure function jkr_potential(a, radius, young, work) result(energy)
    real(dp), intent(in) :: a, radius, young, work
    real(dp) :: energy
    energy = 8*young*a**5/(15*radius**2) &
      - 4*sqrt(2*pi*work*young)*a**3.5_dp/(3*radius) + pi*work*a**2
  end function
end module grain_adhesion
