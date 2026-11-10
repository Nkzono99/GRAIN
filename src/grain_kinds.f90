! SPDX-License-Identifier: MPL-2.0
module grain_kinds
  use, intrinsic :: iso_fortran_env, only: real64, int64
  implicit none
  private
  public :: dp, i64, pi

  integer, parameter :: dp = real64, i64 = int64
  real(dp), parameter :: pi = acos(-1.0_dp)
end module grain_kinds
