! SPDX-License-Identifier: MPL-2.0
module test_support
  use, intrinsic :: iso_fortran_env, only: error_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use grain_kinds, only: dp
  implicit none
  private
  public :: check, close_to, no_error
contains
  subroutine no_error(error)
    character(len=:), allocatable, intent(in) :: error
    if (allocated(error)) write(error_unit, '(a)') error
    call check(.not. allocated(error), 'operation succeeds')
  end subroutine no_error

  subroutine check(condition, message)
    logical, intent(in) :: condition
    character(len=*), intent(in) :: message
    if (condition) return
    write(error_unit, '(a)') 'FAIL: '//message
    error stop 1
  end subroutine check

  subroutine close_to(actual, expected, tolerance, message)
    real(dp), intent(in) :: actual, expected, tolerance
    character(len=*), intent(in) :: message
    call check(ieee_is_finite(actual), message//' (not finite)')
    if (abs(actual - expected) <= tolerance) return
    write(error_unit, '(a,3es24.15)') 'actual, expected, tolerance: ', actual, expected, tolerance
    call check(.false., message)
  end subroutine close_to
end module test_support
