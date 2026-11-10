! SPDX-License-Identifier: MPL-2.0
module grain_vibration
  use grain_kinds, only: dp, pi
  implicit none
  private
  public :: vibration_t, box_motion, vibration_end

  ! Translation of the entire box/floor; particle coordinates stay box-relative.
  type :: vibration_t
    logical :: enabled = .false.
    real(dp) :: amplitude(3) = 0.0_dp, frequency_hz = 1.0_dp, start_time = 0.0_dp
    integer :: cycles = 10, ramp_cycles = 2
  end type
contains
  pure real(dp) function vibration_end(v) result(time)
    type(vibration_t), intent(in) :: v
    time = 0.0_dp
    if (v%enabled) time = v%start_time+real(v%cycles,dp)/v%frequency_hz
  end function

  pure subroutine box_motion(v,time,position,velocity,acceleration)
    type(vibration_t), intent(in) :: v
    real(dp), intent(in) :: time
    real(dp), intent(out) :: position(3),velocity(3),acceleration(3)
    real(dp) :: tau,duration,ramp,s,envelope,first,second,sign,omega,sine,cosine
    position = 0
    velocity = 0
    acceleration = 0
    if (.not. v%enabled) return
    tau = time-v%start_time
    duration = real(v%cycles,dp)/v%frequency_hz
    if (tau <= 0 .or. tau >= duration) return
    ramp = real(v%ramp_cycles,dp)/v%frequency_hz
    envelope = 1
    first = 0
    second = 0
    if (tau < ramp .or. tau > duration-ramp) then
      s = min(tau,duration-tau)/ramp
      sign = 1
      if (tau > duration-ramp) sign = -1
      ! Quintic envelope: displacement, velocity and acceleration join at zero.
      envelope = s**3*(10+s*(-15+6*s))
      first = sign*30*s**2*(1-s)**2/ramp
      second = 60*s*(1-s)*(1-2*s)/ramp**2
    end if
    omega = 2*pi*v%frequency_hz
    sine = sin(omega*tau)
    cosine = cos(omega*tau)
    position = v%amplitude*envelope*sine
    velocity = v%amplitude*(first*sine+omega*envelope*cosine)
    acceleration = v%amplitude*((second-omega**2*envelope)*sine+2*omega*first*cosine)
  end subroutine
end module grain_vibration
