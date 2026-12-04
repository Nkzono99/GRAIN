! SPDX-License-Identifier: MPL-2.0
! Original implementation of the MDR elastic foundation formulation:
! Lyashenko & Popov, Scientific Reports 5, 8479 (2015), doi:10.1038/srep08479.
module grain_microslip
  use grain_kinds, only: dp
  use grain_vectors, only: norm, transport_tangent, spin_tangent
  use grain_contact_types, only: contact_t, mdr_spring_count
  implicit none
  private
  public :: microslip_force
contains
  subroutine microslip_force(c,a,kt,ct,load,mu,radius,young,mass,vn,vt,increment,angle,dt)
    type(contact_t), intent(inout) :: c
    real(dp), intent(in) :: a,kt,ct,load,mu,radius,young,mass,vn,vt(3),increment(3),angle,dt
    real(dp) :: predicted,elastic_k,dx,lo,hi,width,old_width,ks,cap,force(3),damp(3),magnitude
    real(dp) :: old_span,coordinate,fraction,old(3,mdr_spring_count)
    integer :: s,j
    if (a <= 0 .or. load <= 0 .or. mu <= 0) then
      if (allocated(c%micro)) c%micro = 0
      c%ft = 0
      return
    end if
    if (.not. allocated(c%micro)) then
      allocate(c%micro(3,mdr_spring_count),source=0.0_dp)
      elastic_k = (4.0_dp/3)*young*sqrt(radius)
      predicted = (5*mass*vn**2/(4*elastic_k)+max(c%overlap,0.0_dp)**2.5_dp)**0.4_dp
      c%micro_span = 1.25_dp*max(a,sqrt(radius*predicted))
    end if
    ! Expand a persistent material-coordinate grid if a later load exceeds
    ! the initial impact estimate. Interpolate only the old contacted region.
    if (a > c%micro_span) then
      old = c%micro
      old_span = c%micro_span
      c%micro_span = 2*c%micro_span
      do while (a > c%micro_span)
        c%micro_span = 2*c%micro_span
      end do
      c%micro = 0
      do s=1,size(c%micro,2)
        coordinate = (s-0.5_dp)*c%micro_span/size(c%micro,2)
        if (coordinate >= c%micro_radius) cycle
        fraction = coordinate/(old_span/size(c%micro,2))+0.5_dp
        j = max(1,min(size(c%micro,2)-1,int(fraction)))
        fraction = max(0.0_dp,min(1.0_dp,fraction-j))
        c%micro(:,s) = (1-fraction)*old(:,j)+fraction*old(:,j+1)
      end do
    end if
    dx = c%micro_span/size(c%micro,2)
    c%ft = 0
    do s=1,size(c%micro,2)
      lo = (s-1)*dx
      hi = min(s*dx,a)
      width = max(0.0_dp,hi-lo)
      if (width <= 0) then
        c%micro(:,s) = 0
        cycle
      end if
      old_width = max(0.0_dp,min(s*dx,c%micro_radius)-lo)
      c%micro(:,s) = transport_tangent(c%micro(:,s),c%previous_normal,c%normal)
      c%micro(:,s) = spin_tangent(c%micro(:,s),c%normal,angle)
      if (width > old_width) c%micro(:,s) = c%micro(:,s)*(old_width/width)
      c%micro(:,s) = c%micro(:,s)+dt*increment
      ! kt=8 G* a; symmetric +/-x foundation intervals have stiffness
      ! 8 G* dx. Integrate the parabolic normal line load exactly per cell.
      ks = kt*width/a
      cap = mu*load*(a*a*width-(hi**3-lo**3)/3)/(2*a**3/3)
      damp = ct*(width/a)*vt
      force = -ks*c%micro(:,s)-damp
      magnitude = norm(force)
      if (magnitude > cap) then
        force = force*(cap/magnitude)
        c%micro(:,s) = -(force+damp)/ks
      end if
      c%ft = c%ft+force
    end do
    c%micro_radius = a
    c%tangent = -(c%ft+ct*vt)/kt
  end subroutine
end module grain_microslip
