! SPDX-License-Identifier: MPL-2.0
module grain_rigid
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use grain_kinds, only: dp, i64
  use grain_orientation, only: advance_orientation
  implicit none
  private
  public :: clump_shape_t, read_clump, rotation_matrix, rigid_omega, rigid_drift
  type :: clump_shape_t
    integer :: n = 0
    real(dp) :: volume = 0, inertia(3) = 0, bound = 0
    real(dp), allocatable :: center(:,:), radius(:)
  end type
contains
  subroutine read_clump(path,shape,error)
    character(len=*), intent(in) :: path
    type(clump_shape_t), intent(out) :: shape
    character(len=:), allocatable, intent(out) :: error
    character(len=32) :: magic
    integer :: unit,stat,i
    open(newunit=unit,file=path,status='old',action='read',iostat=stat)
    if (stat /= 0) then
      error = 'Cannot open clump shape: '//path
      return
    end if
    read(unit,*,iostat=stat) magic
    if (stat == 0) then
      if (trim(magic) /= 'GRAINCLUMP1') stat = 1
    end if
    if (stat == 0) read(unit,*,iostat=stat) shape%n
    if (shape%n < 1 .or. shape%n > 512) stat = 1
    if (stat == 0) read(unit,*,iostat=stat) shape%volume,shape%inertia,shape%bound
    if (stat == 0) then
      allocate(shape%center(3,shape%n),shape%radius(shape%n))
      do i=1,shape%n
        read(unit,*,iostat=stat) shape%center(:,i),shape%radius(i)
        if (stat /= 0) exit
      end do
    end if
    close(unit)
    if (stat /= 0) then
      error = 'Malformed GRAINCLUMP1 shape: '//path
      return
    end if
    if (any(.not. ieee_is_finite([shape%volume,shape%inertia,shape%bound])) .or. &
        any(.not. ieee_is_finite(shape%center)) .or. any(.not. ieee_is_finite(shape%radius))) then
      error = 'Clump geometry and mass properties must be finite.'
    else if (shape%volume <= 0 .or. any(shape%inertia <= 0) .or. any(shape%radius <= 0)) then
      error = 'Clump volume, principal inertia and member radii must be positive.'
    else if (maxval(shape%inertia) > sum(shape%inertia)-maxval(shape%inertia)) then
      error = 'Principal inertia must satisfy the rigid-body triangle inequality.'
    else
      do i=1,shape%n
        if (norm2(shape%center(:,i))+shape%radius(i) > shape%bound*(1+1e-12_dp)) &
          error = 'Clump bounding radius does not enclose all members.'
      end do
    end if
  end subroutine

  pure function rotation_matrix(q) result(r)
    real(dp), intent(in) :: q(4)
    real(dp) :: r(3,3),w,x,y,z
    w=q(1); x=q(2); y=q(3); z=q(4)
    r(:,1)=[1-2*(y*y+z*z),2*(x*y+w*z),2*(x*z-w*y)]
    r(:,2)=[2*(x*y-w*z),1-2*(x*x+z*z),2*(y*z+w*x)]
    r(:,3)=[2*(x*z+w*y),2*(y*z-w*x),1-2*(x*x+y*y)]
  end function

  pure function rigid_omega(q,momentum,inertia) result(omega)
    real(dp), intent(in) :: q(4),momentum(3),inertia(3)
    real(dp) :: omega(3),r(3,3)
    r=rotation_matrix(q)
    omega=matmul(r,matmul(transpose(r),momentum)/inertia)
  end function

  subroutine rigid_drift(q,momentum,inertia,dt)
    real(dp), intent(inout) :: q(4)
    real(dp), intent(in) :: momentum(3),inertia(3),dt
    real(dp) :: half(4),previous(4),omega(3)
    integer :: iteration
    half=q
    ! Midpoint orientation with fixed world angular momentum. Unlike omega +=
    ! torque/I_scalar, this includes free precession of an asymmetric body.
    do iteration=1,8
      previous=half
      omega=rigid_omega(half,momentum,inertia)
      half=q
      call advance_orientation(half,omega,dt/2)
      ! A bitwise fixed point cannot change in the remaining iterations.
      if (all(transfer(half,0_i64,4)==transfer(previous,0_i64,4))) exit
    end do
    omega=rigid_omega(half,momentum,inertia)
    call advance_orientation(q,omega,dt)
  end subroutine
end module
