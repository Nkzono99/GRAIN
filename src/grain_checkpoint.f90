! SPDX-License-Identifier: MPL-2.0
module grain_checkpoint
  use, intrinsic :: iso_c_binding, only: c_int, c_char, c_null_char
  use, intrinsic :: iso_fortran_env, only: int8, int32
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use grain_kinds, only: dp, i64
  use grain_particles, only: particles_t, initialize_particles
  use grain_orientation, only: valid_orientation
  use grain_contact_types, only: contacts_t, contact_t, mdr_spring_count
  use grain_contact_exchange, only: gather_checkpoint_history, discard_remote_springs
  use grain_deposition, only: deposition_state_t
  use grain_mpi, only: mpi_rank
  implicit none
  private
  public :: write_checkpoint, write_distributed_checkpoint, read_checkpoint, write_snapshot
  character(len=12), parameter :: magic = 'PEM3DCK0004'
  character(len=8), parameter :: charge_magic = 'TRIBO001'
  interface
    function rename_file(old,new) bind(C,name='rename') result(stat)
      import c_char,c_int
      character(kind=c_char), intent(in) :: old(*),new(*)
      integer(c_int) :: stat
    end function
  end interface
contains
  ! All ranks call this entry point. The file codec only sees the complete state on rank 0.
  subroutine write_distributed_checkpoint(path, signature, step, particles, contacts, state, error, floor_charge)
    character(len=*), intent(in) :: path, signature
    integer(i64), intent(in) :: step
    type(particles_t), intent(in) :: particles
    type(contacts_t), intent(inout) :: contacts
    type(deposition_state_t), intent(in) :: state
    character(len=:), allocatable, intent(out) :: error
    real(dp), intent(in), optional :: floor_charge

    call gather_checkpoint_history(contacts)
    if (mpi_rank /= 0) return
    call write_checkpoint(path, signature, step, particles, contacts, state, error, floor_charge)
    if (contacts%history_distributed) call discard_remote_springs(contacts)
  end subroutine write_distributed_checkpoint

  ! floor_charge is passed exactly when [tribocharging] is active; the charge
  ! block is then appended after the contacts. Files without it are unchanged.
  subroutine write_checkpoint(path,signature,step,p,c,state,error,floor_charge)
    character(len=*), intent(in) :: path,signature
    integer(i64), intent(in) :: step
    type(particles_t), intent(in) :: p
    type(contacts_t), intent(in) :: c
    type(deposition_state_t), intent(in) :: state
    character(len=:), allocatable, intent(out) :: error
    real(dp), intent(in), optional :: floor_charge
    integer :: unit,stat,close_stat,n,k
    integer, allocatable :: row(:)
    character(len=512) :: message
    integer(i64) :: checksum, bytes
    n = size(p%id)
    allocate(row(n+1),source=1)
    if (allocated(c%row)) row = c%row
    open(newunit=unit,file=path//'.tmp',status='replace',access='stream',form='unformatted', &
      action='readwrite',iostat=stat,iomsg=message)
    if (stat /= 0) then
      error = 'Cannot open checkpoint '//path//': '//trim(message)
      return
    end if
    write(unit,iostat=stat,iomsg=message) magic,len(signature),signature,step,n,c%n,state, &
      p%id,p%image,p%radius,p%mass,p%inertia,p%position,p%velocity,p%omega,p%orientation,p%force,p%torque,row
    do k=1,c%n
      if (stat /= 0) exit
      call write_contact(unit,c%item(k),stat)
    end do
    if (stat == 0 .and. present(floor_charge)) then
      if (.not. allocated(p%charge)) then
        stat = 1
        message = 'tribocharging state is not initialized'
      else if (size(p%charge) /= n) then
        stat = 1
        message = 'tribocharging state does not match the particle count'
      else
        write(unit,iostat=stat,iomsg=message) charge_magic,floor_charge,p%charge,p%donors,p%acceptors
        if (stat == 0 .and. c%n > 0) write(unit,iostat=stat,iomsg=message) c%item(:c%n)%area_charged
      end if
    end if
    if (stat == 0) then
      inquire(unit=unit,size=bytes)
      call file_checksum(unit,bytes,checksum,stat)
      if (stat == 0) write(unit,pos=bytes+1,iostat=stat) checksum
    end if
    close(unit,iostat=close_stat)
    if (stat /= 0 .or. close_stat /= 0) then
      error = 'Cannot write checkpoint '//path//': '//trim(message)
      return
    end if
    stat = rename_file(path//'.tmp'//c_null_char,path//c_null_char)
    if (stat /= 0) error = 'Cannot atomically replace checkpoint '//path
  end subroutine

  subroutine read_checkpoint(path,signature,max_particles,step,p,c,state,error,floor_charge)
    character(len=*), intent(in) :: path,signature
    integer, intent(in) :: max_particles
    integer(i64), intent(out) :: step
    type(particles_t), intent(out) :: p
    type(contacts_t), intent(out) :: c
    type(deposition_state_t), intent(out) :: state
    character(len=:), allocatable, intent(out) :: error
    real(dp), intent(out), optional :: floor_charge
    character(len=12) :: marker
    character(len=len(charge_magic)) :: charge_marker
    real(dp), allocatable :: area_charged(:)
    character(len=:), allocatable :: saved_signature
    character(len=512) :: message
    integer :: unit,stat,n,length,k,i,j
    integer(i64) :: bytes,checksum,expected,position
    real(dp), allocatable :: zero(:,:)
    open(newunit=unit,file=path,status='old',access='stream',form='unformatted',action='read',iostat=stat,iomsg=message)
    if (stat /= 0) then
      error = 'Cannot open restart '//path//': '//trim(message)
      return
    end if
    do
      inquire(unit=unit,size=bytes)
      if (bytes < 64) exit
      call file_checksum(unit,bytes-8,checksum,stat)
      if (stat /= 0) exit
      read(unit,pos=bytes-7,iostat=stat) expected
      if (stat /= 0) exit
      if (checksum /= expected) exit
      read(unit,pos=1,iostat=stat) marker,length
      if (stat /= 0) exit
      if (marker == 'PEM3DCK0003') then
        error = 'Checkpoint v3 has no particle orientations; rerun from the initial input to record orientations.'
        exit
      end if
      if (marker /= magic .or. length /= len(signature)) exit
      allocate(character(len=length) :: saved_signature)
      read(unit,iostat=stat) saved_signature,step,n,c%n,state
      if (stat /= 0) exit
      if (saved_signature /= signature) then
        error = 'Restart physics/deposition settings differ from the checkpoint.'
        exit
      end if
      if (n < 1 .or. n > max_particles .or. step < 0 .or. c%n < 0) exit
      if (int(c%n,i64) > int(n,i64)*(n+1)/2) exit
      allocate(zero(3,n),source=0.0_dp)
      call initialize_particles(p,1.0_dp,1.0_dp,zero,zero,zero)
      allocate(c%row(n+1),c%item(c%n))
      read(unit,iostat=stat) p%id,p%image,p%radius,p%mass,p%inertia,p%position,p%velocity,p%omega, &
        p%orientation,p%force,p%torque,c%row
      if (stat /= 0) exit
      do k=1,c%n
        call read_contact(unit,c%item(k),stat)
        if (stat /= 0) exit
      end do
      if (stat /= 0) exit
      if (present(floor_charge)) then
        allocate(p%charge(n),p%donors(n),p%acceptors(n),area_charged(c%n))
        read(unit,iostat=stat) charge_marker,floor_charge,p%charge,p%donors,p%acceptors,area_charged
        if (stat /= 0) exit
        if (charge_marker /= charge_magic) exit
        if (.not. ieee_is_finite(floor_charge) .or. any(.not. ieee_is_finite(p%charge)) .or. &
            any(.not. (p%donors >= 0)) .or. any(.not. (p%acceptors >= 0)) .or. &
            any(.not. (area_charged >= 0))) exit
        if (c%n > 0) c%item(:c%n)%area_charged = area_charged
      end if
      inquire(unit=unit,pos=position)
      if (position /= bytes-7) exit
      if (any(p%id /= [(i,i=1,n)]) .or. any(p%radius <= 0) .or. any(p%mass <= 0) .or. any(p%inertia <= 0)) exit
      if (any(.not. ieee_is_finite(p%position)) .or. any(.not. ieee_is_finite(p%velocity)) .or. &
          any(.not. ieee_is_finite(p%omega)) .or. any(.not. ieee_is_finite(p%force)) .or. &
          any(.not. ieee_is_finite(p%torque)) .or. any(.not. ieee_is_finite(p%radius)) .or. &
          any(.not. ieee_is_finite(p%mass)) .or. any(.not. ieee_is_finite(p%inertia))) exit
      if (c%row(1) /= 1 .or. c%row(n+1) /= c%n+1) exit
      if (any(c%row(2:) < c%row(:n))) exit
      do i=1,n
        if (.not. valid_orientation(p%orientation(:,i))) then
          error = 'Invalid particle orientation in checkpoint.'
          exit
        end if
        do k=c%row(i),c%row(i+1)-1
          j = c%item(k)%j
          if (c%item(k)%i /= i .or. j < 0 .or. j > n .or. (j /= 0 .and. j <= i)) then
            error = 'Invalid contact indices in checkpoint.'
            exit
          end if
        end do
      end do
      close(unit)
      return
    end do
    close(unit)
    if (.not. allocated(error)) error = 'Invalid, incompatible or corrupt checkpoint: '//path
  end subroutine

  subroutine write_contact(unit,c,stat)
    integer, intent(in) :: unit
    type(contact_t), intent(in) :: c
    integer, intent(out) :: stat
    integer :: n
    n = 0
    if (allocated(c%micro)) n = size(c%micro,2)
    write(unit,iostat=stat) c%i,c%j,c%shift,c%key,c%normal,c%overlap,c%arm_i,c%arm_j,c%tangent,c%stiffness, &
      c%micro_span,c%micro_radius,c%rolling,c%mr,c%fn,c%ft,c%previous_normal,c%previous_arm_i,c%previous_arm_j,n
    if (stat == 0 .and. n > 0) write(unit,iostat=stat) c%micro
  end subroutine

  subroutine read_contact(unit,c,stat)
    integer, intent(in) :: unit
    type(contact_t), intent(out) :: c
    integer, intent(out) :: stat
    integer :: n
    read(unit,iostat=stat) c%i,c%j,c%shift,c%key,c%normal,c%overlap,c%arm_i,c%arm_j,c%tangent,c%stiffness, &
      c%micro_span,c%micro_radius,c%rolling,c%mr,c%fn,c%ft,c%previous_normal,c%previous_arm_i,c%previous_arm_j,n
    if (stat /= 0) return
    if (n /= 0 .and. n /= mdr_spring_count) then
      stat = 1
      return
    end if
    if (n > 0) then
      allocate(c%micro(3,n))
      read(unit,iostat=stat) c%micro
    end if
  end subroutine

  subroutine file_checksum(unit,bytes,checksum,stat)
    integer, intent(in) :: unit
    integer(i64), intent(in) :: bytes
    integer(i64), intent(out) :: checksum
    integer, intent(out) :: stat
    integer(int8) :: buffer(8192)
    integer(i64) :: position,a,b
    integer :: count,k
    a = 1
    b = 0
    position = 1
    stat = 0
    do while (position <= bytes)
      count = int(min(int(size(buffer),i64),bytes-position+1))
      read(unit,pos=position,iostat=stat) buffer(:count)
      if (stat /= 0) return
      do k=1,count
        a = modulo(a+iand(int(buffer(k),i64),255_i64),65521_i64)
        b = modulo(b+a,65521_i64)
      end do
      position = position+count
    end do
    checksum = b*65536+a
  end subroutine

  subroutine write_snapshot(prefix,step,dt,p,error)
    character(len=*), intent(in) :: prefix
    integer(i64), intent(in) :: step
    real(dp), intent(in) :: dt
    type(particles_t), intent(in) :: p
    character(len=:), allocatable, intent(out) :: error
    character(len=20) :: suffix
    character(len=512) :: message
    integer :: unit,stat,close_stat
    if (allocated(p%charge)) then
      if (size(p%charge) /= size(p%id)) then
        error = 'Cannot write snapshot: tribocharging state does not match the particle count.'
        return
      end if
    end if
    write(suffix,'(i12.12)') step
    open(newunit=unit,file=prefix//trim(suffix)//'.bin',status='replace',access='stream',form='unformatted', &
      action='write',iostat=stat,iomsg=message)
    if (stat /= 0) then
      error = 'Cannot open snapshot: '//trim(message)
      return
    end if
    ! Version 3 appends the particle charge; it is written only with [tribocharging].
    if (allocated(p%charge)) then
      write(unit,iostat=stat,iomsg=message) 'PEM3DSNP0003',int(z'01020304',int32),int(size(p%id),int32), &
        step,step*dt,int(p%id,int32),p%radius,p%position,p%velocity,p%omega,p%orientation,p%charge
    else
      write(unit,iostat=stat,iomsg=message) 'PEM3DSNP0002',int(z'01020304',int32),int(size(p%id),int32), &
        step,step*dt,int(p%id,int32),p%radius,p%position,p%velocity,p%omega,p%orientation
    end if
    close(unit,iostat=close_stat)
    if (stat /= 0 .or. close_stat /= 0) error = 'Cannot write snapshot: '//trim(message)
  end subroutine
end module grain_checkpoint
