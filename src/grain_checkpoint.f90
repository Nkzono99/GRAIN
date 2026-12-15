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
  use grain_levelset, only: patches_t
  use grain_deposition, only: deposition_state_t
  use grain_mpi, only: mpi_rank
  use grain_wheel, only: wheel_t, wheel_parts
  implicit none
  private
  public :: write_checkpoint, write_distributed_checkpoint, read_checkpoint, write_snapshot
  public :: write_rigid_checkpoint, read_rigid_checkpoint, checkpoint_shape_identity
  public :: checkpoint_signature_length
  character(len=12), parameter :: magic = 'PEM3DCK0004'
  character(len=12), parameter :: rigid_magic = 'GRAINRCK0001'
  character(len=8), parameter :: charge_magic = 'TRIBO001'
  character(len=8), parameter :: wheel_magic = 'WHEEL001'
  interface
    function rename_file(old,new) bind(C,name='rename') result(stat)
      import c_char,c_int
      character(kind=c_char), intent(in) :: old(*),new(*)
      integer(c_int) :: stat
    end function
  end interface
contains
  ! A hint for selecting the pre-digest comparison on restart. The actual
  ! reader still checks the marker, length and every byte of the signature.
  integer function checkpoint_signature_length(path) result(length)
    character(len=*), intent(in) :: path
    character(len=len(magic)) :: marker
    integer :: unit, stat, n
    integer(i64) :: bytes, pos

    length = 0
    open(newunit=unit, file=path, status='old', action='read', access='stream', form='unformatted', iostat=stat)
    if (stat /= 0) return
    read(unit,iostat=stat) marker,n
    if (stat == 0) inquire(unit=unit,size=bytes,pos=pos,iostat=stat)
    close(unit)
    if (stat /= 0) return
    if (marker /= magic .and. marker /= rigid_magic) return
    if (n > 0 .and. n <= bytes-pos+1) length = n
  end function checkpoint_signature_length

  ! All ranks call this entry point. The file codec only sees the complete state on rank 0.
  subroutine write_distributed_checkpoint(path, signature, step, particles, contacts, state, error, floor_charge, &
      wheel, wheel_signature)
    character(len=*), intent(in) :: path, signature
    integer(i64), intent(in) :: step
    type(particles_t), intent(in) :: particles
    type(contacts_t), intent(inout) :: contacts
    type(deposition_state_t), intent(in) :: state
    character(len=:), allocatable, intent(out) :: error
    real(dp), intent(in), optional :: floor_charge
    type(wheel_t), intent(in), optional :: wheel
    character(len=*), intent(in), optional :: wheel_signature

    call gather_checkpoint_history(contacts)
    if (mpi_rank /= 0) return
    call write_checkpoint(path, signature, step, particles, contacts, state, error, floor_charge, wheel, wheel_signature)
    if (contacts%history_distributed) call discard_remote_springs(contacts)
  end subroutine write_distributed_checkpoint

  ! floor_charge is passed exactly when [tribocharging] is active; the charge
  ! block is then appended after the contacts. wheel and wheel_signature (the
  ! [wheel] settings) append the wheel block last. Files without them are unchanged.
  subroutine write_checkpoint(path,signature,step,p,c,state,error,floor_charge,wheel,wheel_signature)
    character(len=*), intent(in) :: path,signature
    integer(i64), intent(in) :: step
    type(particles_t), intent(in) :: p
    type(contacts_t), intent(in) :: c
    type(deposition_state_t), intent(in) :: state
    character(len=:), allocatable, intent(out) :: error
    real(dp), intent(in), optional :: floor_charge
    type(wheel_t), intent(in), optional :: wheel
    character(len=*), intent(in), optional :: wheel_signature
    integer :: unit,stat,n,k
    integer, allocatable :: row(:)
    character(len=512) :: message
    n = size(p%id)
    allocate(row(n+1),source=1)
    if (allocated(c%row)) row = c%row
    open(newunit=unit,file=path//'.tmp',status='replace',access='stream',form='unformatted', &
      action='readwrite',iostat=stat,iomsg=message)
    if (stat /= 0) then
      error = 'Cannot open checkpoint '//path//': '//trim(message)
      return
    end if
    message = ''
    write(unit,iostat=stat,iomsg=message) magic,len(signature),signature,step,n,c%n,state
    if (stat == 0) call write_particles(unit,p,stat)
    if (stat == 0) write(unit,iostat=stat,iomsg=message) row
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
    if (stat == 0 .and. present(wheel) .and. present(wheel_signature)) &
      call write_wheel_block(unit,wheel,wheel_signature,stat,message)
    call finish_checkpoint(unit,path,stat,message,error)
  end subroutine

  ! The wheel block closes a checkpoint: the [wheel] settings and the wheel state.
  subroutine write_wheel_block(unit,wheel,wheel_signature,stat,message)
    integer, intent(in) :: unit
    type(wheel_t), intent(in) :: wheel
    character(len=*), intent(in) :: wheel_signature
    integer, intent(out) :: stat
    character(len=*), intent(inout) :: message

    write(unit,iostat=stat,iomsg=message) wheel_magic,len(wheel_signature),wheel_signature, &
      wheel%step,wheel%turns,wheel%center,wheel%angle,wheel%velocity,wheel%spin,wheel%force,wheel%torque, &
      wheel%contacts,wheel%force_sum,wheel%torque_sum,wheel%samples
  end subroutine write_wheel_block

  ! Read an optional wheel block before the checksum. found: the file had one
  ! and it matches wheel_signature. A block without a configured wheel, or with
  ! other settings, sets error; a malformed block sets stat.
  subroutine read_wheel_block(unit,bytes,wheel,wheel_signature,found,stat,error)
    integer, intent(in) :: unit
    integer(i64), intent(in) :: bytes
    type(wheel_t), intent(inout), optional :: wheel
    character(len=*), intent(in), optional :: wheel_signature
    logical, intent(out) :: found
    integer, intent(out) :: stat
    character(len=:), allocatable, intent(inout) :: error
    character(len=len(wheel_magic)) :: wheel_marker
    character(len=:), allocatable :: saved_wheel
    integer(i64) :: position
    integer :: length

    found = .false.
    stat = 0
    inquire(unit=unit,pos=position)
    if (position >= bytes-7) return
    stat = 1
    read(unit,iostat=stat) wheel_marker
    if (stat /= 0) return
    stat = 1
    if (wheel_marker /= wheel_magic) return
    if (.not. present(wheel) .or. .not. present(wheel_signature)) then
      error = 'The checkpoint contains a wheel; continue it with the same [wheel] section.'
      return
    end if
    read(unit,iostat=stat) length
    if (stat /= 0) return
    stat = 1
    if (length < 0) return
    if (length /= len(wheel_signature)) then
      error = 'Restart [wheel] settings differ from the checkpoint.'
      return
    end if
    allocate(character(len=length) :: saved_wheel)
    read(unit,iostat=stat) saved_wheel,wheel%step,wheel%turns,wheel%center,wheel%angle,wheel%velocity, &
      wheel%spin,wheel%force,wheel%torque,wheel%contacts,wheel%force_sum,wheel%torque_sum,wheel%samples
    if (stat /= 0) return
    stat = 1
    if (saved_wheel /= wheel_signature) then
      error = 'Restart [wheel] settings differ from the checkpoint.'
      return
    end if
    if (wheel%step < 0 .or. wheel%samples < 0 .or. wheel%contacts < 0 .or. &
        any(.not. ieee_is_finite([wheel%center,wheel%angle,wheel%velocity,wheel%spin,wheel%force, &
        wheel%torque,wheel%force_sum,wheel%torque_sum]))) return
    stat = 0
    found = .true.
  end subroutine read_wheel_block

  ! With wheel (and its wheel_signature), a wheel block restores the wheel state
  ! and its contacts (j < 0); without one the wheel is new (wheel_found false).
  subroutine read_checkpoint(path,signature,max_particles,step,p,c,state,error,floor_charge, &
      wheel,wheel_signature,wheel_found)
    character(len=*), intent(in) :: path,signature
    integer, intent(in) :: max_particles
    integer(i64), intent(out) :: step
    type(particles_t), intent(out) :: p
    type(contacts_t), intent(out) :: c
    type(deposition_state_t), intent(out) :: state
    character(len=:), allocatable, intent(out) :: error
    real(dp), intent(out), optional :: floor_charge
    type(wheel_t), intent(inout), optional :: wheel
    character(len=*), intent(in), optional :: wheel_signature
    logical, intent(out), optional :: wheel_found
    character(len=12) :: marker
    character(len=len(charge_magic)) :: charge_marker
    real(dp), allocatable :: area_charged(:)
    character(len=:), allocatable :: saved_signature
    character(len=512) :: message
    integer :: unit,stat,n,length,k,i,j,lowest
    integer(i64) :: bytes,checksum,expected,position
    logical :: found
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
      call read_particles(unit,n,p,stat)
      if (stat /= 0) exit
      allocate(c%row(n+1),c%item(c%n))
      read(unit,iostat=stat) c%row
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
      call read_wheel_block(unit,bytes,wheel,wheel_signature,found,stat,error)
      if (stat /= 0) exit
      lowest = 0
      if (found) lowest = -wheel_parts(wheel)
      if (present(wheel_found)) wheel_found = found
      inquire(unit=unit,pos=position)
      if (position /= bytes-7) exit
      if (.not. valid_particle_data(p)) exit
      if (c%row(1) /= 1 .or. c%row(n+1) /= c%n+1) exit
      if (any(c%row(2:) < c%row(:n))) exit
      do i=1,n
        if (.not. valid_orientation(p%orientation(:,i))) then
          error = 'Invalid particle orientation in checkpoint.'
          exit
        end if
        do k=c%row(i),c%row(i+1)-1
          j = c%item(k)%j
          if (c%item(k)%i /= i .or. j < lowest .or. j > n .or. (j > 0 .and. j <= i)) then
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

  subroutine checkpoint_shape_identity(path,identity,error)
    character(len=*), intent(in) :: path
    integer(i64), intent(out) :: identity(2)
    character(len=:), allocatable, intent(out) :: error
    integer :: unit,stat

    open(newunit=unit,file=path,access='stream',form='unformatted',status='old',action='read',iostat=stat)
    if (stat == 0) then
      inquire(unit=unit,size=identity(1),iostat=stat)
      if (stat == 0) call file_checksum(unit,identity(1),identity(2),stat)
      close(unit)
    end if
    if (stat /= 0) error = 'Cannot read shape identity for checkpoint: '//path
  end subroutine checkpoint_shape_identity

  ! Rigid checkpoints share the particle and contact codecs with spheres.
  ! Their contact rows index beads for clumps and bodies for level-set patches.
  subroutine write_rigid_checkpoint(path,signature,step,p,momentum,state,shapes,rows,c,error,patches, &
      wheel,wheel_signature)
    character(len=*), intent(in) :: path,signature
    integer(i64), intent(in) :: step,shapes(:,:)
    type(particles_t), intent(in) :: p
    real(dp), intent(in) :: momentum(:,:)
    type(deposition_state_t), intent(in) :: state
    integer, intent(in) :: rows
    type(contacts_t), intent(in) :: c
    character(len=:), allocatable, intent(out) :: error
    type(patches_t), optional, intent(in) :: patches
    type(wheel_t), intent(in), optional :: wheel
    character(len=*), intent(in), optional :: wheel_signature
    integer :: unit,stat,n
    character(len=512) :: message

    open(newunit=unit,file=path//'.tmp',status='replace',access='stream',form='unformatted', &
      action='readwrite',iostat=stat,iomsg=message)
    if (stat /= 0) then
      error = 'Cannot open checkpoint '//path//': '//trim(message)
      return
    end if
    message = ''
    write(unit,iostat=stat,iomsg=message) rigid_magic,len(signature),signature,step, &
      size(p%id),merge(2,1,present(patches)),state,shapes
    if (stat == 0) call write_particles(unit,p,stat)
    if (stat == 0) write(unit,iostat=stat) momentum
    if (stat == 0) then
      if (present(patches)) then
        n = patches%n
        call write_rigid_contacts(unit,rows,n,patches%row,patches%item,stat)
        if (stat == 0) write(unit,iostat=stat) patches%max_overlap,patches%late,patches%off_grid,patches%max_offset
        if (stat == 0 .and. n > 0) write(unit,iostat=stat) patches%point(:,:n),patches%lever_j(:,:n), &
          patches%anchor(:,:n),patches%offset(:n)
      else
        call write_rigid_contacts(unit,rows,c%n,c%row,c%item,stat)
      end if
    end if
    if (stat == 0 .and. present(wheel) .and. present(wheel_signature)) &
      call write_wheel_block(unit,wheel,wheel_signature,stat,message)
    call finish_checkpoint(unit,path,stat,message,error)
  end subroutine write_rigid_checkpoint

  ! wheel, wheel_signature and wheel_found as for read_checkpoint (beads or patches with j < 0).
  subroutine read_rigid_checkpoint(path,signature,members,step,p,momentum,state,shapes,c,error,patches, &
      wheel,wheel_signature,wheel_found)
    character(len=*), intent(in) :: path,signature
    integer, intent(in) :: members(:)
    integer(i64), intent(in) :: shapes(:,:)
    integer(i64), intent(out) :: step
    type(particles_t), intent(out) :: p
    real(dp), allocatable, intent(out) :: momentum(:,:)
    type(deposition_state_t), intent(out) :: state
    type(contacts_t), intent(out) :: c
    character(len=:), allocatable, intent(out) :: error
    type(patches_t), optional, intent(out) :: patches
    type(wheel_t), intent(inout), optional :: wheel
    character(len=*), intent(in), optional :: wheel_signature
    logical, intent(out), optional :: wheel_found
    character(len=len(signature)) :: saved_signature
    character(len=12) :: marker
    integer(i64) :: saved_shapes(size(shapes,1),size(shapes,2)), bytes, checksum, expected, position, rows
    integer :: unit,stat,length,n,kind,i,k,lowest
    logical :: found
    character(len=512) :: message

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
      if (marker /= rigid_magic .or. length /= len(signature)) exit
      read(unit,iostat=stat) saved_signature,step,n,kind,state,saved_shapes
      if (stat /= 0) exit
      if (saved_signature /= signature) then
        error = 'Restart physics/deposition settings differ from the checkpoint.'
        exit
      end if
      if (any(shapes /= saved_shapes)) then
        error = 'Restart shape contents differ from the checkpoint.'
        exit
      end if
      if (kind /= merge(2,1,present(patches))) exit
      if (n < 1 .or. n > size(members) .or. int(n,i64)*192 > bytes .or. step < 0) exit
      if (state%inserted < 0 .or. state%inserted > n .or. state%quiet < 0) exit
      if (.not. ieee_is_finite(state%next_release)) exit
      rows = sum(int(members(:n),i64))
      if (rows < 1 .or. rows >= huge(0) .or. rows*4 > bytes) exit

      call read_particles(unit,n,p,stat)
      if (stat /= 0) exit
      if (.not. valid_particle_data(p)) exit
      do i=1,n
        if (.not. valid_orientation(p%orientation(:,i))) exit
      end do
      if (i <= n) exit
      allocate(momentum(3,n))
      read(unit,iostat=stat) momentum
      if (stat /= 0) exit
      if (any(.not. ieee_is_finite(momentum))) exit

      ! Wheel parts are partners j < 0, checked against the block read next.
      lowest = 0
      if (present(wheel)) lowest = -wheel_parts(wheel)
      if (present(patches)) then
        call read_rigid_contacts(unit,int(rows),bytes,patches%n,patches%row,patches%item,stat,lowest)
        if (stat /= 0) exit
        read(unit,iostat=stat) patches%max_overlap,patches%late,patches%off_grid,patches%max_offset
        if (stat /= 0) exit
        k = patches%n
        allocate(patches%point(3,k),patches%lever_j(3,k),patches%anchor(3,k),patches%offset(k))
        if (k > 0) read(unit,iostat=stat) patches%point,patches%lever_j,patches%anchor,patches%offset
        if (stat /= 0) exit
        if (any(.not. ieee_is_finite(patches%point)) .or. any(.not. ieee_is_finite(patches%lever_j)) .or. &
            any(.not. ieee_is_finite(patches%anchor)) .or. any(.not. ieee_is_finite(patches%offset))) exit
      else
        call read_rigid_contacts(unit,int(rows),bytes,c%n,c%row,c%item,stat,lowest)
        if (stat /= 0) exit
      end if
      call read_wheel_block(unit,bytes,wheel,wheel_signature,found,stat,error)
      if (stat /= 0) exit
      if (.not. found) then
        if (present(patches)) then
          if (patches%n > 0) then
            if (any(patches%item(:patches%n)%j < 0)) exit
          end if
        else if (c%n > 0) then
          if (any(c%item(:c%n)%j < 0)) exit
        end if
      end if
      if (present(wheel_found)) wheel_found = found
      inquire(unit=unit,pos=position)
      if (position /= bytes-7) exit
      close(unit)
      return
    end do
    close(unit)
    if (.not. allocated(error)) error = 'Invalid, incompatible or corrupt rigid checkpoint: '//path
  end subroutine read_rigid_checkpoint

  subroutine write_rigid_contacts(unit,rows,n,row,item,stat)
    integer, intent(in) :: unit,rows,n
    integer, allocatable, intent(in) :: row(:)
    type(contact_t), allocatable, intent(in) :: item(:)
    integer, intent(out) :: stat
    integer :: k

    if (allocated(row)) then
      write(unit,iostat=stat) n,row
    else
      write(unit,iostat=stat) n,(1,k=1,rows+1)
    end if
    do k=1,n
      if (stat /= 0) return
      call write_contact(unit,item(k),stat)
      if (stat == 0) write(unit,iostat=stat) item(k)%adhesion_scale,item(k)%area
    end do
  end subroutine write_rigid_contacts

  ! lowest: the smallest partner index allowed (0: floor; -parts with a wheel).
  subroutine read_rigid_contacts(unit,rows,bytes,n,row,item,stat,lowest)
    integer, intent(in) :: unit,rows
    integer(i64), intent(in) :: bytes
    integer, intent(out) :: n,stat
    integer, allocatable, intent(out) :: row(:)
    type(contact_t), allocatable, intent(out) :: item(:)
    integer, intent(in), optional :: lowest
    integer :: i,j,k,smallest

    read(unit,iostat=stat) n
    if (stat /= 0) return
    ! A contact contains well over 128 bytes, even without an MDR array.
    if (n < 0 .or. n == huge(n) .or. int(n,i64)*128 > bytes) then
      stat = 1
      return
    end if
    smallest = 0
    if (present(lowest)) smallest = lowest
    allocate(row(rows+1),item(n))
    read(unit,iostat=stat) row
    if (stat /= 0) return
    if (row(1) /= 1 .or. row(rows+1) /= n+1 .or. any(row(2:) < row(:rows))) then
      stat = 1
      return
    end if
    do i=1,rows
      do k=row(i),row(i+1)-1
        call read_contact(unit,item(k),stat)
        if (stat /= 0) return
        read(unit,iostat=stat) item(k)%adhesion_scale,item(k)%area
        if (stat /= 0) return
        j = item(k)%j
        if (item(k)%i /= i .or. j < smallest .or. j > rows .or. (j > 0 .and. j <= i)) then
          stat = 1
          return
        end if
      end do
    end do
  end subroutine read_rigid_contacts

  subroutine write_particles(unit,p,stat)
    integer, intent(in) :: unit
    type(particles_t), intent(in) :: p
    integer, intent(out) :: stat

    write(unit,iostat=stat) p%id,p%image,p%radius,p%mass,p%inertia,p%position,p%velocity,p%omega, &
      p%orientation,p%force,p%torque
  end subroutine write_particles

  subroutine read_particles(unit,n,p,stat)
    integer, intent(in) :: unit,n
    type(particles_t), intent(out) :: p
    integer, intent(out) :: stat
    real(dp), allocatable :: zero(:,:)

    allocate(zero(3,n),source=0.0_dp)
    call initialize_particles(p,1.0_dp,1.0_dp,zero,zero,zero)
    read(unit,iostat=stat) p%id,p%image,p%radius,p%mass,p%inertia,p%position,p%velocity,p%omega, &
      p%orientation,p%force,p%torque
  end subroutine read_particles

  logical function valid_particle_data(p) result(valid)
    type(particles_t), intent(in) :: p
    integer :: i

    valid = all(p%id == [(i,i=1,size(p%id))]) .and. all(p%radius > 0) .and. all(p%mass > 0) .and. &
      all(p%inertia > 0) .and. all(ieee_is_finite(p%position)) .and. all(ieee_is_finite(p%velocity)) .and. &
      all(ieee_is_finite(p%omega)) .and. all(ieee_is_finite(p%force)) .and. all(ieee_is_finite(p%torque)) .and. &
      all(ieee_is_finite(p%radius)) .and. all(ieee_is_finite(p%mass)) .and. all(ieee_is_finite(p%inertia))
  end function valid_particle_data

  subroutine finish_checkpoint(unit,path,stat,message,error)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: path,message
    integer, intent(inout) :: stat
    character(len=:), allocatable, intent(out) :: error
    integer(i64) :: bytes,checksum
    integer :: close_stat

    if (stat == 0) then
      inquire(unit=unit,size=bytes,iostat=stat)
      if (stat == 0) call file_checksum(unit,bytes,checksum,stat)
      if (stat == 0) write(unit,pos=bytes+1,iostat=stat) checksum
    end if
    close(unit,iostat=close_stat)
    if (stat /= 0 .or. close_stat /= 0) then
      error = 'Cannot write checkpoint '//path
      if (len_trim(message) > 0) error = error//': '//trim(message)
      return
    end if
    stat = rename_file(path//'.tmp'//c_null_char,path//c_null_char)
    if (stat /= 0) error = 'Cannot atomically replace checkpoint '//path
  end subroutine finish_checkpoint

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
      ! Adler-32 is additive modulo 65521. Reduce once per block instead
      ! of twice per byte. With 8192 bytes even the bound for b is < 2**35.
      do k=1,count
        a = a+iand(int(buffer(k),i64),255_i64)
        b = b+a
      end do
      a = modulo(a,65521_i64)
      b = modulo(b,65521_i64)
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
