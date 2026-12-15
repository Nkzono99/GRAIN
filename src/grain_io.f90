! SPDX-License-Identifier: MPL-2.0
module grain_io
  use, intrinsic :: iso_c_binding, only: c_int, c_char, c_null_char
  use grain_kinds, only: dp, i64
  use grain_particles, only: particles_t
  use grain_contact_types, only: contacts_t
  use grain_wheel, only: wheel_t, wheel_applied_slip, wheel_travel
  implicit none
  private
  public :: write_particles_csv, write_contacts_csv, write_summary
  public :: diagnostics_file_t, wheel_file_t, wheel_header

  character(len=*), parameter :: wheel_header = 'step,time_s,x_m,y_m,z_m,vx_m_s,vz_m_s,angle_rad,omega_rad_s,slip,' &
    //'fx_n,fy_n,fz_n,torque_x_n_m,torque_y_n_m,torque_z_n_m,fx_mean_n,fy_mean_n,fz_mean_n,' &
    //'torque_x_mean_n_m,torque_y_mean_n_m,torque_z_mean_n_m,contacts,rim_bottom_z_m,travel_m'

  type :: diagnostics_file_t
    private
    integer :: unit = 0
    logical :: rigid = .false.
  contains
    procedure :: open => open_diagnostics
    procedure :: append => append_diagnostics
    procedure :: flush => flush_diagnostics
    procedure :: close => close_diagnostics
  end type diagnostics_file_t

  ! Wheel time series ([output] wheel_file); resumes like the diagnostics.
  type :: wheel_file_t
    private
    integer :: unit = 0
  contains
    procedure :: open => open_wheel_file
    procedure :: append => append_wheel_row
    procedure :: flush => flush_wheel_file
    procedure :: close => close_wheel_file
  end type wheel_file_t

  interface
    function rename_file(old,new) bind(C,name='rename') result(stat)
      import c_char,c_int
      character(kind=c_char), intent(in) :: old(*),new(*)
      integer(c_int) :: stat
    end function
  end interface

contains

  ! keep_through is given when the run resumes from its own checkpoint in the same
  ! output directory: the existing rows up to that step stay and new rows follow them.
  ! Otherwise the file is replaced.
  subroutine open_diagnostics(file, path, rigid, error, keep_through)
    class(diagnostics_file_t), intent(inout) :: file
    character(len=*), intent(in) :: path
    logical, intent(in) :: rigid
    character(len=:), allocatable, intent(out) :: error
    integer(i64), intent(in), optional :: keep_through
    integer :: unit, stat
    logical :: exists
    character(len=512) :: message
    character(len=:), allocatable :: header
    character(len=*), parameter :: common_columns = 'step,time_s,n,kinetic_energy_j,max_overlap_ratio,force_ratio,'
    character(len=*), parameter :: motion_columns = &
      'box_x_m,box_y_m,box_z_m,box_vx_m_s,box_vy_m_s,box_vz_m_s,box_ax_m_s2,box_ay_m_s2,box_az_m_s2'
    character(len=*), parameter :: energy_columns = 'translational_kinetic_energy_j,rotational_kinetic_energy_j'

    if (len(path) == 0) return
    if (rigid) then
      header = common_columns//energy_columns//','//motion_columns//',adhesion_active'
    else
      header = common_columns//'adhesion_active,'//motion_columns//','//energy_columns
    end if
    exists = .false.
    if (present(keep_through)) inquire(file=path, exist=exists)
    if (exists) then
      call keep_rows(path, header, keep_through, error)
      if (allocated(error)) return
      open(newunit=unit, file=path, status='old', position='append', action='write', iostat=stat, iomsg=message)
    else
      open(newunit=unit, file=path, status='replace', action='write', iostat=stat, iomsg=message)
    end if
    if (stat /= 0) then
      error = 'Cannot open diagnostics: '//trim(message)
      return
    end if
    file%unit = unit
    file%rigid = rigid
    if (exists) return
    write(unit, '(a)', iostat=stat, iomsg=message) header
    if (stat /= 0) error = 'Cannot write diagnostics: '//trim(message)
  end subroutine open_diagnostics

  ! Keep the header and the leading complete rows up to step last; rows that a stopped
  ! run wrote after its checkpoint are dropped. The file is replaced by rename.
  subroutine keep_rows(path, header, last, error)
    character(len=*), intent(in) :: path, header
    integer(i64), intent(in) :: last
    character(len=:), allocatable, intent(out) :: error
    character(len=4096) :: line
    character(len=512) :: message
    integer :: source, target, stat, read_stat, close_stat, fields, k
    integer(i64) :: step

    open(newunit=source, file=path, status='old', action='read', iostat=stat, iomsg=message)
    if (stat /= 0) then
      error = 'Cannot read diagnostics '//path//': '//trim(message)
      return
    end if
    ! An empty file (stopped before its header was written) gets a new header.
    read(source, '(a)', iostat=read_stat) line
    if (read_stat == 0 .and. line /= header) then
      close(source)
      error = 'Cannot resume diagnostics '//path//': its columns differ from this run.'
      return
    end if
    fields = count([(header(k:k) == ',', k=1,len(header))])
    open(newunit=target, file=path//'.tmp', status='replace', action='write', iostat=stat, iomsg=message)
    if (stat /= 0) then
      close(source)
      error = 'Cannot open diagnostics '//path//'.tmp: '//trim(message)
      return
    end if
    write(target, '(a)', iostat=stat, iomsg=message) header
    do while (stat == 0 .and. read_stat == 0)
      read(source, '(a)', iostat=read_stat) line
      if (read_stat /= 0) exit
      ! A complete row has every field; the last row of a stopped run may be cut short.
      if (count([(line(k:k) == ',', k=1,len_trim(line))]) /= fields) exit
      read(line(:index(line, ',')-1), *, iostat=read_stat) step
      if (read_stat /= 0 .or. step > last) exit
      write(target, '(a)', iostat=stat, iomsg=message) trim(line)
    end do
    close(source)
    close(target, iostat=close_stat)
    if (stat /= 0 .or. close_stat /= 0) then
      error = 'Cannot write diagnostics '//path//'.tmp: '//trim(message)
      return
    end if
    if (rename_file(path//'.tmp'//c_null_char, path//c_null_char) /= 0) &
      error = 'Cannot replace diagnostics '//path
  end subroutine keep_rows

  subroutine append_diagnostics(file, step, time, n, kinetic, overlap, force_ratio, translation, rotation, &
      box_position, box_velocity, box_acceleration, adhesion_active, error)
    class(diagnostics_file_t), intent(in) :: file
    integer(i64), intent(in) :: step
    real(dp), intent(in) :: time, kinetic, overlap, force_ratio, translation, rotation
    real(dp), intent(in) :: box_position(3), box_velocity(3), box_acceleration(3)
    integer, intent(in) :: n
    logical, intent(in) :: adhesion_active
    character(len=:), allocatable, intent(out) :: error
    integer :: stat, adhesion
    character(len=512) :: message

    if (file%unit == 0) return
    adhesion = merge(1, 0, adhesion_active)
    if (file%rigid) then
      write(file%unit, '(i0,",",es25.16e3,",",i0,14(",",es25.16e3),",",i0)', iostat=stat, iomsg=message) &
        step, time, n, kinetic, overlap, force_ratio, translation, rotation, &
        box_position, box_velocity, box_acceleration, adhesion
    else
      write(file%unit, '(i0,",",es25.16e3,",",i0,3(",",es25.16e3),",",i0,11(",",es25.16e3))', iostat=stat, iomsg=message) &
        step, time, n, kinetic, overlap, force_ratio, adhesion, box_position, box_velocity, box_acceleration, translation, rotation
    end if
    if (stat /= 0) error = 'Cannot write diagnostics: '//trim(message)
  end subroutine append_diagnostics

  ! Pass the rows written so far to the system before a checkpoint, so that a run
  ! resuming from that checkpoint finds every row up to its step.
  subroutine flush_diagnostics(file, error)
    class(diagnostics_file_t), intent(in) :: file
    character(len=:), allocatable, intent(out) :: error
    integer :: stat
    character(len=512) :: message

    if (file%unit == 0) return
    flush(file%unit, iostat=stat, iomsg=message)
    if (stat /= 0) error = 'Cannot write diagnostics: '//trim(message)
  end subroutine flush_diagnostics

  subroutine close_diagnostics(file, error)
    class(diagnostics_file_t), intent(inout) :: file
    character(len=:), allocatable, intent(inout) :: error
    integer :: stat
    character(len=512) :: message

    if (file%unit == 0) return
    close(file%unit, iostat=stat, iomsg=message)
    file%unit = 0
    if (stat /= 0 .and. .not. allocated(error)) error = 'Cannot close diagnostics: '//trim(message)
  end subroutine close_diagnostics

  ! keep_through as for the diagnostics: keep the rows up to that step and append.
  subroutine open_wheel_file(file, path, error, keep_through)
    class(wheel_file_t), intent(inout) :: file
    character(len=*), intent(in) :: path
    character(len=:), allocatable, intent(out) :: error
    integer(i64), intent(in), optional :: keep_through
    integer :: unit, stat
    logical :: exists
    character(len=512) :: message

    if (len(path) == 0) return
    exists = .false.
    if (present(keep_through)) inquire(file=path, exist=exists)
    if (exists) then
      call keep_rows(path, wheel_header, keep_through, error)
      if (allocated(error)) return
      open(newunit=unit, file=path, status='old', position='append', action='write', iostat=stat, iomsg=message)
    else
      open(newunit=unit, file=path, status='replace', action='write', iostat=stat, iomsg=message)
    end if
    if (stat /= 0) then
      error = 'Cannot open wheel file: '//trim(message)
      return
    end if
    file%unit = unit
    if (exists) return
    write(unit, '(a)', iostat=stat, iomsg=message) wheel_header
    if (stat /= 0) error = 'Cannot write wheel file: '//trim(message)
  end subroutine open_wheel_file

  ! The mean columns average the reaction at the end of each step since the
  ! previous row; a row without such steps (the placement) repeats the current values.
  subroutine append_wheel_row(file, step, time, wheel, lengths, error)
    class(wheel_file_t), intent(in) :: file
    integer(i64), intent(in) :: step
    real(dp), intent(in) :: time, lengths(3)
    type(wheel_t), intent(in) :: wheel
    character(len=:), allocatable, intent(out) :: error
    real(dp) :: mean_force(3), mean_torque(3)
    integer :: stat
    character(len=512) :: message

    if (file%unit == 0) return
    mean_force = wheel%force
    mean_torque = wheel%torque
    if (wheel%samples > 0) then
      mean_force = wheel%force_sum/real(wheel%samples, dp)
      mean_torque = wheel%torque_sum/real(wheel%samples, dp)
    end if
    write(file%unit, '(i0,21(",",es25.16e3),",",i0,2(",",es25.16e3))', iostat=stat, iomsg=message) &
      step, time, wheel%center, wheel%velocity(1), wheel%velocity(3), wheel%angle, wheel%spin, &
      wheel_applied_slip(wheel), wheel%force, wheel%torque, mean_force, mean_torque, wheel%contacts, &
      wheel%center(3)-wheel%radius, wheel_travel(wheel, lengths)
    if (stat /= 0) error = 'Cannot write wheel file: '//trim(message)
  end subroutine append_wheel_row

  subroutine flush_wheel_file(file, error)
    class(wheel_file_t), intent(in) :: file
    character(len=:), allocatable, intent(out) :: error
    integer :: stat
    character(len=512) :: message

    if (file%unit == 0) return
    flush(file%unit, iostat=stat, iomsg=message)
    if (stat /= 0) error = 'Cannot write wheel file: '//trim(message)
  end subroutine flush_wheel_file

  subroutine close_wheel_file(file, error)
    class(wheel_file_t), intent(inout) :: file
    character(len=:), allocatable, intent(inout) :: error
    integer :: stat
    character(len=512) :: message

    if (file%unit == 0) return
    close(file%unit, iostat=stat, iomsg=message)
    file%unit = 0
    if (stat /= 0 .and. .not. allocated(error)) error = 'Cannot close wheel file: '//trim(message)
  end subroutine close_wheel_file

  subroutine write_summary(filename,status,step,dt,n,ncontacts,kinetic,overlap,force_ratio,error, &
      translation,rotation,kinetic_scope,particle_charge,floor_charge,wheel,lengths)
    character(len=*), intent(in) :: filename,status
    integer(i64), intent(in) :: step
    integer, intent(in) :: n,ncontacts
    real(dp), intent(in) :: dt,kinetic,overlap,force_ratio
    character(len=:), allocatable, intent(out) :: error
    real(dp), intent(in), optional :: translation,rotation
    character(len=*), intent(in), optional :: kinetic_scope
    real(dp), intent(in), optional :: particle_charge,floor_charge
    type(wheel_t), intent(in), optional :: wheel
    real(dp), intent(in), optional :: lengths(3)
    integer :: unit,stat,close_stat
    character(len=512) :: message
    open(newunit=unit,file=filename,status='replace',action='write',iostat=stat,iomsg=message)
    if (stat /= 0) then
      error = 'Cannot open summary '//filename//': '//trim(message)
      return
    end if
    write(unit,'(a,a,a,i0,a,es25.16e3,a,i0,a,i0,a,es25.16e3,a,es25.16e3,a,es25.16e3)', &
      advance='no',iostat=stat,iomsg=message) &
      '{"status":"',status,'","steps":',step,',"time_s":',step*dt,',"particles":',n, &
      ',"contacts":',ncontacts,',"kinetic_energy_j":',kinetic,',"max_overlap_ratio":',overlap, &
      ',"force_ratio":',force_ratio
    if (stat == 0 .and. present(translation)) &
      write(unit,'(a,es25.16e3)',advance='no',iostat=stat,iomsg=message) ',"translational_kinetic_energy_j":',translation
    if (stat == 0 .and. present(rotation)) &
      write(unit,'(a,es25.16e3)',advance='no',iostat=stat,iomsg=message) ',"rotational_kinetic_energy_j":',rotation
    if (stat == 0 .and. present(kinetic_scope)) &
      write(unit,'(3a)',advance='no',iostat=stat,iomsg=message) ',"kinetic_scope":"',trim(kinetic_scope),'"'
    if (stat == 0 .and. present(particle_charge)) &
      write(unit,'(a,es25.16e3)',advance='no',iostat=stat,iomsg=message) ',"particle_charge_c":',particle_charge
    if (stat == 0 .and. present(floor_charge)) &
      write(unit,'(a,es25.16e3)',advance='no',iostat=stat,iomsg=message) ',"floor_charge_c":',floor_charge
    if (stat == 0 .and. present(wheel) .and. present(lengths)) &
      write(unit,'(9(a,es25.16e3),a,i0,7(a,es25.16e3))',advance='no',iostat=stat,iomsg=message) &
        ',"wheel_x_m":',wheel%center(1),',"wheel_y_m":',wheel%center(2),',"wheel_z_m":',wheel%center(3), &
        ',"wheel_vx_m_s":',wheel%velocity(1),',"wheel_vz_m_s":',wheel%velocity(3), &
        ',"wheel_angle_rad":',wheel%angle,',"wheel_omega_rad_s":',wheel%spin, &
        ',"wheel_slip":',wheel_applied_slip(wheel),',"wheel_travel_m":',wheel_travel(wheel, lengths), &
        ',"wheel_contacts":',wheel%contacts, &
        ',"wheel_fx_n":',wheel%force(1),',"wheel_fy_n":',wheel%force(2),',"wheel_fz_n":',wheel%force(3), &
        ',"wheel_torque_x_n_m":',wheel%torque(1),',"wheel_torque_y_n_m":',wheel%torque(2), &
        ',"wheel_torque_z_n_m":',wheel%torque(3),',"wheel_rim_bottom_z_m":',wheel%center(3)-wheel%radius
    if (stat == 0) write(unit,'(a)',iostat=stat,iomsg=message) '}'
    close(unit,iostat=close_stat)
    if (stat /= 0 .or. close_stat /= 0) error = 'Cannot write summary '//filename//': '//trim(message)
  end subroutine

  subroutine write_particles_csv(filename, particles, error)
    character(len=*), intent(in) :: filename
    type(particles_t), intent(in) :: particles
    character(len=:), allocatable, intent(out) :: error
    integer :: unit, stat, close_stat, i
    character(len=512) :: message, close_message

    if (allocated(particles%charge)) then
      if (size(particles%charge) /= size(particles%id)) then
        error = 'Cannot write output '//filename//': tribocharging state does not match the particle count.'
        return
      end if
    end if
    open(newunit=unit, file=filename, status='replace', action='write', iostat=stat, iomsg=message)
    if (stat /= 0) then
      error = 'Cannot open output '//filename//': '//trim(message)
      return
    end if
    ! The charge columns appear only with [tribocharging]; other files are unchanged.
    if (allocated(particles%charge)) then
      write(unit, '(a)', iostat=stat, iomsg=message) &
        'id,x,y,z,r,vx,vy,vz,wx,wy,wz,qw,qx,qy,qz,charge_c,donor_sites,acceptor_sites'
    else
      write(unit, '(a)', iostat=stat, iomsg=message) 'id,x,y,z,r,vx,vy,vz,wx,wy,wz,qw,qx,qy,qz'
    end if
    do i = 1, size(particles%id)
      if (stat /= 0) exit
      if (allocated(particles%charge)) then
        write(unit, '(i0,17(",",es25.16e3))', iostat=stat, iomsg=message) &
          particles%id(i), particles%position(:, i), particles%radius(i), &
          particles%velocity(:, i), particles%omega(:, i), particles%orientation(:,i), &
          particles%charge(i), particles%donors(i), particles%acceptors(i)
      else
        write(unit, '(i0,14(",",es25.16e3))', iostat=stat, iomsg=message) &
          particles%id(i), particles%position(:, i), particles%radius(i), &
          particles%velocity(:, i), particles%omega(:, i), particles%orientation(:,i)
      end if
    end do
    close(unit, iostat=close_stat, iomsg=close_message)
    if (stat /= 0) then
      error = 'Cannot write output '//filename//': '//trim(message)
    else if (close_stat /= 0) then
      error = 'Cannot close output '//filename//': '//trim(close_message)
    end if
  end subroutine write_particles_csv

  subroutine write_contacts_csv(filename, contacts, error)
    character(len=*), intent(in) :: filename
    type(contacts_t), intent(in) :: contacts
    character(len=:), allocatable, intent(out) :: error
    integer :: unit, stat, close_stat, k
    character(len=512) :: message, close_message

    open(newunit=unit, file=filename, status='replace', action='write', iostat=stat, iomsg=message)
    if (stat /= 0) then
      error = 'Cannot open output '//filename//': '//trim(message)
      return
    end if
    write(unit, '(a)', iostat=stat, iomsg=message) 'i,j,sx,sy,sz,nx,ny,nz,overlap,fn,ftx,fty,ftz'
    do k = 1, contacts%n
      if (stat /= 0) exit
      write(unit, '(i0,4(",",i0),8(",",es25.16e3))', iostat=stat, iomsg=message) &
        contacts%item(k)%i, contacts%item(k)%j, contacts%item(k)%shift, contacts%item(k)%normal, &
        contacts%item(k)%overlap, contacts%item(k)%fn, contacts%item(k)%ft
    end do
    close(unit, iostat=close_stat, iomsg=close_message)
    if (stat /= 0) then
      error = 'Cannot write output '//filename//': '//trim(message)
    else if (close_stat /= 0) then
      error = 'Cannot close output '//filename//': '//trim(close_message)
    end if
  end subroutine write_contacts_csv
end module grain_io
