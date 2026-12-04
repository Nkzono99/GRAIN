! SPDX-License-Identifier: MPL-2.0
module grain_io
  use grain_kinds, only: dp, i64
  use grain_particles, only: particles_t
  use grain_contact_types, only: contacts_t
  implicit none
  private
  public :: write_particles_csv, write_contacts_csv, write_summary
  public :: diagnostics_file_t

  type :: diagnostics_file_t
    private
    integer :: unit = 0
    logical :: rigid = .false.
  contains
    procedure :: open => open_diagnostics
    procedure :: append => append_diagnostics
    procedure :: close => close_diagnostics
  end type diagnostics_file_t

contains

  subroutine open_diagnostics(file, path, rigid, error)
    class(diagnostics_file_t), intent(inout) :: file
    character(len=*), intent(in) :: path
    logical, intent(in) :: rigid
    character(len=:), allocatable, intent(out) :: error
    integer :: unit, stat
    character(len=512) :: message
    character(len=*), parameter :: common_columns = 'step,time_s,n,kinetic_energy_j,max_overlap_ratio,force_ratio,'
    character(len=*), parameter :: motion_columns = &
      'box_x_m,box_y_m,box_z_m,box_vx_m_s,box_vy_m_s,box_vz_m_s,box_ax_m_s2,box_ay_m_s2,box_az_m_s2'
    character(len=*), parameter :: energy_columns = 'translational_kinetic_energy_j,rotational_kinetic_energy_j'

    if (len(path) == 0) return
    open(newunit=unit, file=path, status='replace', action='write', iostat=stat, iomsg=message)
    if (stat /= 0) then
      error = 'Cannot open diagnostics: '//trim(message)
      return
    end if
    file%unit = unit
    file%rigid = rigid
    if (rigid) then
      write(unit, '(a)', iostat=stat, iomsg=message) &
        common_columns//energy_columns//','//motion_columns//',adhesion_active'
    else
      write(unit, '(a)', iostat=stat, iomsg=message) &
        common_columns//'adhesion_active,'//motion_columns//','//energy_columns
    end if
    if (stat /= 0) error = 'Cannot write diagnostics: '//trim(message)
  end subroutine open_diagnostics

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

  subroutine write_summary(filename,status,step,dt,n,ncontacts,kinetic,overlap,force_ratio,error, &
      translation,rotation,kinetic_scope,particle_charge,floor_charge)
    character(len=*), intent(in) :: filename,status
    integer(i64), intent(in) :: step
    integer, intent(in) :: n,ncontacts
    real(dp), intent(in) :: dt,kinetic,overlap,force_ratio
    character(len=:), allocatable, intent(out) :: error
    real(dp), intent(in), optional :: translation,rotation
    character(len=*), intent(in), optional :: kinetic_scope
    real(dp), intent(in), optional :: particle_charge,floor_charge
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
