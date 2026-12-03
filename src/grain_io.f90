! SPDX-License-Identifier: MPL-2.0
module grain_io
  use grain_kinds, only: dp, i64
  use grain_particles, only: particles_t
  use grain_contacts, only: contacts_t
  implicit none
  private
  public :: write_particles_csv, write_contacts_csv, write_summary

contains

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
