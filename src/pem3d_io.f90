! SPDX-License-Identifier: MIT
module pem3d_io
  use pem3d_particles, only: particles_t
  use pem3d_contacts, only: contacts_t
  implicit none
  private
  public :: write_particles_csv, write_contacts_csv

contains

  subroutine write_particles_csv(filename, particles, error)
    character(len=*), intent(in) :: filename
    type(particles_t), intent(in) :: particles
    character(len=:), allocatable, intent(out) :: error
    integer :: unit, stat, close_stat, i
    character(len=512) :: message, close_message

    open(newunit=unit, file=filename, status='replace', action='write', iostat=stat, iomsg=message)
    if (stat /= 0) then
      error = 'Cannot open output '//filename//': '//trim(message)
      return
    end if
    write(unit, '(a)', iostat=stat, iomsg=message) 'id,x,y,z,r,vx,vy,vz,wx,wy,wz'
    do i = 1, size(particles%id)
      if (stat /= 0) exit
      write(unit, '(i0,10(",",es25.16e3))', iostat=stat, iomsg=message) &
        particles%id(i), particles%position(:, i), particles%radius(i), &
        particles%velocity(:, i), particles%omega(:, i)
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
end module pem3d_io
