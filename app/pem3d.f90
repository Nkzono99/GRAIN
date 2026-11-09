! SPDX-License-Identifier: MIT
program pem3d
  use, intrinsic :: iso_fortran_env, only: error_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use pem3d_kinds, only: dp, i64
  use pem3d_config, only: config_t, read_config
  use pem3d_particles, only: particles_t, initialize_particles
  use pem3d_integrator, only: step_gravity, step_dem
  use pem3d_domain, only: wrap_particles
  use pem3d_contacts, only: contacts_t
  use pem3d_contact_force, only: update_forces
  use pem3d_io, only: write_particles_csv, write_contacts_csv
  implicit none
  type(config_t) :: config
  type(particles_t) :: particles
  type(contacts_t) :: contacts
  character(len=:), allocatable :: filename, error
  integer :: arg_length
  integer(i64) :: step

  if (command_argument_count() /= 1) then
    write(error_unit, '(a)') 'Usage: pem3d CONFIG.toml'
    stop 1
  end if
  call get_command_argument(1, length=arg_length)
  allocate(character(len=arg_length) :: filename)
  call get_command_argument(1, filename)
  if (filename == '--help' .or. filename == '-h') then
    print '(a)', 'Usage: pem3d CONFIG.toml'
    print '(a)', 'Spherical DEM: Hertz/linear contact, friction, floor and x/y periodicity (SI units).'
    stop
  end if

  call read_config(filename, config, error)
  if (allocated(error)) call fail(error)
  call initialize_particles(particles, config%radius, config%density, &
    config%positions, config%velocities, config%angular_velocities)
  if (any(.not. ieee_is_finite(particles%mass)) .or. any(.not. ieee_is_finite(particles%inertia))) then
    call fail('Particle mass or inertia is not finite; check radius and density.')
  end if
  if (any(particles%mass <= tiny(1.0_dp)) .or. any(particles%inertia <= tiny(1.0_dp))) then
    call fail('Particle mass or inertia is too small; check radius and density.')
  end if
  call wrap_particles(particles, config%domain, error)
  if (allocated(error)) call fail(error)
  call update_forces(particles, config%domain, config%contact, contacts, 0.0_dp, error)
  if (allocated(error)) call fail(error)
  ! The loop's final increment must also fit when steps is the largest int32.
  do step = 1_i64, int(config%steps, i64)
    if (config%contact%normal == 'none') then
      call step_gravity(particles, config%domain%gravity, config%dt)
      call wrap_particles(particles, config%domain, error)
    else
      call step_dem(particles, config%domain, config%contact, contacts, config%dt, error)
    end if
    if (allocated(error)) call fail(error)
  end do
  if (any(.not. ieee_is_finite(particles%position)) .or. any(.not. ieee_is_finite(particles%velocity)) .or. &
    any(.not. ieee_is_finite(particles%omega))) then
    call fail('Non-finite final state; check input magnitudes and run duration.')
  end if
  call write_particles_csv(config%particles_file, particles, error)
  if (allocated(error)) call fail(error)
  if (len(config%contacts_file) > 0) then
    call write_contacts_csv(config%contacts_file, contacts, error)
    if (allocated(error)) call fail(error)
  end if
  print '(a,i0,a,es16.8e3,a)', 'Completed ', config%steps, ' steps; time = ', &
    real(config%steps, dp) * config%dt, ' s'
  print '(a,i0,2a)', 'Wrote ', size(particles%id), ' particles to ', config%particles_file

contains

  subroutine fail(message)
    character(len=*), intent(in) :: message
    write(error_unit, '(a)') 'PEM3D: '//message
    stop 1
  end subroutine fail
end program pem3d
