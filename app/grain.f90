! SPDX-License-Identifier: MPL-2.0
program grain
  use, intrinsic :: iso_fortran_env, only: error_unit
  use grain_parallel, only: configure_threads
  use grain_mpi, only: mpi_rank, mpi_size, start_mpi, finish_mpi, abort_mpi
  use grain_config, only: config_t, read_config
  use grain_sphere_simulator, only: run_spheres
  use grain_clump_simulator, only: run_clumps
  implicit none

  type(config_t) :: config
  character(len=:), allocatable :: filename, error
  integer :: arg_length

  call start_mpi()
  if (command_argument_count() /= 1) then
    if (mpi_rank == 0) write(error_unit, '(a)') 'Usage: grain-sim CONFIG.toml'
    call abort_mpi()
  end if
  call get_command_argument(1, length=arg_length)
  allocate(character(len=arg_length) :: filename)
  call get_command_argument(1, filename)
  if (filename == '--help' .or. filename == '-h') then
    if (mpi_rank == 0) then
      print '(a)', 'Usage: grain-sim CONFIG.toml'
      print '(a)', 'Spherical DEM: contact, adhesion, rolling, deposition and periodicity (SI units).'
    end if
    call finish_mpi()
    stop
  end if

  call configure_threads()
  call read_config(filename, config, error)
  if (allocated(error)) call fail(error)
  if (len(config%shape_file) > 0 .or. size(config%shape_files) > 0) then
    if (mpi_size > 1) call fail('MPI runs currently require spherical particles.')
    call run_clumps(config, error)
  else
    call run_spheres(config, error)
  end if
  if (allocated(error)) call fail(error)
  call finish_mpi()

contains

  subroutine fail(message)
    character(len=*), intent(in) :: message

    write(error_unit, '(a)') 'GRAIN: '//message
    flush(error_unit)
    call abort_mpi()
  end subroutine fail
end program grain
