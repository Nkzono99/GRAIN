! SPDX-License-Identifier: MPL-2.0
module grain_mpi
#ifdef GRAIN_MPI
  use mpi_f08, only: MPI_COMM_WORLD, MPI_INTEGER, MPI_DOUBLE_PRECISION, MPI_THREAD_FUNNELED, MPI_SUCCESS, &
    MPI_Init_thread, MPI_Finalize, MPI_Abort, MPI_Comm_rank, MPI_Comm_size, MPI_Barrier, &
    MPI_Allgather, MPI_Allgatherv, MPI_Gatherv
#endif
  use, intrinsic :: iso_fortran_env, only: error_unit
  use grain_kinds, only: dp, i64
  implicit none
  private
  public :: mpi_rank, mpi_size, start_mpi, finish_mpi, abort_mpi, sync_mpi, mpi_rows, gather_mpi_pairs
  public :: gather_mpi_reals, contact_owner

  integer, protected :: mpi_rank = 0, mpi_size = 1

contains

  subroutine start_mpi()
#ifdef GRAIN_MPI
    integer :: provided, ierr

    call MPI_Init_thread(MPI_THREAD_FUNNELED, provided, ierr)
    if (ierr /= MPI_SUCCESS) error stop 'GRAIN: MPI_Init_thread failed.'
    call MPI_Comm_rank(MPI_COMM_WORLD, mpi_rank, ierr)
    call require_mpi(ierr, 'MPI_Comm_rank')
    call MPI_Comm_size(MPI_COMM_WORLD, mpi_size, ierr)
    call require_mpi(ierr, 'MPI_Comm_size')
    if (provided < MPI_THREAD_FUNNELED) then
      write(error_unit, '(a)') 'GRAIN: MPI_THREAD_FUNNELED is required.'
      call abort_mpi()
    end if
    if (launcher_size() > mpi_size) then
      write(error_unit, '(a)') 'GRAIN: the MPI communicator is smaller than the launcher task count.'
      call abort_mpi()
    end if
#else
    if (launcher_size() > 1) error stop 'GRAIN: multiple ranks require a grain-sim built with MPI=1.'
#endif
  end subroutine start_mpi

  subroutine finish_mpi()
#ifdef GRAIN_MPI
    integer :: ierr

    call MPI_Finalize(ierr)
    if (ierr /= MPI_SUCCESS) error stop 'GRAIN: MPI_Finalize failed.'
#endif
  end subroutine finish_mpi

  subroutine abort_mpi()
#ifdef GRAIN_MPI
    integer :: ierr

    if (mpi_size > 1) call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
    call finish_mpi()
#endif
    stop 1
  end subroutine abort_mpi

  subroutine sync_mpi()
#ifdef GRAIN_MPI
    integer :: ierr

    if (mpi_size == 1) return
    call MPI_Barrier(MPI_COMM_WORLD, ierr)
    call require_mpi(ierr, 'MPI_Barrier')
#endif
  end subroutine sync_mpi

  subroutine mpi_rows(n, first, last)
    integer, intent(in) :: n
    integer, intent(out) :: first, last

    first = 1 + int(int(n, i64)*mpi_rank/mpi_size)
    last = int(int(n, i64)*(mpi_rank+1)/mpi_size)
  end subroutine mpi_rows

  pure integer function contact_owner(i) result(rank)
    integer, intent(in) :: i
    ! Particle indices are append-only. An existing pair keeps its owner as new grains arrive.
    rank = modulo(i-1, mpi_size)
  end function contact_owner

  ! Each rank contributes (i,j) in its normal local traversal order. Rank order
  ! is row order, so no floating-point reduction or contact sort is involved.
  ! Return the first failing range before attempting the variable-size exchange.
  subroutine gather_mpi_pairs(local, status, pairs)
    integer, intent(in) :: local(:,:)
    integer, intent(inout) :: status
    integer, allocatable, intent(out) :: pairs(:,:)
#ifdef GRAIN_MPI
    integer :: info(2, mpi_size), counts(mpi_size), offsets(mpi_size), ierr, rank, width
    integer(i64) :: total

    width = size(local,1)
    call MPI_Allgather([size(local,2), status], 2, MPI_INTEGER, info, 2, MPI_INTEGER, MPI_COMM_WORLD, ierr)
    call require_mpi(ierr, 'MPI_Allgather(contact counts)')
    do rank = 1, mpi_size
      status = info(2, rank)
      if (status /= 0) return
    end do
    total = sum(int(info(1,:), i64))
    if (total*width > int(huge(0), i64)) then
      if (mpi_rank == 0) write(error_unit, '(a)') 'GRAIN: the contact list exceeds the MPI count range.'
      call abort_mpi()
    end if
    allocate(pairs(width, int(total)))
    if (total == 0) return
    counts = width*info(1,:)
    offsets(1) = 0
    do rank = 2, mpi_size
      offsets(rank) = offsets(rank-1)+counts(rank-1)
    end do
    call MPI_Allgatherv(local, size(local), MPI_INTEGER, pairs, counts, offsets, MPI_INTEGER, MPI_COMM_WORLD, ierr)
    call require_mpi(ierr, 'MPI_Allgatherv(contact pairs)')
#else
    if (status == 0) allocate(pairs, source=local)
#endif
  end subroutine gather_mpi_pairs

  subroutine gather_mpi_reals(local, offsets, values, root_only)
    real(dp), intent(in) :: local(:,:)
    integer, intent(in) :: offsets(0:)
    real(dp), allocatable, intent(out) :: values(:,:)
    logical, intent(in) :: root_only
#ifdef GRAIN_MPI
    integer :: width, total, rows, ierr, counts(mpi_size), displacements(mpi_size)

    width = size(local, 1)
    total = offsets(mpi_size)
    if (int(total, i64)*width > int(huge(0), i64)) then
      if (mpi_rank == 0) write(error_unit, '(a)') 'GRAIN: the contact exchange exceeds the MPI count range.'
      call abort_mpi()
    end if
    displacements = width*offsets(:mpi_size-1)
    counts = width*(offsets(1:mpi_size)-offsets(:mpi_size-1))
    rows = total
    if (root_only .and. mpi_rank /= 0) rows = 0
    allocate(values(width, rows))
    if (total == 0) return
    if (root_only) then
      call MPI_Gatherv(local, size(local), MPI_DOUBLE_PRECISION, values, counts, displacements, &
        MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
      call require_mpi(ierr, 'MPI_Gatherv(contact history)')
    else
      call MPI_Allgatherv(local, size(local), MPI_DOUBLE_PRECISION, values, counts, displacements, &
        MPI_DOUBLE_PRECISION, MPI_COMM_WORLD, ierr)
      call require_mpi(ierr, 'MPI_Allgatherv(contact forces)')
    end if
#else
    allocate(values, source=local)
#endif
  end subroutine gather_mpi_reals

#ifdef GRAIN_MPI
  subroutine require_mpi(ierr, operation)
    integer, intent(in) :: ierr
    character(len=*), intent(in) :: operation
    integer :: abort_error

    if (ierr == MPI_SUCCESS) return
    write(error_unit, '(3a,i0)') 'GRAIN: ', operation, ' failed with error ', ierr
    call MPI_Abort(MPI_COMM_WORLD, 1, abort_error)
    stop 1
  end subroutine require_mpi
#endif

  integer function launcher_size() result(tasks)
    ! Check the step size because an allocation can host several smaller steps.
    tasks = max(env_count('OMPI_COMM_WORLD_SIZE'), env_count('PMI_SIZE'), env_count('SLURM_STEP_NUM_TASKS'))
  end function launcher_size

  integer function env_count(name) result(count)
    character(len=*), intent(in) :: name
    character(len=32) :: value
    integer :: status

    count = 1
    call get_environment_variable(name, value, status=status)
    if (status /= 0 .or. len_trim(value) == 0) return
    read(value, *, iostat=status) count
    if (status /= 0) count = 1
  end function env_count
end module grain_mpi
