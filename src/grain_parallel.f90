! SPDX-License-Identifier: MPL-2.0
module grain_parallel
!$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads
  use grain_kinds, only: i64
  implicit none
  private
  public :: configure_threads, worker_count, partition_rows

contains

  ! A direct CLI run uses one CPU unless the caller asks for more threads.
  subroutine configure_threads()
    integer :: length

    call get_environment_variable('OMP_NUM_THREADS', length=length)
!$  if (length == 0) call omp_set_num_threads(1)
  end subroutine configure_threads

  integer function worker_count(work_items, items_per_worker) result(workers)
    integer, intent(in) :: work_items, items_per_worker

    workers = 1
    ! items_per_worker sets the threshold at which two workers pay off.
    ! Use a stable team across phases of a step. Resizing it on every
    ! change of contact count can repeatedly destroy and recreate threads.
!$  if (work_items >= 2*items_per_worker) workers = min(omp_get_max_threads(), work_items)
  end function worker_count

  ! Split a contiguous row range at approximately equal amounts of estimated
  ! work. Keep at least one row per block when the range is large enough.
  pure subroutine partition_rows(prefix, first, last, ends)
    integer(i64), intent(in) :: prefix(0:)
    integer, intent(in) :: first, last
    integer, intent(out) :: ends(0:)
    integer :: blocks, block, low, high, middle, n
    integer(i64) :: total, target

    blocks = ubound(ends, 1)
    n = last-first+1
    ends(0) = first-1
    ends(blocks) = last
    if (n <= blocks) then
      do block = 1, blocks-1
        ends(block) = first-1+int(int(n, i64)*block/blocks)
      end do
      return
    end if
    total = prefix(last)-prefix(first-1)
    do block = 1, blocks-1
      target = prefix(first-1)+(total/blocks)*block+modulo(total, int(blocks, i64))*block/blocks
      low = ends(block-1)+1
      high = last-(blocks-block)
      do while (low < high)
        middle = low+(high-low)/2
        if (prefix(middle) < target) then
          low = middle+1
        else
          high = middle
        end if
      end do
      ends(block) = low
    end do
  end subroutine partition_rows
end module grain_parallel
