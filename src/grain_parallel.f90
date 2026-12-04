! SPDX-License-Identifier: MPL-2.0
module grain_parallel
!$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads
  implicit none
  private
  public :: configure_threads, worker_count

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
!$  if (work_items >= 2*items_per_worker) workers = min(omp_get_max_threads(), work_items/items_per_worker)
  end function worker_count
end module grain_parallel
