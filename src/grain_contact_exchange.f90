! SPDX-License-Identifier: MPL-2.0
module grain_contact_exchange
  use grain_kinds, only: dp
  use grain_contact_types, only: contacts_t, mdr_spring_count
  use grain_mpi, only: mpi_rank, mpi_size, gather_mpi_reals, contact_owner
  implicit none
  private
  public :: contact_exchange_layout, gather_checkpoint_history, discard_remote_springs

contains

  ! Lay out a range of the replicated list in owner-rank order. All ranks can
  ! build the same layout locally, without exchanging counts or contact indices.
  subroutine contact_exchange_layout(contacts, first, last, indices, offsets)
    type(contacts_t), intent(in) :: contacts
    integer, intent(in) :: first, last
    integer, allocatable, intent(out) :: indices(:)
    integer, intent(out) :: offsets(0:)
    integer :: next(0:mpi_size-1), k, rank

    next = 0
    do k = first, last
      rank = contact_owner(contacts%item(k)%i)
      next(rank) = next(rank)+1
    end do
    offsets(0) = 0
    do rank = 1, mpi_size
      offsets(rank) = offsets(rank-1)+next(rank-1)
    end do
    next = offsets(:mpi_size-1)
    allocate(indices(last-first+1))
    do k = first, last
      rank = contact_owner(contacts%item(k)%i)
      next(rank) = next(rank)+1
      indices(next(rank)) = k
    end do
  end subroutine contact_exchange_layout

  ! Only rank 0 writes checkpoints. Gather the owner-only histories in bounded
  ! batches and let rank 0 write the existing complete contact representation.
  subroutine gather_checkpoint_history(contacts)
    type(contacts_t), intent(inout) :: contacts
    integer, parameter :: batch_size = 1024, record_width = 10+3*mdr_spring_count
    real(dp), allocatable :: local(:,:), collected(:,:)
    integer, allocatable :: indices(:)
    integer :: offsets(0:mpi_size), first, last, k, slot, start

    if (.not. contacts%history_distributed) return
    do first = 1, contacts%n, batch_size
      last = min(contacts%n, first+batch_size-1)
      call contact_exchange_layout(contacts, first, last, indices, offsets)
      start = offsets(mpi_rank)
      allocate(local(record_width, offsets(mpi_rank+1)-start), source=0.0_dp)
      do slot = 1, size(local,2)
        k = indices(start+slot)
        associate (contact => contacts%item(k))
          local(1:9, slot) = [contact%tangent, contact%stiffness, contact%rolling, contact%micro_span, contact%micro_radius]
          if (allocated(contact%micro)) then
            local(10, slot) = 1.0_dp
            local(11:, slot) = reshape(contact%micro, [3*mdr_spring_count])
          end if
        end associate
      end do
      call gather_mpi_reals(local, offsets, collected, root_only=.true.)
      if (mpi_rank == 0) then
        ! Rank 0 already holds its own histories.
        do slot = offsets(1)+1, size(indices)
          k = indices(slot)
          associate (contact => contacts%item(k))
            contact%tangent = collected(1:3, slot)
            contact%stiffness = collected(4, slot)
            contact%rolling = collected(5:7, slot)
            contact%micro_span = collected(8, slot)
            contact%micro_radius = collected(9, slot)
            if (collected(10, slot) > 0.0_dp) then
              contact%micro = reshape(collected(11:, slot), [3, mdr_spring_count])
            end if
          end associate
        end do
      end if
      deallocate(local)
    end do
  end subroutine gather_checkpoint_history

  subroutine discard_remote_springs(contacts)
    type(contacts_t), intent(inout) :: contacts
    integer :: k

    do k = 1, contacts%n
      if (contact_owner(contacts%item(k)%i) == mpi_rank) cycle
      if (allocated(contacts%item(k)%micro)) deallocate(contacts%item(k)%micro)
    end do
  end subroutine discard_remote_springs
end module grain_contact_exchange
