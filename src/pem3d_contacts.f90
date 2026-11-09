! SPDX-License-Identifier: MIT
module pem3d_contacts
  use pem3d_kinds, only: dp, i64
  use pem3d_vectors, only: norm
  use pem3d_particles, only: particles_t
  use pem3d_domain, only: domain_t, minimum_image
  use pem3d_walls, only: plane_distance
  use pem3d_cells, only: cells_t, build_cells, neighbor_cells
  implicit none
  private
  public :: contact_t, contacts_t, rebuild_contacts

  type :: contact_t
    integer :: i = 0, j = 0             ! j=0: fixed floor; otherwise i<j
    integer :: shift(3) = 0            ! image translation applied to wrapped j
    integer(i64) :: key(3) = 0_i64     ! image relative to unwrapped pair IDs
    real(dp) :: normal(3) = 0.0_dp     ! j -> i (floor -> particle)
    real(dp) :: overlap = 0.0_dp, arm_i = 0.0_dp, arm_j = 0.0_dp
    real(dp) :: tangent(3) = 0.0_dp    ! elastic tangential displacement
    real(dp) :: fn = 0.0_dp, ft(3) = 0.0_dp
    real(dp) :: previous_normal(3) = 0.0_dp
    real(dp) :: previous_arm_i = 0.0_dp, previous_arm_j = 0.0_dp
  end type contact_t

  type :: contacts_t
    integer :: n = 0
    integer, allocatable :: row(:)      ! CSR: row(i):row(i+1)-1 owns i's contacts
    type(contact_t), allocatable :: item(:)
  end type contacts_t
contains
  subroutine rebuild_contacts(particles, domain, contacts, error)
    type(particles_t), intent(in) :: particles
    type(domain_t), intent(in) :: domain
    type(contacts_t), intent(inout) :: contacts
    character(len=:), allocatable, intent(out) :: error
    type(cells_t) :: cells
    type(contacts_t) :: old
    type(contact_t) :: entry
    real(dp) :: separation(3), distance, radius_sum
    integer :: i, j, cell, nneighbors, neighbors(27), n, capacity

    call build_cells(particles, domain, cells, error)
    if (allocated(error)) return
    n = size(particles%id)
    old%n = contacts%n
    call move_alloc(contacts%item, old%item)
    call move_alloc(contacts%row, old%row)
    capacity = max(16, 2*old%n)
    allocate(contacts%item(capacity), contacts%row(n+1))
    contacts%n = 0
    do i = 1, n
      contacts%row(i) = contacts%n + 1
      call neighbor_cells(cells, domain, i, neighbors, nneighbors)
      do cell = 1, nneighbors
        j = cells%head(neighbors(cell))
        do while (j > 0)
          if (j > i) then
            entry = contact_t()
            call minimum_image(particles, domain, i, j, separation, entry%shift, entry%key)
            radius_sum = particles%radius(i) + particles%radius(j)
            distance = norm(separation)
            if (distance < radius_sum) then
              if (distance <= epsilon(1.0_dp) * radius_sum) then
                error = 'Coincident particle centers; contact normal is undefined.'
                return
              end if
              entry%i = i
              entry%j = j
              entry%normal = -separation / distance
              entry%overlap = radius_sum - distance
              ! Both torques act at one shared point: arms sum to separation.
              entry%arm_i = distance * particles%radius(i) / radius_sum
              entry%arm_j = distance - entry%arm_i
              call append_contact(contacts, old, entry)
            end if
          end if
          j = cells%next(j)
        end do
      end do
      if (domain%floor%enabled) then
        distance = plane_distance(domain%floor, particles%position(:, i))
        if (distance <= 0.0_dp) then
          error = 'Particle center is behind the floor; check positions or reduce dt.'
          return
        end if
        if (distance < particles%radius(i)) then
          entry = contact_t()
          entry%i = i
          entry%normal = domain%floor%normal
          entry%overlap = particles%radius(i) - distance
          entry%arm_i = distance
          call append_contact(contacts, old, entry)
        end if
      end if
    end do
    contacts%row(n+1) = contacts%n + 1
  end subroutine rebuild_contacts

  subroutine append_contact(contacts, old, entry)
    type(contacts_t), intent(inout) :: contacts
    type(contacts_t), intent(in) :: old
    type(contact_t), intent(inout) :: entry
    type(contact_t), allocatable :: grown(:)
    integer :: k

    entry%previous_normal = entry%normal
    entry%previous_arm_i = entry%arm_i
    entry%previous_arm_j = entry%arm_j
    if (allocated(old%row)) then
      do k = old%row(entry%i), old%row(entry%i+1)-1
        if (old%item(k)%j /= entry%j) cycle
        if (any(old%item(k)%key /= entry%key)) cycle
        entry%tangent = old%item(k)%tangent
        entry%previous_normal = old%item(k)%normal
        entry%previous_arm_i = old%item(k)%arm_i
        entry%previous_arm_j = old%item(k)%arm_j
        exit
      end do
    end if
    if (contacts%n == size(contacts%item)) then
      allocate(grown(2*size(contacts%item)))
      grown(:contacts%n) = contacts%item(:contacts%n)
      call move_alloc(grown, contacts%item)
    end if
    contacts%n = contacts%n + 1
    contacts%item(contacts%n) = entry
  end subroutine append_contact
end module pem3d_contacts
