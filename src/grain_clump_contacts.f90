! SPDX-License-Identifier: MPL-2.0
module grain_clump_contacts
  use grain_kinds, only: dp
  use grain_particles, only: particles_t
  use grain_domain, only: domain_t
  use grain_contact_types, only: contacts_t
  implicit none
  private
  public :: share_clump_adhesion
contains
  ! Rigid clumps: proxy contacts of one body pair (or one body and a wall part) whose
  ! contact points lie closer than ratio x the smaller body radius are one physical
  ! contact, so each of the m linked proxy contacts carries 1/m of the pull-off force.
  ! Links are transitive (single linkage). Contacts of a body pair always have i in the
  ! lower body, and bead indices are contiguous per body, so each body's contacts form
  ! one contiguous block of the list.
  subroutine share_clump_adhesion(particles, domain, contacts, ratio)
    type(particles_t), intent(in) :: particles
    type(domain_t), intent(in) :: domain
    type(contacts_t), intent(inout) :: contacts
    real(dp), intent(in) :: ratio
    real(dp), allocatable :: point(:,:)
    integer, allocatable :: partner(:), label(:)
    real(dp) :: d(3), limit
    integer :: k, l, first, last, owner, axis
    logical :: changed

    if (contacts%n == 0) return
    contacts%item(:contacts%n)%adhesion_scale = 1.0_dp
    if (ratio <= 0 .or. .not. allocated(particles%owner) .or. .not. allocated(particles%owner_radius)) return
    allocate(point(3,contacts%n), partner(contacts%n), label(contacts%n))
    do k = 1, contacts%n
      point(:,k) = particles%position(:,contacts%item(k)%i) - contacts%item(k)%arm_i*contacts%item(k)%normal
      ! Walls keep their own index: the floor 0, wheel parts j < 0.
      partner(k) = contacts%item(k)%j
      if (contacts%item(k)%j > 0) partner(k) = particles%owner(contacts%item(k)%j)
      label(k) = k
    end do
    first = 1
    do while (first <= contacts%n)
      owner = particles%owner(contacts%item(first)%i)
      last = first
      do while (last < contacts%n)
        if (particles%owner(contacts%item(last+1)%i) /= owner) exit
        last = last+1
      end do
      changed = .true.
      do while (changed)
        changed = .false.
        do k = first, last
          do l = k+1, last
            if (partner(k) /= partner(l) .or. label(k) == label(l)) cycle
            limit = particles%owner_radius(owner)
            if (partner(k) > 0) limit = min(limit, particles%owner_radius(partner(k)))
            d = point(:,k)-point(:,l)
            do axis = 1, 3
              if (domain%periodic(axis) .and. domain%lengths(axis) > 0) &
                d(axis) = d(axis)-domain%lengths(axis)*anint(d(axis)/domain%lengths(axis))
            end do
            if (sum(d**2) < (ratio*limit)**2) then
              label(k) = min(label(k),label(l))
              label(l) = label(k)
              changed = .true.
            end if
          end do
        end do
      end do
      do k = first, last
        contacts%item(k)%adhesion_scale = 1.0_dp/real(count(label(first:last) == label(k)), dp)
      end do
      first = last+1
    end do
  end subroutine share_clump_adhesion
end module grain_clump_contacts
