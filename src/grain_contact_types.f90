! SPDX-License-Identifier: MPL-2.0
module grain_contact_types
  use grain_kinds, only: dp, i64
  implicit none
  private
  public :: contact_t, contacts_t, mdr_spring_count, current_geometry_as_previous
  integer, parameter :: mdr_spring_count = 128

  type :: contact_t
    integer :: i = 0, j = 0             ! j=0: fixed floor; otherwise i<j
    integer :: shift(3) = 0            ! image translation applied to wrapped j
    integer(i64) :: key(3) = 0_i64     ! image relative to unwrapped pair IDs
    real(dp) :: normal(3) = 0.0_dp     ! j -> i (floor -> particle)
    real(dp) :: overlap = 0.0_dp, arm_i = 0.0_dp, arm_j = 0.0_dp
    real(dp) :: tangent(3) = 0.0_dp    ! elastic tangential displacement
    real(dp) :: stiffness = 0.0_dp   ! previous k_t for force-history transport
    real(dp) :: micro_span = 0.0_dp, micro_radius = 0.0_dp
    real(dp), allocatable :: micro(:,:) ! MDR spring displacement, allocated only when selected
    real(dp) :: rolling(3) = 0.0_dp    ! elastic rolling moment (EPSD)
    real(dp) :: mr(3) = 0.0_dp         ! total rolling torque on i
    real(dp) :: fn = 0.0_dp, ft(3) = 0.0_dp
    real(dp) :: previous_normal(3) = 0.0_dp
    real(dp) :: previous_arm_i = 0.0_dp, previous_arm_j = 0.0_dp
    ! Share of the pull-off force; spheres keep 1, rigid-clump proxies may split it.
    real(dp) :: adhesion_scale = 1.0_dp
    ! Current contact area and the part of it already used for charge exchange.
    real(dp) :: area = 0.0_dp, area_charged = 0.0_dp
  end type contact_t

  ! Scratch data for contact search, never part of a checkpoint. A column
  ! stores partners j > i in (1:count,i), with (0,i) the count or -1 for
  ! a crowded row that must use the full stencil.
  type, public :: neighbor_list_t
    real(dp), allocatable :: position(:,:), radius(:)
    integer, allocatable :: owner(:), partner(:,:)
    real(dp) :: lengths(3), skin
    logical :: periodic(3), complete
  end type

  type :: contacts_t
    integer :: n = 0
    integer, allocatable :: row(:)      ! CSR: row(i):row(i+1)-1 owns i's contacts
    type(contact_t), allocatable :: item(:)
    logical :: history_distributed = .false.    ! MDR evaluation history lives on the contact's owner rank
    type(neighbor_list_t), allocatable :: neighbors
    ! Reaction from the most recent call to update_forces.
    real(dp) :: wheel_force(3) = 0, wheel_torque(3) = 0
    integer :: wheel_contacts = 0
  end type contacts_t
contains
  pure subroutine current_geometry_as_previous(contact)
    type(contact_t), intent(inout) :: contact

    contact%previous_normal = contact%normal
    contact%previous_arm_i = contact%arm_i
    contact%previous_arm_j = contact%arm_j
  end subroutine current_geometry_as_previous
end module grain_contact_types
