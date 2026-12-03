! SPDX-License-Identifier: MPL-2.0
! Coulomb interaction of charged spheres within a cutoff (Zhang, Ozel &
! Hartzell 2024, Eqs. 8-9 without the long-range part): forces on the
! particle centres and the field at contact points. Charges are treated as
! point charges at the centres (uniformly charged spheres, no polarization).
module grain_electrostatics
  use grain_kinds, only: dp, pi
  use grain_particles, only: particles_t
  use grain_domain, only: domain_t, minimum_image
  use grain_cells, only: cells_t, build_cells, neighbor_cells
  implicit none
  private
  public :: coulomb_cutoff, add_coulomb_forces, build_field_cells, local_contact_field

  real(dp), parameter :: eps0 = 8.8541878128e-12_dp
  ! Default cutoff in units of the largest radius (the paper's choice).
  real(dp), parameter :: default_cutoff_radii = 5.0_dp

contains

  ! Resolved cutoff [m]: the configured value, or five times the largest radius.
  pure function coulomb_cutoff(configured, particles) result(cutoff)
    real(dp), intent(in) :: configured
    type(particles_t), intent(in) :: particles
    real(dp) :: cutoff
    cutoff = configured
    if (cutoff <= 0.0_dp) cutoff = default_cutoff_radii*maxval(particles%radius)
  end function coulomb_cutoff

  ! Cells wide enough that every particle within reach of a point at most
  ! reach - cutoff from a particle centre lies in the 27-cell stencil.
  subroutine build_field_cells(particles, domain, reach, cells, error)
    type(particles_t), intent(in) :: particles
    type(domain_t), intent(in) :: domain
    real(dp), intent(in) :: reach
    type(cells_t), intent(out) :: cells
    character(len=:), allocatable, intent(out) :: error
    integer :: axis
    do axis = 1, 3
      if (domain%periodic(axis) .and. domain%lengths(axis) < 2.0_dp*reach) then
        error = 'The Coulomb cutoff (plus one radius) must not exceed half of a periodic length.'
        return
      end if
    end do
    call build_cells(particles, domain, cells, error, max(0.0_dp, reach-2.0_dp*maxval(particles%radius)))
  end subroutine build_field_cells

  ! Pairwise Coulomb forces F = q_i q_j r / (4 pi eps0 |r|^3) for centre
  ! distances up to cutoff (minimum image in periodic directions).
  subroutine add_coulomb_forces(particles, domain, cutoff, error)
    type(particles_t), intent(inout) :: particles
    type(domain_t), intent(in) :: domain
    real(dp), intent(in) :: cutoff
    character(len=:), allocatable, intent(out) :: error
    type(cells_t) :: cells
    real(dp) :: separation(3), r2, force(3), k
    integer :: i, j, c, nneighbors, neighbors(27), shift(3)
    integer(kind(particles%image)) :: key(3)

    if (.not. allocated(particles%charge)) return
    if (all(particles%charge == 0.0_dp)) return
    call build_field_cells(particles, domain, cutoff, cells, error)
    if (allocated(error)) return
    k = 1.0_dp/(4.0_dp*pi*eps0)
    do i = 1, size(particles%id)
      if (particles%charge(i) == 0.0_dp) cycle
      call neighbor_cells(cells, domain, i, neighbors, nneighbors)
      do c = 1, nneighbors
        j = cells%head(neighbors(c))
        do while (j > 0)
          if (j > i .and. particles%charge(j) /= 0.0_dp) then
            call minimum_image(particles, domain, i, j, separation, shift, key)
            r2 = dot_product(separation, separation)
            if (r2 > 0.0_dp .and. r2 <= cutoff**2) then
              ! separation points from i to j: the force on i is along -separation.
              force = -k*particles%charge(i)*particles%charge(j)*separation/(r2*sqrt(r2))
              particles%force(:, i) = particles%force(:, i) + force
              particles%force(:, j) = particles%force(:, j) - force
            end if
          end if
          j = cells%next(j)
        end do
      end do
    end do
  end subroutine add_coulomb_forces

  ! Field at the contact point of i with j (j = 0: floor) along the contact
  ! normal (j -> i), E(x_ij).n_ij of Eq. 12: the two bodies in contact by the
  ! surface values Q/R^2 and every other charge within cutoff of the contact
  ! point as a point charge. cells must come from build_field_cells with
  ! reach = cutoff + max radius.
  function local_contact_field(particles, domain, cells, i, j, normal, arm_i, cutoff) result(field)
    type(particles_t), intent(in) :: particles
    type(domain_t), intent(in) :: domain
    type(cells_t), intent(in) :: cells
    integer, intent(in) :: i, j
    real(dp), intent(in) :: normal(3), arm_i, cutoff
    real(dp) :: field, point(3), d(3), r2
    integer :: c, m, nneighbors, neighbors(27), axis

    field = -particles%charge(i)/particles%radius(i)**2
    if (j > 0) field = field + particles%charge(j)/particles%radius(j)**2
    point = particles%position(:, i) - arm_i*normal
    call neighbor_cells(cells, domain, i, neighbors, nneighbors)
    do c = 1, nneighbors
      m = cells%head(neighbors(c))
      do while (m > 0)
        if (m /= i .and. m /= j .and. particles%charge(m) /= 0.0_dp) then
          d = point - particles%position(:, m)
          do axis = 1, 3
            if (domain%periodic(axis)) d(axis) = d(axis) - domain%lengths(axis)*anint(d(axis)/domain%lengths(axis))
          end do
          r2 = dot_product(d, d)
          if (r2 > 0.0_dp .and. r2 <= cutoff**2) &
            field = field + particles%charge(m)*dot_product(d, normal)/(r2*sqrt(r2))
        end if
        m = cells%next(m)
      end do
    end do
    field = field/(4.0_dp*pi*eps0)
  end function local_contact_field
end module grain_electrostatics
