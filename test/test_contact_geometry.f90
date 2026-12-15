! SPDX-License-Identifier: MPL-2.0
program test_contact_geometry
  use grain_kinds, only: dp, i64, pi
  use grain_particles, only: particles_t, initialize_particles, append_particle
  use grain_domain, only: domain_t, wrap_particles
  use grain_cells, only: cells_t, neighbor_cells
  use grain_contacts, only: contacts_t, rebuild_contacts, mdr_spring_count
  use grain_contact_force, only: contact_model_t, update_forces
  use grain_integrator, only: step_dem
  use grain_vectors, only: norm, cross, transport_tangent
  use test_support, only: check, close_to, no_error
  implicit none

  call cells_against_brute_force()
  call stencil_order()
  call neighbor_lists_against_stencil()
  call invalidate_neighbors()
  call forces_and_history()
  call mdr_history_rebuild()
  call corrector_geometry()
  call periodic_history()
  call periodic_energy()
  print '(a)', 'PASS: cells, CSR, forces/torques, history rotation/reset and V5 periodic continuity/energy'
contains
  function model(young, friction) result(value)
    real(dp), intent(in) :: young, friction
    type(contact_model_t) :: value
    value%normal = 'hertz'
    value%young = young
    value%wall_young = young
    value%friction = friction
  end function model

  subroutine cells_against_brute_force()
    integer, parameter :: n = 40
    type(particles_t) :: p
    type(domain_t) :: d
    type(contacts_t) :: contacts
    character(len=:), allocatable :: error
    real(dp) :: x(3,n), zero(3,n), separation(3), overlap
    integer :: i, j, axis, k, found, expected_count, trial

    d%lengths = [4.5_dp, 4.5_dp, 0.0_dp]
    d%periodic = [.true., .true., .false.]
    do i = 1, n
      x(:,i) = [4.5_dp*mod(13*i,97)/97, 4.5_dp*mod(37*i,101)/101, 5.0_dp*mod(23*i,103)/103]
    end do
    zero = 0
    call initialize_particles(p, 1.0_dp, 1.0_dp, x, zero, zero)
    p%radius = [(0.7_dp+0.1_dp*mod(i,4), i=1,n)]
    do trial = 1, 2
      if (trial == 2) p%position(3,n) = 1e12_dp
      call rebuild_contacts(p, d, contacts, error)
      call no_error(error)
      expected_count = 0
      do i = 1, n
        do k = contacts%row(i), contacts%row(i+1)-1
          call check(contacts%item(k)%i == i, 'CSR rows own the correct particle')
          call check(contacts%item(k)%j > i, 'one orientation per particle pair')
        end do
        do j = i+1, n
          separation = p%position(:,j)-p%position(:,i)
          do axis = 1, 2
            if (separation(axis) > d%lengths(axis)/2) separation(axis) = separation(axis)-d%lengths(axis)
            if (separation(axis) < -d%lengths(axis)/2) separation(axis) = separation(axis)+d%lengths(axis)
          end do
          overlap = p%radius(i)+p%radius(j)-norm(separation)
          found = 0
          do k = contacts%row(i), contacts%row(i+1)-1
            if (contacts%item(k)%j /= j) cycle
            found = found+1
            call close_to(contacts%item(k)%overlap, overlap, 1e-13_dp, 'cell geometry vs brute force')
          end do
          if (overlap > 0) then
            expected_count = expected_count+1
            call check(found == 1, 'two-cell periodic stencil neither misses nor duplicates a pair')
          else
            call check(found == 0, 'no non-contact pairs')
          end if
        end do
      end do
      call check(contacts%n == expected_count, 'complete contact set')
    end do
  end subroutine cells_against_brute_force

  subroutine neighbor_lists_against_stencil()
    ! Two y cells, a longer periodic x axis, nonperiodic z, same-owner
    ! exclusions and a dense group that must fall back to the full search.
    integer, parameter :: n = 84
    type(particles_t) :: p
    type(domain_t) :: d
    type(contacts_t) :: cached, full
    real(dp) :: x(3,n), zero(3,n)
    integer :: i, step
    character(len=:), allocatable :: error

    d%lengths = [12.0_dp, 4.9_dp, 0.0_dp]
    d%periodic = [.true., .true., .false.]
    do i = 1, n
      x(:,i) = [12*mod(13*i,97)/97.0_dp, 4.9_dp*mod(37*i,101)/101, 5.0_dp*mod(23*i,103)/103]
    end do
    do i = 1, 20
      x(:,i) = [0.04_dp*i, 0.01_dp*i, 0.0_dp]
    end do
    ! A pair becomes a contact without requiring a list rebuild.
    x(:,n-1) = [11.99_dp, 1.0_dp, 12.0_dp]
    x(:,n) = [2.06_dp, 1.0_dp, 12.0_dp]
    zero = 0
    call initialize_particles(p, 1.0_dp, 1.0_dp, x, zero, zero)
    p%owner = [((i+1)/2, i=1,n)]
    p%owner(n) = n
    p%radius(:n-2) = [(0.7_dp+0.1_dp*mod(i,4), i=1,n-2)]
    allocate(cached%neighbors)
    do step = 0, 12
      if (step > 0) then
        p%position(1,:) = p%position(1,:)+0.08_dp
        p%position(1,n) = p%position(1,n)-0.12_dp
        call wrap_particles(p, d, error)
        call no_error(error)
      end if
      call rebuild_contacts(p, d, cached, error)
      call no_error(error)
      call check(any(cached%neighbors%partner(0,:) < 0), 'crowded row uses full search')
      call check(cached%neighbors%partner(0,n-1) == 1, 'seam candidate in Verlet list')
      if (step == 1) call close_to(cached%neighbors%position(1,n-1), x(1,n-1), 0.0_dp, &
        'list survives seam crossing')
      if (step == 2) call close_to(cached%neighbors%position(1,n-1), p%position(1,n-1), 0.0_dp, &
        'list rebuilt after motion')
      call rebuild_contacts(p, d, full, error)
      call no_error(error)
      if (step == 1) call check(cached%row(n) == cached%row(n-1)+1, 'contact formed during reuse')
      call check(full%n == cached%n .and. all(full%row == cached%row), 'same CSR with bead lists')
      do i = 1, full%n
        call check(full%item(i)%j == cached%item(i)%j, 'same partner order with bead lists')
        call check(all(full%item(i)%key == cached%item(i)%key), 'same image keys with bead lists')
        call close_to(full%item(i)%overlap, cached%item(i)%overlap, 0.0_dp, 'same overlap with bead lists')
      end do
    end do
  end subroutine neighbor_lists_against_stencil

  subroutine invalidate_neighbors()
    ! No centre moves in this test. Sizes, rigid owners, periodic box and
    ! insertion can nevertheless change which pairs need to be searched.
    type(particles_t) :: p
    type(domain_t) :: d
    type(contacts_t) :: c
    real(dp) :: x(3,3), zero(3,3)
    character(len=:), allocatable :: error

    d%periodic(1) = .true.
    d%lengths(1) = 8
    zero = 0
    x = 0
    x(1,:) = [0.15_dp, 2.45_dp, 5.4_dp]
    call initialize_particles(p, 1.0_dp, 1.0_dp, x, zero, zero)
    allocate(c%neighbors)
    call rebuild_contacts(p, d, c, error)
    call no_error(error)
    call check(c%neighbors%complete .and. c%n == 0, 'sparse complete list')
    p%radius(2) = 1.5_dp
    call rebuild_contacts(p, d, c, error)
    call no_error(error)
    call check(c%n == 1, 'radius change')
    p%owner = [1,1,2]
    call rebuild_contacts(p, d, c, error)
    call no_error(error)
    call check(c%n == 0, 'same owner after grouping')
    p%owner(2) = 2
    call rebuild_contacts(p, d, c, error)
    call no_error(error)
    call check(c%n == 1, 'changed owner')
    d%lengths(1) = 7
    call rebuild_contacts(p, d, c, error)
    call no_error(error)
    call check(c%n == 2, 'shorter periodic box')
    deallocate(p%owner)
    call append_particle(p, 1.0_dp, 1.0_dp, [0.15_dp,1.85_dp,0.0_dp], zero(:,1))
    call rebuild_contacts(p, d, c, error)
    call no_error(error)
    call check(c%n == 3, 'appended sphere')
    call rebuild_contacts(p, d, c, error, work=0.01_dp, young=1e4_dp, wall_young=1e4_dp)
    call no_error(error)
    call check(.not. allocated(c%neighbors), 'JKR needs the extended stencil')
  end subroutine invalidate_neighbors

  subroutine mdr_history_rebuild()
    type(particles_t) :: p
    type(domain_t) :: d
    type(contacts_t) :: contacts
    character(len=:), allocatable :: error
    real(dp) :: x(3,4), zero(3,4)
    integer :: k

    x = 0
    x(1,:) = [0.0_dp, 1.9_dp, 5.0_dp, 6.9_dp]
    zero = 0
    call initialize_particles(p, 1.0_dp, 1.0_dp, x, zero, zero)
    call rebuild_contacts(p, d, contacts, error, reuse_mdr_history=.true.)
    call no_error(error)
    call check(contacts%n == 2, 'two contacts for MDR history transfer')
    do k = 1, 2
      allocate(contacts%item(k)%micro(3, mdr_spring_count), source=real(k, dp))
    end do

    ! A failure after finding the first contact must preserve the old arrays.
    p%position(:,4) = p%position(:,3)
    call rebuild_contacts(p, d, contacts, error, reuse_mdr_history=.true.)
    call check(allocated(error), 'coincident centers fail the rebuild')
    call check(contacts%n == 2, 'failed rebuild preserves both contacts')
    do k = 1, 2
      call check(allocated(contacts%item(k)%micro), 'failed rebuild preserves MDR spring storage')
      call check(all(contacts%item(k)%micro == real(k, dp)), 'failed rebuild preserves MDR spring values')
    end do

    p%position = x
    call rebuild_contacts(p, d, contacts, error, reuse_mdr_history=.true.)
    call no_error(error)
    call check(contacts%n == 2, 'successful rebuild retains both contacts')
    do k = 1, 2
      call check(allocated(contacts%item(k)%micro), 'persistent contact retains MDR spring storage')
      call check(all(contacts%item(k)%micro == real(k, dp)), 'persistent contact retains MDR spring values')
    end do
  end subroutine mdr_history_rebuild

  subroutine stencil_order()
    type(cells_t) :: cells
    type(domain_t) :: domain
    integer :: neighbors(27), n

    cells%count = [1, 2, 3]
    allocate(cells%index(3,1))
    cells%index(:,1) = [1, 2, 1]
    domain%periodic = .true.
    call neighbor_cells(cells, domain, 1, neighbors, n)
    call check(n == 6, 'periodic stencil visits each cell once')
    call check(all(neighbors(:6) == [5, 6, 1, 2, 3, 4]), 'periodic stencil keeps first-offset order')

    cells%index(:,1) = [1, 1, 3]
    domain%periodic(3) = .false.
    call neighbor_cells(cells, domain, 1, neighbors, n)
    call check(n == 4, 'nonperiodic axis stops at the boundary')
    call check(all(neighbors(:4) == [4, 3, 6, 5]), 'mixed stencil keeps first-offset order')
  end subroutine stencil_order

  subroutine forces_and_history()
    type(particles_t) :: p
    type(domain_t) :: d
    type(contact_model_t) :: law
    type(contacts_t) :: contacts
    character(len=:), allocatable :: error
    real(dp) :: x(3,2), zero(3,2), total_torque(3), rotated(3), spring(3), force

    x = 0
    x(1,2) = 1.9_dp
    zero = 0
    d%gravity = 0
    law = model(1e5_dp, 10.0_dp)
    call initialize_particles(p, 1.0_dp, 3/(4*pi), x, zero, zero)
    call update_forces(p, d, law, contacts, 0.0_dp, error)
    call no_error(error)
    call check(contacts%n == 1, 'one overlap')
    force = (4.0_dp/3) * (1e5_dp/(2*(1-0.25_dp**2))) * sqrt(0.5_dp) * 0.1_dp**1.5_dp
    call close_to(contacts%item(1)%fn, force, 1e-11_dp, 'two-material Hertz effective modulus')
    contacts%item(1)%tangent = [0.0_dp, 0.001_dp, 0.002_dp]
    call update_forces(p, d, law, contacts, 0.0_dp, error)
    call no_error(error)
    call close_to(norm(p%force(:,1)+p%force(:,2)), 0.0_dp, 1e-12_dp, 'Newton third law')
    total_torque = cross(p%position(:,1),p%force(:,1)) + cross(p%position(:,2),p%force(:,2)) &
      + p%torque(:,1) + p%torque(:,2)
    call close_to(norm(total_torque), 0.0_dp, 1e-12_dp, 'common-point torque conserves angular momentum')
    spring = contacts%item(1)%tangent
    p%position(:,2) = [0.0_dp, 1.9_dp, 0.0_dp]
    call update_forces(p, d, law, contacts, 0.0_dp, error)
    call no_error(error)
    call close_to(norm(contacts%item(1)%tangent-[-0.001_dp,0.0_dp,0.002_dp]), &
      0.0_dp, 1e-15_dp, '90-degree normal rotation transports the spring')
    call close_to(norm(contacts%item(1)%tangent), norm(spring), 1e-15_dp, 'rotation preserves spring energy')
    rotated = transport_tangent([0.0_dp,1.0_dp,2.0_dp], [1.0_dp,0.0_dp,0.0_dp], [-1.0_dp,0.0_dp,0.0_dp])
    call close_to(norm(rotated), sqrt(5.0_dp), 1e-15_dp, 'antiparallel transport is finite')
    p%omega(:,1) = contacts%item(1)%normal
    p%omega(:,2) = contacts%item(1)%normal
    call update_forces(p, d, law, contacts, 0.01_dp, error)
    call no_error(error)
    spring = [-0.001_dp*cos(0.01_dp)-0.002_dp*sin(0.01_dp), 0.0_dp, &
      0.002_dp*cos(0.01_dp)-0.001_dp*sin(0.01_dp)]
    call close_to(norm(contacts%item(1)%tangent-spring), 0.0_dp, 1e-15_dp, 'common spin rotates contact frame')
    call update_forces(p, d, law, contacts, 0.0_dp, error)
    call no_error(error)
    call close_to(norm(contacts%item(1)%tangent-spring), 0.0_dp, 1e-15_dp, 'force refresh does not advance history')
    law%friction = 0.01_dp
    call update_forces(p, d, law, contacts, 0.0_dp, error)
    call no_error(error)
    call close_to(norm(contacts%item(1)%ft), law%friction*contacts%item(1)%fn, 1e-12_dp, 'Coulomb cap')
    law%restitution = 0.5_dp
    p%velocity(:,1) = 1e4_dp*contacts%item(1)%normal
    call update_forces(p, d, law, contacts, 0.0_dp, error)
    call no_error(error)
    call close_to(contacts%item(1)%fn, 0.0_dp, 0.0_dp, 'separation cannot produce attraction')
    call close_to(norm(contacts%item(1)%tangent), 0.0_dp, 0.0_dp, 'unloaded spring is cleared')
  end subroutine forces_and_history

  subroutine corrector_geometry()
    type(particles_t) :: particles, rebuilt
    type(domain_t) :: domain
    type(contact_model_t) :: law
    type(contacts_t) :: contacts, rebuilt_contacts
    character(len=:), allocatable :: error
    real(dp) :: x(3,2), zero(3,2)

    x(:,1) = [0.0_dp, 0.0_dp, 0.97_dp]
    x(:,2) = [1.9_dp, 0.0_dp, 0.97_dp]
    zero = 0.0_dp
    domain%floor%enabled = .true.
    law = model(1e5_dp, 0.4_dp)
    law%restitution = 0.5_dp
    law%rolling = 'epsd'
    law%rolling_friction = 0.05_dp
    call initialize_particles(particles, 1.0_dp, 1.0_dp, x, zero, zero)
    call update_forces(particles, domain, law, contacts, 0.0_dp, error)
    call no_error(error)
    particles%position(2,2) = 0.02_dp
    particles%velocity(2,2) = 0.3_dp
    particles%omega(3,1) = 0.25_dp
    call update_forces(particles, domain, law, contacts, 0.01_dp, error)
    call no_error(error)
    call check(contacts%n == 3, 'corrector fixture has the pair and both floor contacts')
    particles%velocity(2,2) = 0.6_dp
    rebuilt = particles
    rebuilt_contacts = contacts

    call update_forces(particles, domain, law, contacts, 0.0_dp, error, reuse_geometry=.true.)
    call no_error(error)
    call update_forces(rebuilt, domain, law, rebuilt_contacts, 0.0_dp, error)
    call no_error(error)
    call check(all(abs(particles%force-rebuilt%force) <= 0), 'corrector refreshes the same forces as a rebuild')
    call check(all(abs(particles%torque-rebuilt%torque) <= 0), 'corrector refreshes the same torques as a rebuild')
    call close_to(norm(contacts%item(1)%tangent-rebuilt_contacts%item(1)%tangent), 0.0_dp, 0.0_dp, &
      'corrector transports tangential history as a rebuild would')
    call close_to(norm(contacts%item(1)%rolling-rebuilt_contacts%item(1)%rolling), 0.0_dp, 0.0_dp, &
      'corrector transports rolling history as a rebuild would')
  end subroutine corrector_geometry

  subroutine periodic_history()
    type(particles_t) :: p
    type(domain_t) :: d
    type(contact_model_t) :: law
    type(contacts_t) :: contacts
    character(len=:), allocatable :: error
    real(dp) :: x(3,2), zero(3,2), spring(3), before(3)
    integer(i64) :: key(3)

    x(:,1) = [4.9_dp, 0.0_dp, 0.0_dp]
    x(:,2) = [0.4_dp, 0.0_dp, 0.0_dp]
    zero = 0
    d%lengths = [5.0_dp, 0.0_dp, 0.0_dp]
    d%periodic(1) = .true.
    d%gravity = 0
    law = model(1e5_dp, 10.0_dp)
    call initialize_particles(p, 0.3_dp, 1.0_dp, x, zero, zero)
    call update_forces(p, d, law, contacts, 0.0_dp, error)
    call no_error(error)
    spring = [0.0_dp, 0.001_dp, 0.0_dp]
    contacts%item(1)%tangent = spring
    call update_forces(p, d, law, contacts, 0.0_dp, error)
    call no_error(error)
    before = contacts%item(1)%ft
    key = contacts%item(1)%key
    call check(contacts%item(1)%shift(1) == 1, 'initial seam image')
    p%position(1,:) = p%position(1,:) + 0.2_dp
    call wrap_particles(p, d, error)
    call no_error(error)
    call update_forces(p, d, law, contacts, 0.0_dp, error)
    call no_error(error)
    call check(contacts%n == 1, 'contact survives crossing')
    call check(contacts%item(1)%shift(1) == 0, 'local image changes on wrap')
    call check(all(contacts%item(1)%key == key), 'unwrapped contact key remains stable')
    call close_to(norm(contacts%item(1)%ft-before), 0.0_dp, 1e-10_dp, 'friction force is continuous across seam')
    ! One complete relative winding returns to the same wrapped geometry but
    ! is a different physical image; its history must start from zero.
    p%position(1,1) = p%position(1,1) + d%lengths(1)
    call wrap_particles(p, d, error)
    call no_error(error)
    call update_forces(p, d, law, contacts, 0.0_dp, error)
    call no_error(error)
    call close_to(norm(contacts%item(1)%tangent), 0.0_dp, 0.0_dp, 'new periodic image has no old history')
    contacts%item(1)%tangent = spring
    p%position(1,2) = 2.5_dp
    call update_forces(p, d, law, contacts, 0.0_dp, error)
    call no_error(error)
    call check(contacts%n == 0, 'separated contact is removed')
    p%position(1,2) = 0.6_dp
    call update_forces(p, d, law, contacts, 0.0_dp, error)
    call no_error(error)
    call close_to(norm(contacts%item(1)%tangent), 0.0_dp, 0.0_dp, 're-contact resets history')
    contacts%item(1)%tangent = spring
    law%normal = 'none'
    call update_forces(p, d, law, contacts, 0.0_dp, error)
    call no_error(error)
    law%normal = 'hertz'
    call update_forces(p, d, law, contacts, 0.0_dp, error)
    call no_error(error)
    call close_to(norm(contacts%item(1)%tangent), 0.0_dp, 0.0_dp, 'disabled contact does not resurrect history')
  end subroutine periodic_history

  subroutine periodic_energy()
    type(particles_t) :: p
    type(domain_t) :: d
    type(contact_model_t) :: law
    type(contacts_t) :: contacts
    character(len=:), allocatable :: error
    real(dp) :: x(3,2), v(3,2), w(3,2), k, energy0, energy, max_error
    integer :: step

    x = 0
    x(1,:) = [7.05_dp, 0.95_dp]
    v = 0
    v(1,:) = 10.0_dp
    w = 0
    d%lengths = [8.0_dp, 0.0_dp, 0.0_dp]
    d%periodic(1) = .true.
    d%gravity = 0
    law = model(0.01_dp, 0.0_dp)
    call initialize_particles(p, 1.0_dp, 3/(4*pi), x, v, w)
    call update_forces(p, d, law, contacts, 0.0_dp, error)
    call no_error(error)
    k = (4.0_dp/3)*law%young/(2*(1-law%poisson**2))*sqrt(0.5_dp)
    energy0 = 0.4_dp*k*contacts%item(1)%overlap**2.5_dp
    max_error = 0
    do step = 1, 3000
      call step_dem(p, d, law, contacts, 2e-4_dp, error)
      call no_error(error)
      call check(contacts%n == 1, 'contact remains loaded while crossing seam')
      energy = 0.5_dp*sum((p%velocity(1,:)-10.0_dp)**2) + 0.4_dp*k*contacts%item(1)%overlap**2.5_dp
      max_error = max(max_error, abs(energy/energy0-1))
    end do
    call check(p%image(1,1) > 0_i64, 'V5 actually crosses periodic boundary')
    call close_to(max_error, 0.0_dp, 2e-7_dp, 'V5 internal energy conservation')
    print '(a,es12.4)', 'V5 maximum relative internal-energy error: ', max_error
  end subroutine periodic_energy
end program test_contact_geometry
