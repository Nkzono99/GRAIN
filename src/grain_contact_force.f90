! SPDX-License-Identifier: MIT
! Copyright (c) 2026 Shota Takahashi
! Copyright (c) 2026 PEM3D contributors
! Linearization, restitution damping and Coulomb limiting adapted from
! Shota Takahashi's 2D DEM code, src/dem_valid.f90, actf_sub,
! revision edbcad278d2593354ed45b390ce7808231b01697 (MIT; see LICENSES/MIT-Takahashi.txt and NOTICE).
! Hertz, 3D vector history, effective moduli and common-point torques are new.
module grain_contact_force
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use grain_kinds, only: dp
  use grain_vectors, only: cross
  use grain_particles, only: particles_t
  use grain_domain, only: domain_t
  use grain_contact_types, only: contact_t, contacts_t, current_geometry_as_previous
  use grain_contacts, only: rebuild_contacts
  use grain_clump_contacts, only: share_clump_adhesion
  use grain_contact_law, only: contact_model_t, contact_coefficients, evaluate_contact
  use grain_electrostatics, only: add_coulomb_forces, coulomb_cutoff
  use grain_parallel, only: worker_count
  use grain_mpi, only: mpi_rank, mpi_size, gather_mpi_reals
  use grain_contact_exchange, only: contact_exchange_layout, discard_remote_springs
  use grain_wheel, only: wheel_lever, wheel_surface_velocity, wheel_wall_radius
  implicit none
  private
  public :: contact_model_t, contact_coefficients, update_forces, evaluate_contact

contains
  ! The Verlet corrector can reuse the predictor's geometry after changing
  ! only velocities. In that case the previous normal and arms are those of
  ! the same geometry, as they would be after rebuilding the contact list.
  subroutine update_forces(particles, domain, model, contacts, dt, error, history_velocity, history_omega, reuse_geometry)
    type(particles_t), intent(inout) :: particles
    type(domain_t), intent(in) :: domain
    type(contact_model_t), intent(in) :: model
    type(contacts_t), intent(inout) :: contacts
    real(dp), intent(in) :: dt
    character(len=:), allocatable, intent(out) :: error
    real(dp), intent(in), optional :: history_velocity(:, :), history_omega(:, :)
    logical, intent(in), optional :: reuse_geometry
    real(dp) :: lever(3), reference, force(3), moment(3), young, wall_young, work, wheel_work
    integer :: i, j, k, workers
    logical :: reuse, distributed, invalid
    integer :: body_workers

    body_workers = worker_count(size(particles%id), 2048)
    !$omp parallel do default(none) num_threads(body_workers) if(body_workers > 1) schedule(static) &
    !$omp& shared(particles, domain)
    do i = 1, size(particles%id)
      particles%force(:, i) = particles%mass(i) * domain%gravity
      particles%torque(:, i) = 0.0_dp
    end do
    !$omp end parallel do
    contacts%wheel_force = 0
    contacts%wheel_torque = 0
    contacts%wheel_contacts = 0
    if (model%normal == 'none') then
      contacts%n = 0
      contacts%history_distributed = .false.
      if (allocated(contacts%row)) deallocate(contacts%row)
      if (allocated(contacts%item)) deallocate(contacts%item)
      return
    end if
    reuse = .false.
    if (present(reuse_geometry)) reuse = reuse_geometry
    if (.not. reuse) then
      young = model%young/(2*(1-model%poisson**2))
      wall_young = 1/((1-model%poisson**2)/model%young + (1-model%wall_poisson**2)/model%wall_young)
      work = 0
      if (model%adhesion%model == 'jkr') work = model%adhesion%work
      wheel_work = 0
      if (model%wheel_adhesion) wheel_work = work
      call rebuild_contacts(particles, domain, contacts, error, work, young, wall_young, &
        reuse_mdr_history=model%tangential == 'mdr', wheel_work=wheel_work)
      if (allocated(error)) return
      if (allocated(particles%owner) .and. model%adhesion%model == 'constant') &
        call share_clump_adhesion(particles, domain, contacts, model%adhesion%clump_merge_ratio)
    end if
    reference = model%reference_overlap_ratio * sum(particles%radius) / real(size(particles%id), dp)
    distributed = mpi_size > 1 .and. (model%tangential == 'mdr' .or. contacts%history_distributed)
    workers = 1
    if (distributed) then
      if (.not. contacts%history_distributed) call discard_remote_springs(contacts)
      contacts%history_distributed = .true.
      if (contacts%n > 0) call refresh_distributed()
    else
      workers = worker_count(contacts%n, 512)
    end if
    if (workers > 1) then
      ! Each evaluation writes only one contact history. Accumulate the force
      ! and torque below in contact order, where several contacts share a body.
      !$omp parallel do default(none) num_threads(workers) schedule(static) &
      !$omp& shared(contacts, particles, model, reuse, reference, dt, history_velocity, history_omega)
      do k = 1, contacts%n
        call refresh_contact(k)
      end do
      !$omp end parallel do
    end if
    do k = 1, contacts%n
      if (.not. distributed .and. workers == 1) call refresh_contact(k)
      i = contacts%item(k)%i
      j = contacts%item(k)%j
      force = contacts%item(k)%fn * contacts%item(k)%normal + contacts%item(k)%ft
      moment = cross(contacts%item(k)%normal, contacts%item(k)%ft)
      particles%force(:, i) = particles%force(:, i) + force
      particles%torque(:, i) = particles%torque(:, i) - contacts%item(k)%arm_i * moment + contacts%item(k)%mr
      if (j > 0) then
        particles%force(:, j) = particles%force(:, j) - force
        particles%torque(:, j) = particles%torque(:, j) - contacts%item(k)%arm_j * moment - contacts%item(k)%mr
      else if (j < 0) then
        ! All ranks have these contacts, already in reaction order.
        associate (contact => contacts%item(k))
          lever = wheel_lever(domain%wheel, domain%lengths, particles%position(:, i), &
                              contact%shift, contact%arm_i, contact%normal)
          contacts%wheel_force = contacts%wheel_force-force
          contacts%wheel_torque = contacts%wheel_torque-cross(lever, force)-contact%mr
          contacts%wheel_contacts = contacts%wheel_contacts+1
        end associate
      end if
    end do
    if (model%coulomb) then
      call add_coulomb_forces(particles, domain, coulomb_cutoff(model%coulomb_cutoff, particles), error)
      if (allocated(error)) return
    end if
    invalid = .false.
    !$omp parallel do default(none) num_threads(body_workers) if(body_workers > 1) schedule(static) &
    !$omp& shared(particles) reduction(.or.:invalid)
    do i = 1, size(particles%id)
      invalid = invalid .or. any(.not. ieee_is_finite(particles%force(:,i))) .or. &
        any(.not. ieee_is_finite(particles%torque(:,i)))
    end do
    !$omp end parallel do
    if (invalid) then
      error = 'Non-finite contact force; check material, dt and overlap.'
    end if
  contains
    subroutine refresh_distributed()
      integer, allocatable :: indices(:)
      integer :: offsets(0:mpi_size), start, count, local_workers, k, slot
      real(dp), allocatable :: local(:,:), collected(:,:)

      call contact_exchange_layout(contacts, 1, contacts%n, indices, offsets)
      start = offsets(mpi_rank)
      count = offsets(mpi_rank+1)-start
      allocate(local(8, count))
      local_workers = worker_count(count, 512)
      if (local_workers > 1) then
        !$omp parallel do default(none) num_threads(local_workers) schedule(static) &
        !$omp& shared(count, indices, start, contacts, local, particles, model, reuse, reference, dt, &
        !$omp& history_velocity, history_omega) private(k)
        do slot = 1, count
          k = indices(start+slot)
          call refresh_contact(k)
          call pack_result(contacts%item(k), local(:, slot))
        end do
        !$omp end parallel do
      else
        do slot = 1, count
          k = indices(start+slot)
          call refresh_contact(k)
          call pack_result(contacts%item(k), local(:, slot))
        end do
      end if
      call gather_mpi_reals(local, offsets, collected, root_only=.false.)
      do slot = 1, contacts%n
        k = indices(slot)
        associate (contact => contacts%item(k))
          contact%fn = collected(1, slot)
          contact%ft = collected(2:4, slot)
          contact%mr = collected(5:7, slot)
          contact%area = collected(8, slot)
          if (reuse) call current_geometry_as_previous(contact)
        end associate
      end do
    end subroutine refresh_distributed

    subroutine refresh_contact(k)
      integer, intent(in) :: k
      integer :: i, j
      real(dp) :: vi(3), vj(3), wi(3), wj(3), lever(3), surface(3)

      associate (contact => contacts%item(k))
        if (reuse) call current_geometry_as_previous(contact)
        i = contact%i
        j = contact%j
        vi = particles%velocity(:, i)
        wi = particles%omega(:, i)
        if (present(history_velocity)) vi = history_velocity(:, i)
        if (present(history_omega)) wi = history_omega(:, i)
        vj = 0.0_dp
        wj = 0.0_dp
        if (j > 0) then
          vj = particles%velocity(:, j)
          wj = particles%omega(:, j)
          if (present(history_velocity)) vj = history_velocity(:, j)
          if (present(history_omega)) wj = history_omega(:, j)
        else if (j < 0) then
          ! Wheel part: the wall moves with the wheel surface at the contact point.
          associate (wheel => domain%wheel)
            lever = wheel_lever(wheel, domain%lengths, particles%position(:, i), contact%shift, &
              contact%arm_i, contact%normal)
            surface = wheel_surface_velocity(wheel, lever, mid=.false.)
            vj = surface
            wj = [0.0_dp, wheel%spin, 0.0_dp]
            if (present(history_velocity)) then
              vj = wheel_surface_velocity(wheel, lever, mid=.true.)
              wj = [0.0_dp, wheel%spin_mid, 0.0_dp]
            end if
            call evaluate_contact(particles, model, contact, reference, dt, vi-vj, wi, wj, surface, &
              [0.0_dp, wheel%spin, 0.0_dp], wheel_wall_radius(wheel, j, contact%normal))
          end associate
          return
        end if
        call evaluate_contact(particles, model, contact, reference, dt, vi-vj, wi, wj)
      end associate
    end subroutine refresh_contact
  end subroutine update_forces

  pure subroutine pack_result(contact, values)
    type(contact_t), intent(in) :: contact
    real(dp), intent(out) :: values(8)

    values = [contact%fn, contact%ft, contact%mr, contact%area]
  end subroutine pack_result
end module grain_contact_force
