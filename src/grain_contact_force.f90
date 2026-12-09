! SPDX-License-Identifier: MIT
! Copyright (c) 2026 Shota Takahashi
! Copyright (c) 2026 PEM3D contributors
! Linearization, restitution damping and Coulomb limiting adapted from
! Shota Takahashi's 2D DEM code, src/dem_valid.f90, actf_sub,
! revision edbcad278d2593354ed45b390ce7808231b01697 (MIT; see LICENSES/MIT-Takahashi.txt and NOTICE).
! Hertz, 3D vector history, effective moduli and common-point torques are new.
module grain_contact_force
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use grain_kinds, only: dp, pi
  use grain_vectors, only: norm, cross, transport_tangent, spin_tangent
  use grain_particles, only: particles_t
  use grain_domain, only: domain_t
  use grain_contacts, only: contact_t, contacts_t, rebuild_contacts, share_clump_adhesion
  use grain_adhesion, only: adhesion_t, pull_off, jkr_radius, jkr_force
  use grain_microslip, only: microslip_force
  use grain_electrostatics, only: add_coulomb_forces, coulomb_cutoff
  use grain_parallel, only: worker_count
  implicit none
  private
  public :: contact_model_t, contact_coefficients, update_forces, evaluate_contact

  type :: contact_model_t
    character(len=8) :: normal = 'none'
    character(len=8) :: tangential = 'mindlin'
    real(dp) :: young = 0.0_dp, poisson = 0.25_dp
    real(dp) :: wall_young = 0.0_dp, wall_poisson = 0.25_dp
    real(dp) :: restitution = 1.0_dp, friction = 0.0_dp
    real(dp) :: reference_overlap_ratio = 0.05_dp
    real(dp) :: tangential_damping_ratio = 1.0_dp
    type(adhesion_t) :: adhesion
    character(len=8) :: rolling = 'none'
    real(dp) :: rolling_friction = 0.0_dp, rolling_damping = 0.3_dp
    ! Coulomb forces between charged particles ([tribocharging] coulomb_force).
    logical :: coulomb = .false.
    real(dp) :: coulomb_cutoff = 0.0_dp   ! 0: five times the largest radius
  end type contact_model_t
contains
  pure subroutine contact_coefficients(model, wall, radius, mass, overlap, reference, elastic, kt, cn, ct)
    type(contact_model_t), intent(in) :: model
    logical, intent(in) :: wall
    real(dp), intent(in) :: radius, mass, overlap, reference
    real(dp), intent(out) :: elastic, kt, cn, ct
    real(dp) :: effective_e, effective_g, young_j, poisson_j, gi, gj, kn, beta, e, alpha

    young_j = model%young
    poisson_j = model%poisson
    if (wall) then
      young_j = model%wall_young
      poisson_j = model%wall_poisson
    end if
    effective_e = 1.0_dp / ((1.0_dp-model%poisson**2)/model%young + (1.0_dp-poisson_j**2)/young_j)
    gi = model%young / (2.0_dp * (1.0_dp+model%poisson))
    gj = young_j / (2.0_dp * (1.0_dp+poisson_j))
    effective_g = 1.0_dp / ((2.0_dp-model%poisson)/gi + (2.0_dp-poisson_j)/gj)
    kn = (4.0_dp/3.0_dp) * effective_e * sqrt(radius * overlap)
    if (model%normal == 'linear') kn = (4.0_dp/3.0_dp) * effective_e * sqrt(radius * reference)
    elastic = kn * overlap
    kt = 8.0_dp * effective_g * sqrt(radius * overlap)
    e = model%restitution
    cn = 0.0_dp
    if (e < 1.0_dp) then
      if (model%normal == 'linear') then
        beta = -log(e) / sqrt(pi*pi + log(e)**2)
        cn = 2.0_dp * beta * sqrt(mass * kn)
      else
        ! Tsuji fit in effective-mass convention (Marshall 2009; sqrt(2)).
        alpha = sqrt(2.0_dp) * (1.2728_dp + e*(-4.2783_dp + e*(11.087_dp + &
          e*(-22.348_dp + e*(27.467_dp + e*(-18.022_dp + e*4.8218_dp))))))
        cn = max(0.0_dp, alpha) * sqrt(mass * kn)
      end if
    end if
    ct = model%tangential_damping_ratio * cn
  end subroutine contact_coefficients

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
    real(dp) :: reference, force(3), moment(3), young, wall_young, work
    integer :: i, j, k, workers
    logical :: reuse

    do i = 1, size(particles%id)
      particles%force(:, i) = particles%mass(i) * domain%gravity
    end do
    particles%torque = 0.0_dp
    if (model%normal == 'none') then
      contacts%n = 0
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
      call rebuild_contacts(particles, domain, contacts, error, work, young, wall_young)
      if (allocated(error)) return
      if (allocated(particles%owner) .and. model%adhesion%model == 'constant') &
        call share_clump_adhesion(particles, domain, contacts, model%adhesion%clump_merge_ratio)
    end if
    reference = model%reference_overlap_ratio * sum(particles%radius) / real(size(particles%id), dp)
    workers = worker_count(contacts%n, 512)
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
      if (workers == 1) call refresh_contact(k)
      i = contacts%item(k)%i
      j = contacts%item(k)%j
      force = contacts%item(k)%fn * contacts%item(k)%normal + contacts%item(k)%ft
      moment = cross(contacts%item(k)%normal, contacts%item(k)%ft)
      particles%force(:, i) = particles%force(:, i) + force
      particles%torque(:, i) = particles%torque(:, i) - contacts%item(k)%arm_i * moment + contacts%item(k)%mr
      if (j > 0) then
        particles%force(:, j) = particles%force(:, j) - force
        particles%torque(:, j) = particles%torque(:, j) - contacts%item(k)%arm_j * moment - contacts%item(k)%mr
      end if
    end do
    if (model%coulomb) then
      call add_coulomb_forces(particles, domain, coulomb_cutoff(model%coulomb_cutoff, particles), error)
      if (allocated(error)) return
    end if
    if (any(.not. ieee_is_finite(particles%force)) .or. any(.not. ieee_is_finite(particles%torque))) then
      error = 'Non-finite contact force; check material, dt and overlap.'
    end if
  contains
    subroutine refresh_contact(k)
      integer, intent(in) :: k
      integer :: i, j
      real(dp) :: vi(3), vj(3), wi(3), wj(3)

      associate (contact => contacts%item(k))
        if (reuse) then
          contact%previous_normal = contact%normal
          contact%previous_arm_i = contact%arm_i
          contact%previous_arm_j = contact%arm_j
        end if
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
        end if
        call evaluate_contact(particles, model, contact, reference, dt, vi-vj, wi, wj)
      end associate
    end subroutine refresh_contact
  end subroutine update_forces

  subroutine evaluate_contact(particles, model, contact, reference, dt, velocity_mid, wi_mid, wj_mid)
    type(particles_t), intent(in) :: particles
    type(contact_model_t), intent(in) :: model
    type(contact_t), intent(inout) :: contact
    real(dp), intent(in) :: reference, dt, velocity_mid(3), wi_mid(3), wj_mid(3)
    real(dp) :: effective_radius, effective_mass, elastic, kt, cn, ct, vn, limit, magnitude
    real(dp) :: relative(3), vt(3), vt_mid(3), normal_mid(3), spin(3), angle
    real(dp) :: arm_i_mid, arm_j_mid, a, young, fc, load, kn, kr, cr, inertia, relative_spin(3), spin_mid(3), history_scale
    integer :: i, j

    i = contact%i
    j = contact%j
    effective_radius = particles%radius(i)
    effective_mass = particles%mass(i)
    relative = particles%velocity(:, i)
    spin = contact%arm_i * particles%omega(:, i)
    if (j > 0) then
      effective_radius = 1.0_dp / (1.0_dp/particles%radius(i) + 1.0_dp/particles%radius(j))
      effective_mass = 1.0_dp / (1.0_dp/particles%mass(i) + 1.0_dp/particles%mass(j))
      relative = relative - particles%velocity(:, j)
      spin = spin + contact%arm_j * particles%omega(:, j)
    end if
    vn = dot_product(relative, contact%normal)
    vt = relative - vn * contact%normal - cross(spin, contact%normal)
    young = model%young/(2*(1-model%poisson**2))
    if (j == 0) young = 1/((1-model%poisson**2)/model%young + (1-model%wall_poisson**2)/model%wall_young)
    a = sqrt(effective_radius*max(0.0_dp, contact%overlap))
    if (model%adhesion%model == 'jkr') &
      a = jkr_radius(contact%overlap, effective_radius, young, model%adhesion%work)
    contact%area = pi*a*a
    call contact_coefficients(model, j == 0, effective_radius, effective_mass, a*a/effective_radius, &
      reference, elastic, kt, cn, ct)
    fc = pull_off(model%adhesion, effective_radius)*contact%adhesion_scale
    if (model%adhesion%model == 'jkr') then
      elastic = jkr_force(a, effective_radius, young, model%adhesion%work)
      contact%fn = elastic-cn*vn
    else
      elastic = elastic-fc
      contact%fn = max(-fc, elastic-cn*vn)
    end if
    load = contact%fn
    if (model%adhesion%model /= 'none') load = max(0.0_dp, elastic+2*fc)
    contact%tangent = transport_tangent(contact%tangent, contact%previous_normal, contact%normal)
    contact%rolling = transport_tangent(contact%rolling, contact%previous_normal, contact%normal)
    normal_mid = contact%previous_normal + contact%normal
    if (norm(normal_mid) > epsilon(1.0_dp)) then
      normal_mid = normal_mid / norm(normal_mid)
    else
      normal_mid = contact%normal
    end if
    ! Common rotation about the normal transports the spring, without adding
    ! a twisting resistance. A stationary wall's reference frame does not spin.
    angle = 0
    if (j > 0) then
      angle = 0.5_dp * dt * dot_product(wi_mid+wj_mid, normal_mid)
      contact%tangent = spin_tangent(contact%tangent, contact%normal, angle)
      contact%rolling = spin_tangent(contact%rolling, contact%normal, angle)
    end if
    arm_i_mid = 0.5_dp * (contact%previous_arm_i + contact%arm_i)
    arm_j_mid = 0.5_dp * (contact%previous_arm_j + contact%arm_j)
    vt_mid = velocity_mid - dot_product(velocity_mid, normal_mid)*normal_mid &
      - cross(arm_i_mid*wi_mid + arm_j_mid*wj_mid, normal_mid)
    ! Mindlin force history: newly formed contact area carries no old shear.
    ! On unloading, scale elastic force by a_new/a_old (Walton/Thornton).
    ! tangent stores the equivalent displacement F_elastic/(-k_t).
    history_scale = 1
    if (kt > 0 .and. contact%stiffness > 0) then
      if (kt > contact%stiffness) contact%tangent = contact%tangent*(contact%stiffness/kt)
      history_scale = (kt+contact%stiffness)/(2*kt)
    end if
    contact%tangent = contact%tangent + dt*history_scale*transport_tangent(vt_mid, normal_mid, contact%normal)
    contact%stiffness = kt
    contact%ft = -kt * contact%tangent - ct * vt
    limit = model%friction * load
    magnitude = norm(contact%ft)
    if (limit <= 0.0_dp .or. kt <= 0.0_dp) then
      contact%tangent = 0
      contact%ft = 0
    else if (magnitude > limit) then
      contact%ft = contact%ft * (limit/magnitude)
      contact%tangent = -(contact%ft + ct*vt) / kt
    end if
    if (model%tangential == 'mdr') then
      call microslip_force(contact,a,kt,ct,load,model%friction,effective_radius,young,effective_mass,vn,vt, &
        transport_tangent(vt_mid,normal_mid,contact%normal),angle,dt)
    end if

    contact%mr = 0
    limit = model%rolling_friction*load*effective_radius
    if (model%rolling == 'none' .or. limit <= 0.0_dp) then
      contact%rolling = 0
      return
    end if
    relative_spin = particles%omega(:,i)
    if (j > 0) relative_spin = relative_spin-particles%omega(:,j)
    relative_spin = relative_spin-dot_product(relative_spin,contact%normal)*contact%normal
    if (model%rolling == 'constant') then
      if (norm(relative_spin) > tiny(1.0_dp)) contact%mr = -limit*relative_spin/norm(relative_spin)
      return
    end if
    ! Ai et al. EPSD, 3D prefactor 2.25; f=0 (dashpot off at full mobilisation).
    kn = 2*young*a
    if (model%normal == 'linear') kn = (4.0_dp/3)*young*sqrt(effective_radius*reference)
    kr = 2.25_dp*kn*model%rolling_friction**2*effective_radius**2
    inertia = particles%inertia(i)+particles%mass(i)*contact%arm_i**2
    if (j > 0) inertia = 1/(1/inertia+1/(particles%inertia(j)+particles%mass(j)*contact%arm_j**2))
    cr = 2*model%rolling_damping*sqrt(inertia*kr)
    spin_mid = wi_mid-wj_mid
    spin_mid = spin_mid-dot_product(spin_mid,normal_mid)*normal_mid
    contact%rolling = contact%rolling-kr*dt*transport_tangent(spin_mid,normal_mid,contact%normal)
    magnitude = norm(contact%rolling)
    if (magnitude >= limit) then
      contact%rolling = contact%rolling*(limit/magnitude)
      contact%mr = contact%rolling
    else
      contact%mr = contact%rolling-cr*relative_spin
    end if
  end subroutine evaluate_contact
end module grain_contact_force
