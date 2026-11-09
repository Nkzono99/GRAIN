! SPDX-License-Identifier: MIT
! Copyright (c) 2026 Shota Takahashi
! Copyright (c) 2026 PEM3D contributors
! Linearization, restitution damping and Coulomb limiting adapted from
! Shota Takahashi's 2D DEM code, src/dem_valid.f90, actf_sub,
! revision edbcad278d2593354ed45b390ce7808231b01697 (MIT; see LICENSE/NOTICE).
! Hertz, 3D vector history, effective moduli and common-point torques are new.
module pem3d_contact_force
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use pem3d_kinds, only: dp, pi
  use pem3d_vectors, only: norm, cross, transport_tangent, spin_tangent
  use pem3d_particles, only: particles_t
  use pem3d_domain, only: domain_t
  use pem3d_contacts, only: contact_t, contacts_t, rebuild_contacts
  implicit none
  private
  public :: contact_model_t, contact_coefficients, update_forces

  type :: contact_model_t
    character(len=8) :: normal = 'none'
    real(dp) :: young = 0.0_dp, poisson = 0.25_dp
    real(dp) :: wall_young = 0.0_dp, wall_poisson = 0.25_dp
    real(dp) :: restitution = 1.0_dp, friction = 0.0_dp
    real(dp) :: reference_overlap_ratio = 0.05_dp
    real(dp) :: tangential_damping_ratio = 1.0_dp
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

  subroutine update_forces(particles, domain, model, contacts, dt, error, history_velocity, history_omega)
    type(particles_t), intent(inout) :: particles
    type(domain_t), intent(in) :: domain
    type(contact_model_t), intent(in) :: model
    type(contacts_t), intent(inout) :: contacts
    real(dp), intent(in) :: dt
    character(len=:), allocatable, intent(out) :: error
    real(dp), intent(in), optional :: history_velocity(:, :), history_omega(:, :)
    real(dp) :: reference, vi(3), vj(3), wi(3), wj(3), force(3), moment(3)
    integer :: i, j, k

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
    call rebuild_contacts(particles, domain, contacts, error)
    if (allocated(error)) return
    reference = model%reference_overlap_ratio * sum(particles%radius) / real(size(particles%id), dp)
    do k = 1, contacts%n
      i = contacts%item(k)%i
      j = contacts%item(k)%j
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
      call evaluate_contact(particles, model, contacts%item(k), reference, dt, vi-vj, wi, wj)
      force = contacts%item(k)%fn * contacts%item(k)%normal + contacts%item(k)%ft
      moment = cross(contacts%item(k)%normal, contacts%item(k)%ft)
      particles%force(:, i) = particles%force(:, i) + force
      particles%torque(:, i) = particles%torque(:, i) - contacts%item(k)%arm_i * moment
      if (j > 0) then
        particles%force(:, j) = particles%force(:, j) - force
        particles%torque(:, j) = particles%torque(:, j) - contacts%item(k)%arm_j * moment
      end if
    end do
    if (any(.not. ieee_is_finite(particles%force)) .or. any(.not. ieee_is_finite(particles%torque))) then
      error = 'Non-finite contact force; check material, dt and overlap.'
    end if
  end subroutine update_forces

  subroutine evaluate_contact(particles, model, contact, reference, dt, velocity_mid, wi_mid, wj_mid)
    type(particles_t), intent(in) :: particles
    type(contact_model_t), intent(in) :: model
    type(contact_t), intent(inout) :: contact
    real(dp), intent(in) :: reference, dt, velocity_mid(3), wi_mid(3), wj_mid(3)
    real(dp) :: effective_radius, effective_mass, elastic, kt, cn, ct, vn, limit, magnitude
    real(dp) :: relative(3), vt(3), vt_mid(3), normal_mid(3), spin(3), angle
    real(dp) :: arm_i_mid, arm_j_mid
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
    call contact_coefficients(model, j == 0, effective_radius, effective_mass, contact%overlap, &
      reference, elastic, kt, cn, ct)
    contact%fn = max(0.0_dp, elastic - cn * vn)
    if (contact%fn <= 0.0_dp .or. model%friction <= 0.0_dp) then
      contact%tangent = 0.0_dp
      contact%ft = 0.0_dp
      return
    end if
    contact%tangent = transport_tangent(contact%tangent, contact%previous_normal, contact%normal)
    normal_mid = contact%previous_normal + contact%normal
    if (norm(normal_mid) > epsilon(1.0_dp)) then
      normal_mid = normal_mid / norm(normal_mid)
    else
      normal_mid = contact%normal
    end if
    ! Common rotation about the normal transports the spring, without adding
    ! a twisting resistance. A stationary wall's reference frame does not spin.
    if (j > 0) then
      angle = 0.5_dp * dt * dot_product(wi_mid+wj_mid, normal_mid)
      contact%tangent = spin_tangent(contact%tangent, contact%normal, angle)
    end if
    arm_i_mid = 0.5_dp * (contact%previous_arm_i + contact%arm_i)
    arm_j_mid = 0.5_dp * (contact%previous_arm_j + contact%arm_j)
    vt_mid = velocity_mid - dot_product(velocity_mid, normal_mid)*normal_mid &
      - cross(arm_i_mid*wi_mid + arm_j_mid*wj_mid, normal_mid)
    contact%tangent = contact%tangent + dt * transport_tangent(vt_mid, normal_mid, contact%normal)
    contact%ft = -kt * contact%tangent - ct * vt
    limit = model%friction * contact%fn
    magnitude = norm(contact%ft)
    if (magnitude > limit) then
      contact%ft = contact%ft * (limit/magnitude)
      contact%tangent = -(contact%ft + ct*vt) / kt
    end if
  end subroutine evaluate_contact
end module pem3d_contact_force
