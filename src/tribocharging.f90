! SPDX-License-Identifier: MPL-2.0
! Copy of src/tribocharging.f90 from https://github.com/Nkzono99/tribocharging-fortran (MPL-2.0).
! Edit it there and copy the file here; do not change this copy on its own.
! Independent, SI-unit contact charge-transfer kernels.
! A positive return value increases conventional charge on body i.
module tribocharging
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
  private
  integer, parameter, public :: dp = real64
  real(dp), parameter, public :: elementary_charge = 1.602176634e-19_dp
  real(dp), parameter, public :: eps0 = 8.8541878128e-12_dp
  real(dp), parameter :: pi = acos(-1.0_dp)

  type, public :: surface_reservoir
    real(dp) :: area = 0.0_dp    ! m^2, fixed physical surface area
    real(dp) :: donors = 0.0_dp  ! number of transferable electrons (mean-field)
  end type

  type, public :: charge_statistics
    real(dp) :: mean = 0.0_dp   ! C
    real(dp) :: sigma = 0.0_dp  ! C
    real(dp) :: lower = 0.0_dp  ! C
    real(dp) :: upper = 0.0_dp  ! C
  end type

  ! Reference-impact statistics for the PRX 2026 SSM moment-scaling kernel.
  type, public :: ssm_reference
    real(dp) :: impact_mean = 0.0_dp      ! C, net conventional charge on particle
    real(dp) :: impact_sigma = 0.0_dp     ! C
    real(dp) :: impact_skewness = 0.0_dp  ! dimensionless
    real(dp) :: impact_min = 0.0_dp       ! C, observed minimum
  end type

  type, public :: transfer_moments
    real(dp) :: mean = 0.0_dp
    real(dp) :: sigma = 0.0_dp
    real(dp) :: skewness = 0.0_dp
  end type

  ! Macroscopic donor-acceptor surface state of one body (well-mixed mosaic).
  ! Counts are real numbers holding integer values; fractions are count/sites.
  type, public :: da_surface
    real(dp) :: sites = 0.0_dp      ! number of surface sites, S/l0^2
    real(dp) :: donors = 0.0_dp     ! remaining sites holding one transferable carrier
    real(dp) :: acceptors = 0.0_dp  ! remaining sites able to receive one carrier
  end type

  ! Carriers moved in each direction during one contact-area increment.
  type, public :: da_transfer
    real(dp) :: n_ij = 0.0_dp  ! carriers leaving i for j
    real(dp) :: n_ji = 0.0_dp  ! carriers leaving j for i
  end type

  ! Uncapped moments of the carrier counts of one contact-area increment.
  type, public :: da_statistics
    real(dp) :: mean_ij = 0.0_dp
    real(dp) :: mean_ji = 0.0_dp
    real(dp) :: sigma_net = 0.0_dp  ! standard deviation of n_ij - n_ji
  end type

  integer, parameter, public :: da_uniform_count = 4

  public :: init_da_surface, da_patch_count, da_moments, da_expected, da_sample, da_apply
  integer, parameter, public :: breakdown_upper = 1, breakdown_lower = 2, breakdown_stochastic = 3
  public :: binomial_draw, inverse_normal_cdf
  public :: pair_contact_field, repelled_probabilities, breakdown_adjustment
  public :: ssm_particle_moments, ssm_wall_transfer
  public :: sphere_area, hertz_area, hertz_area_force, sphere_inverse_capacitance
  public :: condenser_transfer, apply_pair, init_reservoir, reservoir_transfer
  public :: mosaic_statistics, sample_mosaic, mosaic_exact, normal_from_uniforms

contains

  pure function sphere_area(radius) result(area)
    real(dp), intent(in) :: radius
    real(dp) :: area
    area = 4.0_dp*pi*radius**2
  end function

  pure function hertz_area(radius_i, radius_j, overlap) result(area)
    real(dp), intent(in) :: radius_i, radius_j, overlap
    real(dp) :: area, effective_radius
    effective_radius = radius_i*radius_j/(radius_i+radius_j)
    area = pi*effective_radius*max(0.0_dp, overlap)
  end function

  ! Hertz nonadhesive contact area based on physical compressive normal force.
  ! E* is the physical reduced modulus, not an artificially softened DEM modulus.
  pure function hertz_area_force(radius_i, radius_j, force, reduced_modulus) result(area)
    real(dp), intent(in) :: radius_i, radius_j, force, reduced_modulus
    real(dp) :: area, effective_radius
    effective_radius = radius_i*radius_j/(radius_i+radius_j)
    area = pi*(0.75_dp*effective_radius*max(0.0_dp, force)/reduced_modulus)**(2.0_dp/3.0_dp)
  end function

  pure function sphere_inverse_capacitance(radius) result(inv_c)
    real(dp), intent(in) :: radius
    real(dp) :: inv_c
    inv_c = 1.0_dp/(4.0_dp*pi*eps0*radius)
  end function

  ! Linear-response, implicit condenser closure. v_intrinsic and v_electrostatic
  ! are oriented i minus j; response = d(V_i - V_j)/d(dq_i), in V/C.
  ! The host can supply a BEM-derived response or an isolated-sphere approximation.
  pure function condenser_transfer(area, coefficient, v_intrinsic, v_electrostatic, response) result(dq)
    real(dp), intent(in) :: area, coefficient, v_intrinsic, v_electrostatic, response
    real(dp) :: dq, c
    c = area*coefficient
    dq = c/(1.0_dp+c*response)*(v_intrinsic-v_electrostatic)
  end function

  pure subroutine apply_pair(q_i, q_j, dq)
    real(dp), intent(inout) :: q_i, q_j
    real(dp), intent(in) :: dq
    q_i = q_i + dq
    q_j = q_j - dq
  end subroutine

  pure function init_reservoir(area, donor_density) result(state)
    real(dp), intent(in) :: area, donor_density
    type(surface_reservoir) :: state
    state%area = area
    state%donors = area*donor_density
  end function

  ! Mean-field surface-state-inspired closure, NOT a microscopic theory.
  ! Accessible donors on each side are sampled from a spatially mixed reservoir.
  ! Separate probabilities can encode different materials or caller-supplied
  ! electrostatic suppression. Receiver capacity is assumed unlimited.
  pure subroutine reservoir_transfer(i, j, area, probability_i, probability_j, dq)
    type(surface_reservoir), intent(inout) :: i, j
    real(dp), intent(in) :: area, probability_i, probability_j
    real(dp), intent(out) :: dq
    real(dp) :: n_i, n_j, a
    a = min(area, i%area, j%area)
    n_i = i%donors*(a/i%area)*probability_i
    n_j = j%donors*(a/j%area)*probability_j
    i%donors = i%donors - n_i
    j%donors = j%donors - n_j
    dq = elementary_charge*(n_i-n_j)
  end subroutine

  ! Independent donor/acceptor patch-pair model. Each of M trials transfers
  ! at most one electron, with mutually exclusive +1/-1/0 outcomes for i.
  ! The host chooses M and fractions for the particular contact patch.
  pure function mosaic_statistics(n_sites, donor_i, donor_j, probability) result(stats)
    integer, intent(in) :: n_sites
    real(dp), intent(in) :: donor_i, donor_j, probability
    type(charge_statistics) :: stats
    real(dp) :: p_plus, p_minus, mu, n
    p_plus = probability*donor_i*(1.0_dp-donor_j)
    p_minus = probability*donor_j*(1.0_dp-donor_i)
    mu = p_plus-p_minus
    n = real(n_sites,dp)
    stats%mean = elementary_charge*n*mu
    stats%sigma = elementary_charge*sqrt(max(0.0_dp, n*(p_plus+p_minus-mu**2)))
    if (p_minus > 0.0_dp) stats%lower = -elementary_charge*n
    if (p_plus > 0.0_dp) stats%upper = elementary_charge*n
  end function

  ! O(1) continuous Gaussian approximation; valid for sufficiently large counts.
  ! The caller supplies a standard normal variate. Clipping changes moments near
  ! the support limits; use mosaic_exact for small/rare transfer counts instead.
  pure function sample_mosaic(stats, standard_normal) result(dq)
    type(charge_statistics), intent(in) :: stats
    real(dp), intent(in) :: standard_normal
    real(dp) :: dq
    dq = min(stats%upper, max(stats%lower, stats%mean+stats%sigma*standard_normal))
  end function

  ! Exact categorical draw for a small explicit site count. The caller owns RNG.
  ! Uniforms must be in [0,1); size(uniforms) is the number of site pairs.
  pure function mosaic_exact(uniforms, donor_i, donor_j, probability) result(dq)
    real(dp), intent(in) :: uniforms(:), donor_i, donor_j, probability
    real(dp) :: dq, p_plus, p_minus
    integer :: k, net
    p_plus = probability*donor_i*(1.0_dp-donor_j)
    p_minus = probability*donor_j*(1.0_dp-donor_i)
    net = 0
    do k=1,size(uniforms)
      if (uniforms(k) < p_plus) then
        net = net+1
      else if (uniforms(k) < p_plus+p_minus) then
        net = net-1
      end if
    end do
    dq = elementary_charge*real(net,dp)
  end function

  ! Stateless Box-Muller transform. Caller supplies 0 < u1 <= 1, 0 <= u2 < 1.
  pure function normal_from_uniforms(u1, u2) result(z)
    real(dp), intent(in) :: u1, u2
    real(dp) :: z
    z = sqrt(-2.0_dp*log(u1))*cos(2.0_dp*pi*u2)
  end function
  ! Grosshans et al., PRX 16, 011023 (2026), doi:10.1103/k45s-g74h.
  ! Equations 11b-d of arXiv:2505.23775v2: signed outgoing charge.
  ! site_ratio = (A/A0)*(alpha/alpha0)*(c/c0) >= 0, supplied by host.
  ! At zero sites the distribution is degenerate; skewness is set to zero.
  ! This is ONLY the moment scaling, not the full SSM sampler or state update.
  pure function ssm_particle_moments(ref, site_ratio) result(moments)
    type(ssm_reference), intent(in) :: ref
    real(dp), intent(in) :: site_ratio
    type(transfer_moments) :: moments
    if (site_ratio <= 0.0_dp) return
    moments%mean = (ref%impact_min-ref%impact_mean)*site_ratio
    moments%sigma = ref%impact_sigma*sqrt(site_ratio)
    moments%skewness = -ref%impact_skewness/sqrt(site_ratio)
  end function

  ! Equation 11a: signed outgoing conventional charge from grounded wall.
  pure function ssm_wall_transfer(ref, site_ratio) result(q_wall)
    type(ssm_reference), intent(in) :: ref
    real(dp), intent(in) :: site_ratio
    real(dp) :: q_wall
    q_wall = ref%impact_min*site_ratio
  end function

  ! ---------------------------------------------------------------------------
  ! Macroscopic donor-acceptor model of Zhang, Ozel & Hartzell (2024, Powder
  ! Technol. 431, 119029), with an optional patch-level stochastic transfer.
  ! See docs/models.md section 5. Every surface site of length l0 is a donor
  ! (holds one transferable carrier), an acceptor (can receive one) or inert.
  ! da_expected is the paper's macroscopic transfer (Eqs. 5 and 11) and
  ! da_apply its density update (Eqs. 6 and 13). da_sample replaces the mean
  ! by a draw: sites are correlated in patches of n = (l/l0)^2 sites, as in the
  ! paper's mesoscopic model, but a patch is drawn at the surface-averaged
  ! fractions instead of being tracked on the sphere.
  ! ---------------------------------------------------------------------------

  pure function init_da_surface(area, site_length, donor_fraction, acceptor_fraction) result(state)
    real(dp), intent(in) :: area, site_length, donor_fraction, acceptor_fraction
    type(da_surface) :: state
    state%sites = area/site_length**2
    state%donors = anint(state%sites*donor_fraction)
    state%acceptors = anint(state%sites*acceptor_fraction)
    ! Rounding must not create more donors and acceptors than there are sites.
    state%donors = min(state%donors, state%sites)
    state%acceptors = max(0.0_dp, min(state%acceptors, state%sites-state%donors))
  end function

  ! Whole patch pairs contained in a newly formed contact area. The host keeps
  ! the remainder (area_new - count*patch_length**2) pending for later steps,
  ! which makes the patch count independent of the DEM time step.
  pure function da_patch_count(area_new, patch_length) result(count)
    real(dp), intent(in) :: area_new, patch_length
    real(dp) :: count
    count = aint(max(0.0_dp, area_new)/patch_length**2)
  end function

  pure subroutine da_pair_probabilities(i, j, p_plus, p_minus)
    type(da_surface), intent(in) :: i, j
    real(dp), intent(out) :: p_plus, p_minus
    p_plus = 0.0_dp
    p_minus = 0.0_dp
    if (i%sites <= 0.0_dp .or. j%sites <= 0.0_dp) return
    p_plus = (i%donors/i%sites)*(j%acceptors/j%sites)   ! i donates to j
    p_minus = (j%donors/j%sites)*(i%acceptors/i%sites)  ! j donates to i
  end subroutine

  ! Moments for n_patches patch pairs of sites_per_patch sites each. alpha_ij
  ! and alpha_ji are the per-carrier transfer probabilities in each direction.
  pure function da_moments(i, j, n_patches, sites_per_patch, alpha_ij, alpha_ji) result(stats)
    type(da_surface), intent(in) :: i, j
    real(dp), intent(in) :: n_patches, sites_per_patch, alpha_ij, alpha_ji
    type(da_statistics) :: stats
    real(dp) :: p_plus, p_minus, n, second, first
    call da_pair_probabilities(i, j, p_plus, p_minus)
    n = sites_per_patch
    stats%mean_ij = n_patches*n*alpha_ij*p_plus
    stats%mean_ji = n_patches*n*alpha_ji*p_minus
    first = n*(alpha_ij*p_plus-alpha_ji*p_minus)
    second = p_plus*(n*alpha_ij*(1.0_dp-alpha_ij)+(n*alpha_ij)**2) &
           + p_minus*(n*alpha_ji*(1.0_dp-alpha_ji)+(n*alpha_ji)**2)
    stats%sigma_net = sqrt(max(0.0_dp, n_patches*(second-first**2)))
  end function

  pure subroutine da_cap(i, j, transfer)
    type(da_surface), intent(in) :: i, j
    type(da_transfer), intent(inout) :: transfer
    transfer%n_ij = max(0.0_dp, min(transfer%n_ij, i%donors, j%acceptors))
    transfer%n_ji = max(0.0_dp, min(transfer%n_ji, j%donors, i%acceptors))
  end subroutine

  ! Deterministic mean-field increment (fractional carriers allowed).
  pure function da_expected(i, j, n_patches, sites_per_patch, alpha_ij, alpha_ji) result(transfer)
    type(da_surface), intent(in) :: i, j
    real(dp), intent(in) :: n_patches, sites_per_patch, alpha_ij, alpha_ji
    type(da_transfer) :: transfer
    type(da_statistics) :: stats
    stats = da_moments(i, j, n_patches, sites_per_patch, alpha_ij, alpha_ji)
    transfer%n_ij = stats%mean_ij
    transfer%n_ji = stats%mean_ji
    call da_cap(i, j, transfer)
  end function

  ! Stochastic increment. The caller owns the RNG and supplies da_uniform_count
  ! uniforms in [0,1). n_patches and sites_per_patch must hold integer values.
  pure function da_sample(i, j, n_patches, sites_per_patch, alpha_ij, alpha_ji, uniforms) result(transfer)
    type(da_surface), intent(in) :: i, j
    real(dp), intent(in) :: n_patches, sites_per_patch, alpha_ij, alpha_ji
    real(dp), intent(in) :: uniforms(da_uniform_count)
    type(da_transfer) :: transfer
    real(dp) :: p_plus, p_minus, k_plus, k_minus, conditional
    call da_pair_probabilities(i, j, p_plus, p_minus)
    k_plus = binomial_draw(n_patches, p_plus, uniforms(1))
    conditional = 0.0_dp
    if (p_plus < 1.0_dp) conditional = min(1.0_dp, p_minus/(1.0_dp-p_plus))
    k_minus = binomial_draw(n_patches-k_plus, conditional, uniforms(2))
    transfer%n_ij = binomial_draw(sites_per_patch*k_plus, alpha_ij, uniforms(3))
    transfer%n_ji = binomial_draw(sites_per_patch*k_minus, alpha_ji, uniforms(4))
    call da_cap(i, j, transfer)
  end function

  ! Consume the used sites and return the conventional charge increment of i.
  ! carrier_charge is the signed charge of one carrier (electron: -e).
  pure subroutine da_apply(i, j, transfer, carrier_charge, dq)
    type(da_surface), intent(inout) :: i, j
    type(da_transfer), intent(in) :: transfer
    real(dp), intent(in) :: carrier_charge
    real(dp), intent(out) :: dq
    i%donors = i%donors-transfer%n_ij
    j%acceptors = j%acceptors-transfer%n_ij
    j%donors = j%donors-transfer%n_ji
    i%acceptors = i%acceptors-transfer%n_ji
    dq = -carrier_charge*(transfer%n_ij-transfer%n_ji)
  end subroutine

  ! Electric field at the contact point of two uniformly charged spheres,
  ! along the unit vector from j to i (Zhang et al. 2024, text below Eq. 2):
  ! E_ij = (Q_j/R_j^2 - Q_i/R_i^2)/(4 pi eps0). radius_j <= 0 denotes a partner
  ! without a localized charge (a plane): only the field of i remains.
  pure function pair_contact_field(q_i, radius_i, q_j, radius_j) result(field)
    real(dp), intent(in) :: q_i, radius_i, q_j, radius_j
    real(dp) :: field
    field = -q_i/radius_i**2
    if (radius_j > 0.0_dp) field = field + q_j/radius_j**2
    field = field/(4.0_dp*pi*eps0)
  end function

  ! Transfer probabilities reduced or enhanced by the field at the contact
  ! (Zhang et al. 2024, Eqs. 2 and 12): alpha_ij = alpha [1 - sgn(e) E/E_r],
  ! alpha_ji = alpha [1 + sgn(e) E/E_r]. The clamp to [0,1] is added here.
  ! repelling_field <= 0 disables the effect.
  pure subroutine repelled_probabilities(alpha, carrier_charge, field, repelling_field, alpha_ij, alpha_ji)
    real(dp), intent(in) :: alpha, carrier_charge, field, repelling_field
    real(dp), intent(out) :: alpha_ij, alpha_ji
    real(dp) :: x
    alpha_ij = alpha
    alpha_ji = alpha
    if (repelling_field <= 0.0_dp) return
    x = sign(1.0_dp, carrier_charge)*field/repelling_field
    alpha_ij = min(1.0_dp, max(0.0_dp, alpha*(1.0_dp-x)))
    alpha_ji = min(1.0_dp, max(0.0_dp, alpha*(1.0_dp+x)))
  end subroutine

  ! Extra charge given to i (and taken from j) when the contact field exceeds
  ! the breakdown strength (Zhang et al. 2024, Eqs. 14-16). q_i and q_j are the
  ! charges after the contact transfer of this step.
  !   breakdown_upper:      the field is brought back to the breakdown strength
  !   breakdown_lower:      the two bodies share their charge equally
  !   breakdown_stochastic: a uniform draw between those two outcomes
  ! For a plane partner (radius_j <= 0) the lower limit discharges i completely.
  ! Donor and acceptor sites are not affected by a discharge.
  pure function breakdown_adjustment(q_i, radius_i, q_j, radius_j, breakdown_field, mode, uniform) result(dq)
    real(dp), intent(in) :: q_i, radius_i, q_j, radius_j, breakdown_field, uniform
    integer, intent(in) :: mode
    real(dp) :: dq, field, geometry, upper, lower
    dq = 0.0_dp
    if (breakdown_field <= 0.0_dp) return
    field = pair_contact_field(q_i, radius_i, q_j, radius_j)
    if (abs(field) <= breakdown_field) return
    if (radius_j > 0.0_dp) then
      geometry = 4.0_dp*pi*eps0*radius_i**2*radius_j**2/(radius_i**2+radius_j**2)
      lower = 0.5_dp*(q_j-q_i)
    else
      geometry = 4.0_dp*pi*eps0*radius_i**2
      lower = -q_i
    end if
    upper = geometry*(field-sign(breakdown_field, field))
    select case (mode)
    case (breakdown_upper)
      dq = upper
    case (breakdown_lower)
      dq = lower
    case default
      dq = upper+uniform*(lower-upper)
    end select
  end function

  ! Binomial(trials, p) variate from one uniform. trials holds an integer value.
  ! Exact CDF inversion while the smaller-tail mean is below 30, otherwise a
  ! rounded normal approximation clipped to [0, trials]. Cost is bounded.
  pure function binomial_draw(trials, p, uniform) result(x)
    real(dp), intent(in) :: trials, p, uniform
    real(dp) :: x, q, u, r, s, a, sd, limit
    integer :: k
    if (trials < 1.0_dp .or. p <= 0.0_dp) then
      x = 0.0_dp
      return
    end if
    if (p >= 1.0_dp) then
      x = trials
      return
    end if
    q = min(p, 1.0_dp-p)
    u = min(max(uniform, 0.0_dp), 1.0_dp-epsilon(1.0_dp))
    if (trials*q < 30.0_dp) then
      if (q < 1.0e-3_dp) then
        r = exp(trials*(-q*(1.0_dp+q*(0.5_dp+q*(1.0_dp/3.0_dp+0.25_dp*q)))))
      else
        r = exp(trials*log(1.0_dp-q))
      end if
      s = q/(1.0_dp-q)
      a = (trials+1.0_dp)*s
      x = 0.0_dp
      ! Roundoff can leave the summed probabilities slightly below one; stop
      ! twelve standard deviations out instead of running into the far tail.
      limit = min(trials, anint(trials*q+12.0_dp*sqrt(trials*q)+12.0_dp))
      do k = 1, 400
        if (u <= r .or. x >= limit) exit
        u = u-r
        x = x+1.0_dp
        r = r*(a/x-s)
      end do
    else
      sd = sqrt(trials*q*(1.0_dp-q))
      x = anint(trials*q+sd*inverse_normal_cdf(u))
      x = min(trials, max(0.0_dp, x))
    end if
    if (p > 0.5_dp) x = trials-x
  end function

  ! Standard normal quantile (Acklam's rational approximation, |rel. error| < 1.2e-9).
  pure function inverse_normal_cdf(probability) result(z)
    real(dp), intent(in) :: probability
    real(dp) :: z, p, q, r
    real(dp), parameter :: a(6) = [-3.969683028665376e+01_dp, 2.209460984245205e+02_dp, &
      -2.759285104469687e+02_dp, 1.383577518672690e+02_dp, -3.066479806614716e+01_dp, 2.506628277459239e+00_dp]
    real(dp), parameter :: b(5) = [-5.447609879822406e+01_dp, 1.615858368580409e+02_dp, &
      -1.556989798598866e+02_dp, 6.680131188771972e+01_dp, -1.328068155288572e+01_dp]
    real(dp), parameter :: c(6) = [-7.784894002430293e-03_dp, -3.223964580411365e-01_dp, &
      -2.400758277161838e+00_dp, -2.549732539343734e+00_dp, 4.374664141464968e+00_dp, 2.938163982698783e+00_dp]
    real(dp), parameter :: d(4) = [7.784695709041462e-03_dp, 3.224671290700398e-01_dp, &
      2.445134137142996e+00_dp, 3.754408661907416e+00_dp]
    real(dp), parameter :: low = 0.02425_dp
    p = min(max(probability, 1.0e-300_dp), 1.0_dp-epsilon(1.0_dp))
    if (p < low) then
      q = sqrt(-2.0_dp*log(p))
      z = (((((c(1)*q+c(2))*q+c(3))*q+c(4))*q+c(5))*q+c(6))/((((d(1)*q+d(2))*q+d(3))*q+d(4))*q+1.0_dp)
    else if (p <= 1.0_dp-low) then
      q = p-0.5_dp
      r = q*q
      z = (((((a(1)*r+a(2))*r+a(3))*r+a(4))*r+a(5))*r+a(6))*q/ &
          (((((b(1)*r+b(2))*r+b(3))*r+b(4))*r+b(5))*r+1.0_dp)
    else
      q = sqrt(-2.0_dp*log(1.0_dp-p))
      z = -(((((c(1)*q+c(2))*q+c(3))*q+c(4))*q+c(5))*q+c(6))/((((d(1)*q+d(2))*q+d(3))*q+d(4))*q+1.0_dp)
    end if
  end function
end module tribocharging
