! SPDX-License-Identifier: MPL-2.0
! Level-set rigid bodies (GRAINLS1): each shape carries a signed distance grid phi
! (negative inside) and points on its surface, in the body frame with equivalent-volume
! radius 1. Contact candidates are surface nodes of one body that lie inside, or within a
! search margin of, the other body (or the floor). Candidates are grouped into patches
! around their deepest nodes; each patch is refined to the local minimum of
! phi_A + phi_B over the plane normal to the contact, which is minus the overlap. The
! minimiser is the contact point and grad phi_B - grad phi_A the normal (B to A). Each
! patch is then one Hertz-Mindlin contact (with one pull-off force under constant
! adhesion) between two virtual spheres of radius contact_radius_ratio x body radius
! that touch at the contact point, evaluated by the sphere contact law. A contact first
! found deeper than the bodies approached in the step (an asperity finer than the surface
! nodes, found late) starts its force at that overlap (offset), so that finding it never
! adds elastic energy. The search for a contact point stays where both distance grids hold the
! B-spline field: outside a grid the distance is only a lower bound (box distance + margin), which
! can make points far from either surface look overlapping; no true contact point lies there.
! Node lists (list_skin > 0): for each pair, the nodes that may become candidates while the
! bodies move less than list_skin relative to each other are kept, and only they are
! sampled until then. The candidates, and so the results, are those of a full scan.
module grain_levelset
  use, intrinsic :: iso_fortran_env, only: int32, real32, real64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use grain_kinds, only: dp, i64
  use grain_vectors, only: cross
  use grain_particles, only: particles_t
  use grain_domain, only: domain_t, minimum_image
  use grain_walls, only: plane_distance
  use grain_contact_types, only: contact_t
  use grain_contact_law, only: contact_model_t, evaluate_contact
  use grain_rigid, only: rotation_matrix
  implicit none
  private
  public :: levelset_shape_t, levelset_settings_t, patches_t, node_list_t, is_levelset_file, read_levelset, &
    levelset_sample, levelset_smooth, levelset_forces, write_patches_csv

  character(len=8), parameter :: magic = 'GRAINLS1'
  ! Surface nodes are screened in two levels of cells (body frame, radii): groups of clusters.
  real(dp), parameter :: cluster_size = 0.12_dp, group_size = 0.48_dp

  type :: levelset_shape_t
    integer :: n(3) = 0, nnode = 0, ncluster = 0
    real(dp) :: volume = 0, inertia(3) = 0, bound = 0, origin(3) = 0, pitch = 0, spacing = 0
    ! Smallest phi on the grid boundary: points outside the grid are at least this far away.
    real(dp) :: edge = 0
    ! Bound of |grad| of the trilinear phi (at least 1): sampled phi changes by at most this
    ! times the displacement (node lists).
    real(dp) :: lipschitz = 1
    real(real32), allocatable :: phi(:,:,:)
    ! Cubic B-spline coefficients interpolating phi: a smooth (C2) surface for locating
    ! the contact point; trilinear phi screens candidate nodes.
    real(real32), allocatable :: coef(:,:,:)
    real(dp), allocatable :: node(:,:)
    ! Nodes grouped by coarse cells (CSR): culled together when the cell is far from the other body.
    integer, allocatable :: cluster_start(:), cluster_node(:), node_cluster(:)
    real(dp), allocatable :: cluster_center(:,:), cluster_radius(:)
    integer :: ngroup = 0
    integer, allocatable :: group_start(:), group_cluster(:), cluster_group(:)
    real(dp), allocatable :: group_center(:,:), group_radius(:)
  end type

  type :: levelset_settings_t
    ! Candidates closer than patch_ratio x the smaller body radius to a deeper seed belong to its patch.
    real(dp) :: patch_ratio = 0.2_dp
    ! Virtual sphere radius per side for the Hertz-Mindlin law, in body radii.
    real(dp) :: contact_radius_ratio = 1.0_dp
    ! Nodes within search_margin x the smaller body radius outside the other surface are candidates.
    real(dp) :: search_margin = 0.02_dp
    ! Node lists stay valid while the bodies of a pair move less than list_skin x the smaller
    ! radius relative to each other (0: scan every node of every pair each step).
    real(dp) :: list_skin = 0.01_dp
  end type

  ! Nodes of a pair (j = 0: floor) that may become candidates, in the order of a full scan:
  ! node(:n_i) of body i, node(n_i+1:n) of body j, with their sampled distances when listed.
  ! Valid while the relative motion since the reference state (rot_i, rot_j, s, height)
  ! stays within the skin.
  type :: node_list_t
    integer :: j = 0, id_i = 0, id_j = 0, n_i = 0, n = 0
    integer(i64) :: key(3) = 0
    logical :: valid = .false.
    real(dp) :: rot_i(3,3) = 0, rot_j(3,3) = 0, s(3) = 0, height = 0
    integer, allocatable :: node(:)
    real(dp), allocatable :: value(:)
  end type

  type :: patches_t
    integer :: n = 0
    real(dp) :: max_overlap = 0                   ! largest overlap / smaller body radius
    integer, allocatable :: row(:)                ! CSR by body i
    type(contact_t), allocatable :: item(:)       ! i < j bodies (j = 0: floor), normal j -> i
    real(dp), allocatable :: point(:,:)           ! contact point minus position of i (world units)
    real(dp), allocatable :: lever_j(:,:)         ! contact point minus (image) position of j
    real(dp), allocatable :: anchor(:,:)          ! contact point in i's frame, in radii of i
    ! Overlap at which the force of a contact starts (0 unless found late; never grows).
    real(dp), allocatable :: offset(:)
    integer(i64) :: late = 0                      ! contacts found late (offset set at birth)
    integer(i64) :: off_grid = 0                  ! searches dropped for leaving a distance grid
    real(dp) :: max_offset = 0                    ! largest offset / smaller body radius so far
    integer :: nlist = 0
    integer, allocatable :: list_row(:)           ! CSR by body i
    type(node_list_t), allocatable :: list(:)
    integer(i64) :: lists_built = 0, lists_kept = 0
  end type
contains
  logical function is_levelset_file(path) result(yes)
    character(len=*), intent(in) :: path
    character(len=8) :: head
    integer :: unit, stat
    yes = .false.
    open(newunit=unit, file=path, access='stream', form='unformatted', status='old', action='read', iostat=stat)
    if (stat /= 0) return
    read(unit, iostat=stat) head
    close(unit)
    yes = stat == 0 .and. head == magic
  end function

  subroutine read_levelset(path, shape, error)
    character(len=*), intent(in) :: path
    type(levelset_shape_t), intent(out) :: shape
    character(len=:), allocatable, intent(out) :: error
    character(len=8) :: head
    integer(int32) :: dims(4)
    real(real64) :: values(10)
    integer :: unit, stat
    if (transfer(1_int32, 'a') /= achar(1)) then
      error = 'GRAINLS1 files are little endian; this host is not.'
      return
    end if
    open(newunit=unit, file=path, access='stream', form='unformatted', status='old', action='read', iostat=stat)
    if (stat /= 0) then
      error = 'Cannot open level-set shape: '//path
      return
    end if
    read(unit, iostat=stat) head, dims, values
    if (stat == 0 .and. head /= magic) stat = 1
    if (stat == 0 .and. (any(dims(1:3) < 2) .or. dims(4) < 4)) stat = 1
    if (stat == 0) then
      shape%n = int(dims(1:3)); shape%nnode = int(dims(4))
      shape%volume = values(1); shape%inertia = values(2:4); shape%bound = values(5)
      shape%origin = values(6:8); shape%pitch = values(9); shape%spacing = values(10)
      allocate(shape%phi(shape%n(1), shape%n(2), shape%n(3)), shape%node(3, shape%nnode))
      read(unit, iostat=stat) shape%phi
      if (stat == 0) read(unit, iostat=stat) shape%node
    end if
    close(unit)
    if (stat /= 0) then
      error = 'Malformed GRAINLS1 shape: '//path
      return
    end if
    if (any(.not. ieee_is_finite([shape%volume, shape%inertia, shape%bound, shape%origin, shape%pitch])) .or. &
        any(.not. ieee_is_finite(shape%node)) .or. any(.not. ieee_is_finite(shape%phi))) then
      error = 'Level-set shape values must be finite: '//path
    else if (shape%volume <= 0 .or. any(shape%inertia <= 0) .or. shape%pitch <= 0 .or. shape%bound <= 0) then
      error = 'Level-set volume, principal inertia, pitch and bound must be positive: '//path
    else if (maxval(shape%inertia) > sum(shape%inertia)-maxval(shape%inertia)) then
      error = 'Principal inertia must satisfy the rigid-body triangle inequality: '//path
    else if (maxval(norm2(shape%node, dim=1)) > shape%bound*(1+1e-9_dp)) then
      error = 'Level-set bound does not enclose all surface nodes: '//path
    end if
    if (allocated(error)) return
    shape%edge = min(minval(shape%phi(1,:,:)), minval(shape%phi(shape%n(1),:,:)), &
      minval(shape%phi(:,1,:)), minval(shape%phi(:,shape%n(2),:)), &
      minval(shape%phi(:,:,1)), minval(shape%phi(:,:,shape%n(3))))
    if (shape%edge <= 0) then
      error = 'Level-set grid must enclose the body with a margin (phi > 0 on its boundary): '//path
      return
    end if
    call lipschitz_bound(shape)
    call build_clusters(shape)
    call prefilter(shape)
  end subroutine

  ! Within a grid cell the trilinear d phi/dx is a weighted mean of the cell's x differences, so
  ! |grad phi| <= |(Dx, Dy, Dz)|/pitch with D the largest difference along each axis.
  subroutine lipschitz_bound(shape)
    type(levelset_shape_t), intent(inout) :: shape
    real(dp) :: d(3)
    integer :: i, j, k
    d = 0
    do k = 1, shape%n(3)
      do j = 1, shape%n(2)
        do i = 1, shape%n(1)
          if (i > 1) d(1) = max(d(1), abs(real(shape%phi(i,j,k), dp)-real(shape%phi(i-1,j,k), dp)))
          if (j > 1) d(2) = max(d(2), abs(real(shape%phi(i,j,k), dp)-real(shape%phi(i,j-1,k), dp)))
          if (k > 1) d(3) = max(d(3), abs(real(shape%phi(i,j,k), dp)-real(shape%phi(i,j,k-1), dp)))
        end do
      end do
    end do
    ! Small allowance for rounding in the interpolation.
    shape%lipschitz = max(1.0_dp, (1+1e-6_dp)*norm2(d)/shape%pitch)
  end subroutine

  ! Interpolating cubic B-spline coefficients (Unser 1993): a causal and an anticausal
  ! recursive filter along each axis, mirror boundaries.
  subroutine prefilter(shape)
    type(levelset_shape_t), intent(inout) :: shape
    real(dp), allocatable :: line(:)
    integer :: i, j, k
    allocate(shape%coef(shape%n(1), shape%n(2), shape%n(3)))
    allocate(line(maxval(shape%n)))
    shape%coef = shape%phi
    do k = 1, shape%n(3)
      do j = 1, shape%n(2)
        line(:shape%n(1)) = shape%coef(:,j,k)
        call filter(line(:shape%n(1)))
        shape%coef(:,j,k) = real(line(:shape%n(1)), real32)
      end do
    end do
    do k = 1, shape%n(3)
      do i = 1, shape%n(1)
        line(:shape%n(2)) = shape%coef(i,:,k)
        call filter(line(:shape%n(2)))
        shape%coef(i,:,k) = real(line(:shape%n(2)), real32)
      end do
    end do
    do j = 1, shape%n(2)
      do i = 1, shape%n(1)
        line(:shape%n(3)) = shape%coef(i,j,:)
        call filter(line(:shape%n(3)))
        shape%coef(i,j,:) = real(line(:shape%n(3)), real32)
      end do
    end do
  contains
    subroutine filter(c)
      real(dp), intent(inout) :: c(:)
      real(dp), parameter :: z = sqrt(3.0_dp)-2
      real(dp) :: sum0, zk
      integer :: n, m
      n = size(c)
      c = 6*c
      sum0 = c(1)
      zk = z
      do m = 2, min(n, 40)
        sum0 = sum0+zk*c(m)
        zk = zk*z
      end do
      c(1) = sum0
      do m = 2, n
        c(m) = c(m)+z*c(m-1)
      end do
      c(n) = (z/(z*z-1))*(c(n)+z*c(n-1))
      do m = n-1, 1, -1
        c(m) = z*(c(m+1)-c(m))
      end do
    end subroutine
  end subroutine

  ! Cubic B-spline phi and gradient at q; near or beyond the grid boundary (no surface
  ! there) it falls back to the trilinear sample.
  pure subroutine levelset_smooth(shape, q, phi, grad)
    type(levelset_shape_t), intent(in) :: shape
    real(dp), intent(in) :: q(3)
    real(dp), intent(out) :: phi, grad(3)
    real(dp) :: u(3), t(3), w(0:3,3), d(0:3,3), s, sx, sy, sz, c, ww(0:3,0:3), dw(0:3,0:3), wd(0:3,0:3)
    integer :: base(3), a, b, e, axis
    u = (q-shape%origin)/shape%pitch
    if (any(u < 1) .or. any(u > real(shape%n-3, dp))) then
      call levelset_sample(shape, q, phi, grad)
      return
    end if
    base = int(u)
    t = u-base
    do axis = 1, 3
      associate(x => t(axis))
        w(0,axis) = (1-x)**3/6
        w(1,axis) = (3*x**3-6*x**2+4)/6
        w(2,axis) = (-3*x**3+3*x**2+3*x+1)/6
        w(3,axis) = x**3/6
        d(0,axis) = -(1-x)**2/2
        d(1,axis) = (3*x**2-4*x)/2
        d(2,axis) = (-3*x**2+2*x+1)/2
        d(3,axis) = x**2/2
      end associate
    end do
    ! Products of the x and y weights, as in the left-to-right product w_x w_y w_z c.
    do b = 0, 3
      do a = 0, 3
        ww(a,b) = w(a,1)*w(b,2)
        dw(a,b) = d(a,1)*w(b,2)
        wd(a,b) = w(a,1)*d(b,2)
      end do
    end do
    s = 0; sx = 0; sy = 0; sz = 0
    ! Grid index g (0-based) is array index g+1; the stencil is base-1 .. base+2.
    do e = 0, 3
      do b = 0, 3
        do a = 0, 3
          c = shape%coef(base(1)+a, base(2)+b, base(3)+e)
          s = s+ww(a,b)*w(e,3)*c
          sx = sx+dw(a,b)*w(e,3)*c
          sy = sy+wd(a,b)*w(e,3)*c
          sz = sz+ww(a,b)*d(e,3)*c
        end do
      end do
    end do
    phi = s
    grad = [sx, sy, sz]/shape%pitch
  end subroutine

  ! True where levelset_smooth uses the B-spline field (not the trilinear or out-of-grid fallback).
  pure logical function smooth_region(shape, q) result(inside)
    type(levelset_shape_t), intent(in) :: shape
    real(dp), intent(in) :: q(3)
    real(dp) :: u(3)
    u = (q-shape%origin)/shape%pitch
    inside = .not. (any(u < 1) .or. any(u > real(shape%n-3, dp)))
  end function

  subroutine build_clusters(shape)
    type(levelset_shape_t), intent(inout) :: shape
    integer, allocatable :: key(:), count(:), fill(:), map(:)
    integer :: nc(3), k, c, m
    real(dp) :: low(3)
    low = minval(shape%node, dim=2)
    nc = max(1, int((maxval(shape%node, dim=2)-low)/cluster_size)+1)
    allocate(key(shape%nnode), count(product(nc)), source=0)
    do k = 1, shape%nnode
      key(k) = cell(shape%node(:,k), cluster_size)
      count(key(k)) = count(key(k))+1
    end do
    allocate(map(product(nc)), source=0)
    m = 0
    do c = 1, product(nc)
      if (count(c) > 0) then
        m = m+1
        map(c) = m
      end if
    end do
    shape%ncluster = m
    allocate(shape%cluster_start(m+1), shape%cluster_node(shape%nnode), shape%node_cluster(shape%nnode), fill(m))
    allocate(shape%cluster_center(3,m), shape%cluster_radius(m))
    shape%cluster_start(1) = 1
    do c = 1, product(nc)
      if (map(c) > 0) shape%cluster_start(map(c)+1) = shape%cluster_start(map(c))+count(c)
    end do
    fill = shape%cluster_start(:m)
    do k = 1, shape%nnode
      c = map(key(k))
      shape%cluster_node(fill(c)) = k
      shape%node_cluster(k) = c
      fill(c) = fill(c)+1
    end do
    do c = 1, m
      associate(members => shape%cluster_node(shape%cluster_start(c):shape%cluster_start(c+1)-1))
        shape%cluster_center(:,c) = sum(shape%node(:,members), dim=2)/size(members)
        shape%cluster_radius(c) = 0
        do k = 1, size(members)
          shape%cluster_radius(c) = max(shape%cluster_radius(c), &
            norm2(shape%node(:,members(k))-shape%cluster_center(:,c)))
        end do
      end associate
    end do
    ! Groups of clusters by coarser cells of their centres.
    deallocate(key, count, map, fill)
    nc = max(1, int((maxval(shape%node, dim=2)-low)/group_size)+1)
    allocate(key(shape%ncluster), count(product(nc)), source=0)
    do c = 1, shape%ncluster
      key(c) = cell(shape%cluster_center(:,c), group_size)
      count(key(c)) = count(key(c))+1
    end do
    allocate(map(product(nc)), source=0)
    m = 0
    do k = 1, product(nc)
      if (count(k) > 0) then
        m = m+1
        map(k) = m
      end if
    end do
    shape%ngroup = m
    allocate(shape%group_start(m+1), shape%group_cluster(shape%ncluster), shape%cluster_group(shape%ncluster), fill(m))
    allocate(shape%group_center(3,m), shape%group_radius(m))
    shape%group_start(1) = 1
    do k = 1, product(nc)
      if (map(k) > 0) shape%group_start(map(k)+1) = shape%group_start(map(k))+count(k)
    end do
    fill = shape%group_start(:m)
    do c = 1, shape%ncluster
      k = map(key(c))
      shape%group_cluster(fill(k)) = c
      shape%cluster_group(c) = k
      fill(k) = fill(k)+1
    end do
    do k = 1, m
      associate(members => shape%group_cluster(shape%group_start(k):shape%group_start(k+1)-1))
        shape%group_center(:,k) = sum(shape%cluster_center(:,members), dim=2)/size(members)
        shape%group_radius(k) = 0
        do c = 1, size(members)
          shape%group_radius(k) = max(shape%group_radius(k), &
            norm2(shape%cluster_center(:,members(c))-shape%group_center(:,k))+shape%cluster_radius(members(c)))
        end do
      end associate
    end do
  contains
    integer function cell(p, size)
      real(dp), intent(in) :: p(3), size
      integer :: g(3)
      g = min(nc-1, max(0, int((p-low)/size)))
      cell = 1+g(1)+nc(1)*(g(2)+nc(2)*g(3))
    end function
  end subroutine

  ! Trilinear phi and its gradient at q (body frame, radii). Outside the grid, phi is the
  ! distance to the grid box plus the boundary margin (a lower bound of the true distance).
  pure subroutine levelset_sample(shape, q, phi, grad)
    type(levelset_shape_t), intent(in) :: shape
    real(dp), intent(in) :: q(3)
    real(dp), intent(out) :: phi
    real(dp), intent(out), optional :: grad(3)
    real(dp) :: u(3), f(3), top(3), d(3), c000, c100, c010, c110, c001, c101, c011, c111
    real(dp) :: c00, c10, c01, c11, c0, c1
    integer :: i, j, k
    u = (q-shape%origin)/shape%pitch
    top = real(shape%n-1, dp)
    if (any(u < 0) .or. any(u > top)) then
      d = (u-min(max(u, 0.0_dp), top))*shape%pitch
      phi = norm2(d)+shape%edge
      if (present(grad)) grad = d/norm2(d)
      return
    end if
    i = min(int(u(1)), shape%n(1)-2)+1
    j = min(int(u(2)), shape%n(2)-2)+1
    k = min(int(u(3)), shape%n(3)-2)+1
    f = u-[i-1, j-1, k-1]
    c000 = shape%phi(i,j,k); c100 = shape%phi(i+1,j,k)
    c010 = shape%phi(i,j+1,k); c110 = shape%phi(i+1,j+1,k)
    c001 = shape%phi(i,j,k+1); c101 = shape%phi(i+1,j,k+1)
    c011 = shape%phi(i,j+1,k+1); c111 = shape%phi(i+1,j+1,k+1)
    c00 = c000+f(1)*(c100-c000); c10 = c010+f(1)*(c110-c010)
    c01 = c001+f(1)*(c101-c001); c11 = c011+f(1)*(c111-c011)
    c0 = c00+f(2)*(c10-c00); c1 = c01+f(2)*(c11-c01)
    phi = c0+f(3)*(c1-c0)
    if (.not. present(grad)) return
    grad(1) = ((1-f(2))*(1-f(3))*(c100-c000)+f(2)*(1-f(3))*(c110-c010) &
      +(1-f(2))*f(3)*(c101-c001)+f(2)*f(3)*(c111-c011))/shape%pitch
    grad(2) = ((1-f(1))*(1-f(3))*(c010-c000)+f(1)*(1-f(3))*(c110-c100) &
      +(1-f(1))*f(3)*(c011-c001)+f(1)*f(3)*(c111-c101))/shape%pitch
    grad(3) = (c1-c0)/shape%pitch
  end subroutine

  ! Contact patches of all bodies, then forces and torques on them (gravity excluded).
  ! history_velocity/omega are body midpoint states for the spring history, as for spheres.
  ! same_geometry: positions and orientations are those of the previous call (the second
  ! force evaluation of a step); the contacts found then are evaluated again, as a rebuild would.
  subroutine levelset_forces(bodies, shapes, shape_id, domain, model, settings, patches, dt, error, &
      history_velocity, history_omega, same_geometry)
    type(particles_t), intent(inout) :: bodies
    type(levelset_shape_t), intent(in) :: shapes(:)
    integer, intent(in) :: shape_id(:)
    type(domain_t), intent(in) :: domain
    type(contact_model_t), intent(in) :: model
    type(levelset_settings_t), intent(in) :: settings
    type(patches_t), intent(inout) :: patches
    real(dp), intent(in) :: dt
    character(len=:), allocatable, intent(out) :: error
    real(dp), intent(in), optional :: history_velocity(:,:), history_omega(:,:)
    logical, intent(in), optional :: same_geometry
    type(patches_t) :: old
    type(particles_t) :: virtual
    type(contact_t) :: entry
    real(dp), allocatable :: rot(:,:,:), cand(:,:), depth(:)
    integer, allocatable :: bucket_head(:), bucket_next(:)
    integer :: nbucket, offsets(3,27), ox, oy, oz
    real(dp) :: s(3), cutoff, reference, force(3), ci(3), cj(3), hvi(3), hvj(3), hwi(3), hwj(3)
    integer :: n, i, j, k, a, b, shift(3), ncand
    integer(i64) :: key(3)
    logical :: lists

    n = size(bodies%id)
    k = 0
    do oz = -1, 1
      do oy = -1, 1
        do ox = -1, 1
          k = k+1
          offsets(:,k) = [ox, oy, oz]
        end do
      end do
    end do
    allocate(rot(3,3,n))
    do i = 1, n
      rot(:,:,i) = rotation_matrix(bodies%orientation(:,i))
    end do
    if (present(same_geometry)) then
      if (same_geometry .and. allocated(patches%row)) then
        if (size(patches%row) == n+1) then
          ! As a rebuild matching each contact to itself: no history transport in between.
          do k = 1, patches%n
            patches%item(k)%previous_normal = patches%item(k)%normal
            patches%item(k)%previous_arm_i = patches%item(k)%arm_i
            patches%item(k)%previous_arm_j = patches%item(k)%arm_j
          end do
          go to 100
        end if
      end if
    end if
    call move_alloc(patches%item, old%item)
    call move_alloc(patches%row, old%row)
    call move_alloc(patches%point, old%point)
    call move_alloc(patches%lever_j, old%lever_j)
    call move_alloc(patches%anchor, old%anchor)
    call move_alloc(patches%offset, old%offset)
    old%n = patches%n
    patches%n = 0
    patches%max_overlap = 0
    allocate(patches%item(max(16, 2*old%n)), patches%point(3, max(16, 2*old%n)))
    allocate(patches%lever_j(3, size(patches%item)), patches%anchor(3, size(patches%item)), patches%row(n+1))
    allocate(patches%offset(size(patches%item)))
    lists = settings%list_skin > 0
    call move_alloc(patches%list, old%list)
    call move_alloc(patches%list_row, old%list_row)
    old%nlist = patches%nlist
    patches%nlist = 0
    allocate(patches%list(max(16, old%nlist+16)), patches%list_row(n+1))
    allocate(cand(3,256), depth(256))
    do i = 1, n
      patches%row(i) = patches%n+1
      patches%list_row(i) = patches%nlist+1
      if (domain%floor%enabled) then
        if (plane_distance(domain%floor, bodies%position(:,i)) <= &
            shapes(shape_id(i))%bound*bodies%radius(i)+settings%search_margin*bodies%radius(i)) &
          call find_patches(i, 0, [0.0_dp, 0.0_dp, 0.0_dp], [0, 0, 0], [0_i64, 0_i64, 0_i64])
      end if
      do j = i+1, n
        call minimum_image(bodies, domain, i, j, s, shift, key)
        cutoff = shapes(shape_id(i))%bound*bodies%radius(i)+shapes(shape_id(j))%bound*bodies%radius(j) &
          +settings%search_margin*min(bodies%radius(i), bodies%radius(j))
        if (any(abs(s) > cutoff)) cycle
        if (sum(s**2) > cutoff**2) cycle
        call find_patches(i, j, s, shift, key)
      end do
    end do
    patches%row(n+1) = patches%n+1
    patches%list_row(n+1) = patches%nlist+1

100 bodies%force = 0
    bodies%torque = 0
    if (patches%n == 0) return
    reference = model%reference_overlap_ratio*settings%contact_radius_ratio*sum(bodies%radius)/n
    allocate(virtual%radius(2*patches%n), virtual%mass(2*patches%n), virtual%inertia(2*patches%n))
    allocate(virtual%velocity(3,2*patches%n), virtual%omega(3,2*patches%n))
    do k = 1, patches%n
      i = patches%item(k)%i
      j = patches%item(k)%j
      a = 2*k-1
      b = 2*k
      ! Virtual spheres touch at the contact point: centres on the normal, overlap as found.
      ci = patches%point(:,k)+patches%item(k)%arm_i*patches%item(k)%normal
      virtual%radius(a) = settings%contact_radius_ratio*bodies%radius(i)
      virtual%mass(a) = bodies%mass(i)
      virtual%inertia(a) = bodies%inertia(i)
      virtual%velocity(:,a) = bodies%velocity(:,i)+cross(bodies%omega(:,i), ci)
      virtual%omega(:,a) = bodies%omega(:,i)
      hvi = virtual%velocity(:,a)
      hwi = virtual%omega(:,a)
      if (present(history_velocity) .and. present(history_omega)) then
        hvi = history_velocity(:,i)+cross(history_omega(:,i), ci)
        hwi = history_omega(:,i)
      end if
      hvj = 0; hwj = 0
      if (j > 0) then
        cj = patches%lever_j(:,k)-patches%item(k)%arm_j*patches%item(k)%normal
        virtual%radius(b) = settings%contact_radius_ratio*bodies%radius(j)
        virtual%mass(b) = bodies%mass(j)
        virtual%inertia(b) = bodies%inertia(j)
        virtual%velocity(:,b) = bodies%velocity(:,j)+cross(bodies%omega(:,j), cj)
        virtual%omega(:,b) = bodies%omega(:,j)
        hvj = virtual%velocity(:,b)
        hwj = virtual%omega(:,b)
        if (present(history_velocity) .and. present(history_omega)) then
          hvj = history_velocity(:,j)+cross(history_omega(:,j), cj)
          hwj = history_omega(:,j)
        end if
      else
        virtual%radius(b) = 1; virtual%mass(b) = 1; virtual%inertia(b) = 1
        virtual%velocity(:,b) = 0; virtual%omega(:,b) = 0
      end if
      entry = patches%item(k)
      entry%i = a
      entry%j = merge(b, 0, j > 0)
      entry%overlap = max(0.0_dp, patches%item(k)%overlap-patches%offset(k))
      call evaluate_contact(virtual, model, entry, reference, dt, hvi-hvj, hwi, hwj)
      entry%overlap = patches%item(k)%overlap
      entry%i = i
      entry%j = j
      patches%item(k) = entry
      force = entry%fn*entry%normal+entry%ft
      bodies%force(:,i) = bodies%force(:,i)+force
      bodies%torque(:,i) = bodies%torque(:,i)+cross(patches%point(:,k), force)+entry%mr
      if (j > 0) then
        bodies%force(:,j) = bodies%force(:,j)-force
        bodies%torque(:,j) = bodies%torque(:,j)-cross(patches%lever_j(:,k), force)-entry%mr
      end if
    end do
    if (any(.not. ieee_is_finite(bodies%force)) .or. any(.not. ieee_is_finite(bodies%torque))) &
      error = 'Non-finite level-set contact force; check material, dt and overlap.'
  contains
    ! Candidates of body i against body j (image at separation s) or the floor (j = 0).
    subroutine find_patches(i, j, s, shift, key)
      integer, intent(in) :: i, j, shift(3)
      real(dp), intent(in) :: s(3)
      integer(i64), intent(in) :: key(3)
      real(dp) :: eps, link, near, merge, x(3), xa(3), point(3), normal(3), overlap, pa, pb, ga(3), gb(3), skin
      real(dp) :: moved_i, moved_j, lip_i, lip_j
      real(dp), allocatable :: found(:,:), found_depth(:)
      integer, allocatable :: label(:)
      integer :: c, d, m, l, k, nfound, o, cell(3), li
      logical :: seed, changed, ok
      eps = settings%search_margin*bodies%radius(i)
      link = settings%patch_ratio*bodies%radius(i)
      near = shapes(shape_id(i))%spacing*bodies%radius(i)
      if (j > 0) then
        eps = settings%search_margin*min(bodies%radius(i), bodies%radius(j))
        link = settings%patch_ratio*min(bodies%radius(i), bodies%radius(j))
        near = max(near, shapes(shape_id(j))%spacing*bodies%radius(j))
      end if
      ! Neighbouring nodes lie about one spacing apart; distinct minima closer than a quarter
      ! of it are one contact.
      merge = 0.25_dp*near
      near = 1.5_dp*near
      ncand = 0
      skin = settings%list_skin*bodies%radius(i)
      if (j > 0) skin = settings%list_skin*min(bodies%radius(i), bodies%radius(j))
      if (lists .and. list_usable(i, j, eps, skin)) then
        li = take_list(i, j, key)
        if (current(patches%list(li), i, j, s, skin, moved_i, moved_j)) then
          patches%lists_kept = patches%lists_kept+1
        else
          call build_list(patches%list(li), i, j, s, eps, skin)
          patches%lists_built = patches%lists_built+1
          moved_i = 0
          moved_j = 0
        end if
        ! Largest drop of a listed node's sampled distance since the list was built.
        lip_i = shapes(shape_id(i))%lipschitz
        lip_j = 1
        if (j > 0) lip_j = shapes(shape_id(j))%lipschitz
        associate(list => patches%list(li))
          call collect_listed(i, [0.0_dp, 0.0_dp, 0.0_dp], j, s, eps, list%node(:list%n_i), &
            list%value(:list%n_i), lip_j*moved_i*(1+1e-6_dp))
          if (j > 0) call collect_listed(j, s, i, [0.0_dp, 0.0_dp, 0.0_dp], eps, list%node(list%n_i+1:list%n), &
            list%value(list%n_i+1:list%n), lip_i*moved_j*(1+1e-6_dp))
        end associate
      else
        ! Nodes of i inside the other surface (j or the floor) ...
        call collect(i, [0.0_dp, 0.0_dp, 0.0_dp], j, s, eps)
        ! ... and nodes of j inside i.
        if (j > 0) call collect(j, s, i, [0.0_dp, 0.0_dp, 0.0_dp], eps)
      end if
      if (ncand == 0) return
      allocate(found(3,ncand+16), found_depth(ncand+16))
      call hash_candidates(near)
      nfound = 0
      ! Previous contacts of this pair first (they move little per step), then the nodes.
      if (allocated(old%row)) then
        if (i < size(old%row)) then
          do k = old%row(i), old%row(i+1)-1
            if (old%item(k)%j /= j) cycle
            if (any(old%item(k)%key /= key)) cycle
            if (nfound == size(found_depth)) exit
            x = bodies%radius(i)*matmul(rot(:,:,i), old%anchor(:,k))
            call refine(i, j, s, x, pa, ga, pb, gb, ok)
            if (ok) then
              call keep(found, found_depth, nfound, merge, x, -(pa+pb))
            else
              patches%off_grid = patches%off_grid+1
            end if
          end do
        end if
      end if
      ! Every candidate deeper than its neighbours seeds a refinement, so that each local
      ! minimum of phi_i + phi_other (each touching asperity) is a contact of its own.
      do c = 1, ncand
        seed = .true.
        cell = floor(cand(:,c)/near)
        neighbours: do o = 1, 27
          d = bucket_head(bucket(cell+offsets(:,o)))
          do while (d > 0)
            if (d /= c) then
              if (depth(d) < depth(c) .or. (depth(d) == depth(c) .and. d < c)) then
                if (sum((cand(:,d)-cand(:,c))**2) < near**2) then
                  seed = .false.
                  exit neighbours
                end if
              end if
            end if
            d = bucket_next(d)
          end do
        end do neighbours
        if (.not. seed) cycle
        ! Seeds next to a contact already found are refined too: an asperity beside a
        ! shallower contact is a minimum of its own (the same minimum is merged by keep).
        if (nfound == size(found_depth)) exit
        x = cand(:,c)
        call refine(i, j, s, x, pa, ga, pb, gb, ok)
        if (ok) then
          call keep(found, found_depth, nfound, merge, x, -(pa+pb))
        else
          patches%off_grid = patches%off_grid+1
        end if
      end do
      if (nfound == 0) return
      ! Constant adhesion: contacts of this pair closer than link (single linkage) share one
      ! pull-off force, as proxy contacts of rigid clumps do.
      allocate(label(nfound))
      label = [(m, m = 1, nfound)]
      changed = .true.
      do while (changed)
        changed = .false.
        do m = 1, nfound
          do l = m+1, nfound
            if (label(m) == label(l)) cycle
            if (sum((found(:,m)-found(:,l))**2) < link**2) then
              label(m) = min(label(m), label(l))
              label(l) = label(m)
              changed = .true.
            end if
          end do
        end do
      end do
      do m = 1, nfound
        point = found(:,m)
        call evaluate_pair(i, j, s, point, pa, ga, pb, gb, ok)
        if (j > 0) then
          normal = gb-ga
        else
          normal = domain%floor%normal
        end if
        if (norm2(normal) <= epsilon(1.0_dp)) normal = domain%floor%normal
        normal = normal/norm2(normal)
        overlap = max(found_depth(m), tiny(1.0_dp))
        ! A wall contact acts on the wall plane, as for spheres (arm = virtual radius - overlap).
        if (j == 0) point = point+0.5_dp*overlap*normal
        xa = matmul(transpose(rot(:,:,i)), point)/bodies%radius(i)
        ! Spring history follows a contact only while its point moves little on body i: when the
        ! contact jumps elsewhere the spring restarts (dissipative, never an energy gain).
        call append_patch(i, j, shift, key, point, point-s, xa, normal, overlap, 0.25_dp*link/bodies%radius(i))
        patches%item(patches%n)%adhesion_scale = 1.0_dp/real(count(label == label(m)), dp)
      end do
    end subroutine

    ! Add a refined minimum with positive overlap; minima closer than merge are one contact.
    subroutine keep(found, found_depth, nfound, merge, x, overlap)
      real(dp), intent(inout) :: found(:,:), found_depth(:)
      integer, intent(inout) :: nfound
      real(dp), intent(in) :: merge, x(3), overlap
      integer :: q
      if (overlap <= 0) return
      do q = 1, nfound
        if (sum((found(:,q)-x)**2) < merge**2) then
          if (overlap > found_depth(q)) then
            found(:,q) = x
            found_depth(q) = overlap
          end if
          return
        end if
      end do
      nfound = nfound+1
      found(:,nfound) = x
      found_depth(nfound) = overlap
    end subroutine

    ! Add nodes of body p (position offset op, relative to i) lying within eps of the other
    ! surface: body q at offset oq, or the floor when q == 0.
    subroutine collect(p, op, q, oq, eps)
      integer, intent(in) :: p, q
      real(dp), intent(in) :: op(3), oq(3), eps
      real(dp) :: m(3,3), t(3), value, x(3), rq, slack
      integer :: g, gc, c, k, node
      call side_frame(p, op, q, oq, eps, m, t, rq, slack)
      associate(sp => shapes(shape_id(p)))
        do g = 1, sp%ngroup
          if (far(p, q, op, oq, m, t, eps, slack, sp%group_center(:,g), sp%group_radius(g))) cycle
          do gc = sp%group_start(g), sp%group_start(g+1)-1
          c = sp%group_cluster(gc)
          if (far(p, q, op, oq, m, t, eps, slack, sp%cluster_center(:,c), sp%cluster_radius(c))) cycle
          do k = sp%cluster_start(c), sp%cluster_start(c+1)-1
            node = sp%cluster_node(k)
            call node_distance(p, op, q, m, t, rq, node, eps, value, x)
            if (value >= eps) cycle
            call add_candidate(x, value)
          end do
          end do
        end do
      end associate
    end subroutine

    ! collect over the listed nodes only (in the order collect visits them), with its cell tests:
    ! the same candidates in the same order, when the list holds every node collect would add.
    ! A node listed at distance value cannot be closer than value - drop now and is not sampled
    ! when that is at least eps.
    subroutine collect_listed(p, op, q, oq, eps, nodes, values, drop)
      integer, intent(in) :: p, q, nodes(:)
      real(dp), intent(in) :: op(3), oq(3), eps, values(:), drop
      real(dp) :: m(3,3), t(3), value, x(3), rq, slack
      integer :: g, c, k, node, last_g, last_c
      logical :: skip_g, skip_c
      if (size(nodes) == 0) return
      call side_frame(p, op, q, oq, eps, m, t, rq, slack)
      last_g = 0
      last_c = 0
      skip_g = .false.
      skip_c = .false.
      associate(sp => shapes(shape_id(p)))
        do k = 1, size(nodes)
          if (values(k)-drop >= eps) cycle
          node = nodes(k)
          c = sp%node_cluster(node)
          g = sp%cluster_group(c)
          if (g /= last_g) then
            last_g = g
            last_c = 0
            skip_g = far(p, q, op, oq, m, t, eps, slack, sp%group_center(:,g), sp%group_radius(g))
          end if
          if (skip_g) cycle
          if (c /= last_c) then
            last_c = c
            skip_c = far(p, q, op, oq, m, t, eps, slack, sp%cluster_center(:,c), sp%cluster_radius(c))
          end if
          if (skip_c) cycle
          call node_distance(p, op, q, m, t, rq, node, eps, value, x)
          if (value >= eps) cycle
          call add_candidate(x, value)
        end do
      end associate
    end subroutine

    ! Body-q coordinates (radii of q) of a node of p are m x node + t; slack bounds the cell
    ! tests of collect (the distance is 1-Lipschitz; two grid pitches cover the trilinear error).
    subroutine side_frame(p, op, q, oq, eps, m, t, rq, slack)
      integer, intent(in) :: p, q
      real(dp), intent(in) :: op(3), oq(3), eps
      real(dp), intent(out) :: m(3,3), t(3), rq, slack
      real(dp) :: rp
      rp = bodies%radius(p)
      slack = eps
      m = 0
      t = 0
      rq = 1
      if (q > 0) then
        rq = bodies%radius(q)
        m = matmul(transpose(rot(:,:,q)), rot(:,:,p))*(rp/rq)
        t = matmul(transpose(rot(:,:,q)), op-oq)/rq
        slack = eps+2*rq*shapes(shape_id(q))%pitch
      end if
    end subroutine

    ! Distance (world units) of a node of p to the other surface, as sampled for candidates;
    ! x (the node relative to i) is set when the node is closer than eps.
    subroutine node_distance(p, op, q, m, t, rq, node, eps, value, x)
      integer, intent(in) :: p, q, node
      real(dp), intent(in) :: op(3), m(3,3), t(3), rq, eps
      real(dp), intent(out) :: value, x(3)
      associate(sp => shapes(shape_id(p)))
        if (q > 0) then
          call levelset_sample(shapes(shape_id(q)), matmul(m, sp%node(:,node))+t, value)
          value = rq*value
          if (value >= eps) return
          x = op+bodies%radius(p)*matmul(rot(:,:,p), sp%node(:,node))
        else
          x = op+bodies%radius(p)*matmul(rot(:,:,p), sp%node(:,node))
          value = floor_phi(p, x)
        end if
      end associate
    end subroutine

    ! A list may skip nodes only if every point outside the other grid is beyond the list
    ! threshold (the sampled phi drops to the grid edge there).
    logical function list_usable(i, j, eps, skin) result(usable)
      integer, intent(in) :: i, j
      real(dp), intent(in) :: eps, skin
      usable = .true.
      if (j == 0) return
      usable = bodies%radius(j)*shapes(shape_id(j))%edge >= list_limit(j, eps, skin) .and. &
        bodies%radius(i)*shapes(shape_id(i))%edge >= list_limit(i, eps, skin)
    end function

    ! Nodes sampled against body q (q = 0: floor) below this distance are listed.
    real(dp) function list_limit(q, eps, skin)
      integer, intent(in) :: q
      real(dp), intent(in) :: eps, skin
      list_limit = eps+skin*(1+1e-6_dp)
      if (q > 0) list_limit = eps+shapes(shape_id(q))%lipschitz*skin*(1+1e-6_dp)
    end function

    ! The list of this pair and image from the previous call, moved here, or an empty one.
    integer function take_list(i, j, key) result(li)
      integer, intent(in) :: i, j
      integer(i64), intent(in) :: key(3)
      integer :: k
      if (patches%nlist == size(patches%list)) call grow_lists()
      patches%nlist = patches%nlist+1
      li = patches%nlist
      if (allocated(old%list_row)) then
        if (i < size(old%list_row)) then
          do k = old%list_row(i), old%list_row(i+1)-1
            if (old%list(k)%j /= j) cycle
            if (any(old%list(k)%key /= key)) cycle
            call move_list(old%list(k), patches%list(li))
            return
          end do
        end if
      end if
      patches%list(li)%valid = .false.
      patches%list(li)%j = j
      patches%list(li)%key = key
      patches%list(li)%n = 0
      patches%list(li)%n_i = 0
    end function

    subroutine grow_lists()
      type(node_list_t), allocatable :: grown(:)
      integer :: k
      allocate(grown(2*size(patches%list)))
      do k = 1, patches%nlist
        call move_list(patches%list(k), grown(k))
      end do
      call move_alloc(grown, patches%list)
    end subroutine

    subroutine move_list(from, to)
      type(node_list_t), intent(inout) :: from, to
      integer, allocatable :: nodes(:)
      real(dp), allocatable :: values(:)
      call move_alloc(from%node, nodes)
      call move_alloc(from%value, values)
      to = from
      call move_alloc(nodes, to%node)
      call move_alloc(values, to%value)
    end subroutine

    ! True while no node of the pair has moved more than skin, relative to the other surface,
    ! since the list was built. A node of i at r_i n in i's frame sits at
    ! R_j^T (R_i r_i n - s) in j's (world units); its displacement is at most
    ! |R_j^T R_i - R_j0^T R_i0| r_i bound_i + |R_j^T s - R_j0^T s0| (Frobenius norm), and
    ! likewise for nodes of j (the transposed matrix, the same norm). On the floor the height
    ! of the centre and the floor normal in the body frame bound it.
    logical function current(list, i, j, s, skin, moved_i, moved_j) result(ok)
      type(node_list_t), intent(in) :: list
      integer, intent(in) :: i, j
      real(dp), intent(in) :: s(3), skin
      real(dp), intent(out) :: moved_i, moved_j
      real(dp) :: turn
      ok = .false.
      moved_i = huge(1.0_dp)
      moved_j = 0
      if (.not. list%valid) return
      if (list%id_i /= bodies%id(i)) return
      if (j > 0) then
        if (list%id_j /= bodies%id(j)) return
        turn = norm2(matmul(transpose(rot(:,:,j)), rot(:,:,i))-matmul(transpose(list%rot_j), list%rot_i))
        moved_i = turn*bodies%radius(i)*shapes(shape_id(i))%bound &
          +norm2(matmul(transpose(rot(:,:,j)), s)-matmul(transpose(list%rot_j), list%s))
        if (moved_i > skin) return
        moved_j = turn*bodies%radius(j)*shapes(shape_id(j))%bound &
          +norm2(matmul(transpose(rot(:,:,i)), s)-matmul(transpose(list%rot_i), list%s))
        if (moved_j > skin) return
      else
        moved_i = abs(plane_distance(domain%floor, bodies%position(:,i))-list%height) &
          +norm2(matmul(transpose(rot(:,:,i)), domain%floor%normal) &
          -matmul(transpose(list%rot_i), domain%floor%normal))*bodies%radius(i)*shapes(shape_id(i))%bound
        if (moved_i > skin) return
      end if
      ok = .true.
    end function

    ! Nodes that are, or within the skin may become, candidates (sampled distance below
    ! list_limit; the sampled phi is lipschitz-Lipschitz across the grid and its edge).
    subroutine build_list(list, i, j, s, eps, skin)
      type(node_list_t), intent(inout) :: list
      integer, intent(in) :: i, j
      real(dp), intent(in) :: s(3), eps, skin
      list%valid = .true.
      list%j = j
      list%id_i = bodies%id(i)
      list%id_j = 0
      list%rot_i = rot(:,:,i)
      list%rot_j = 0
      list%s = s
      list%height = 0
      list%n = 0
      if (j > 0) then
        list%id_j = bodies%id(j)
        list%rot_j = rot(:,:,j)
      else
        list%height = plane_distance(domain%floor, bodies%position(:,i))
      end if
      if (.not. allocated(list%node)) allocate(list%node(64), list%value(64))
      call gather(list, i, [0.0_dp, 0.0_dp, 0.0_dp], j, s, list_limit(j, eps, skin))
      list%n_i = list%n
      if (j > 0) call gather(list, j, s, i, [0.0_dp, 0.0_dp, 0.0_dp], list_limit(i, eps, skin))
    end subroutine

    ! Append, in collect's order, the nodes of p whose sampled distance to q is below limit.
    ! Cells are skipped only when the Lipschitz bound puts all their nodes beyond it.
    subroutine gather(list, p, op, q, oq, limit)
      type(node_list_t), intent(inout) :: list
      integer, intent(in) :: p, q
      real(dp), intent(in) :: op(3), oq(3), limit
      real(dp) :: m(3,3), t(3), value, x(3), rq, slack, lq
      integer :: g, gc, c, k, node
      integer, allocatable :: grown(:)
      real(dp), allocatable :: grown_value(:)
      call side_frame(p, op, q, oq, limit, m, t, rq, slack)
      lq = 1
      if (q > 0) lq = shapes(shape_id(q))%lipschitz
      associate(sp => shapes(shape_id(p)))
        do g = 1, sp%ngroup
          if (beyond(p, q, op, m, t, rq, lq, limit, sp%group_center(:,g), sp%group_radius(g))) cycle
          do gc = sp%group_start(g), sp%group_start(g+1)-1
          c = sp%group_cluster(gc)
          if (beyond(p, q, op, m, t, rq, lq, limit, sp%cluster_center(:,c), sp%cluster_radius(c))) cycle
          do k = sp%cluster_start(c), sp%cluster_start(c+1)-1
            node = sp%cluster_node(k)
            call node_distance(p, op, q, m, t, rq, node, limit, value, x)
            if (value >= limit) cycle
            if (list%n == size(list%node)) then
              allocate(grown(2*list%n), grown_value(2*list%n))
              grown(:list%n) = list%node(:list%n)
              grown_value(:list%n) = list%value(:list%n)
              call move_alloc(grown, list%node)
              call move_alloc(grown_value, list%value)
            end if
            list%n = list%n+1
            list%node(list%n) = node
            list%value(list%n) = value
          end do
          end do
        end do
      end associate
    end subroutine

    ! True if every node of p within radius (radii of p) of centre has sampled distance >= limit.
    logical function beyond(p, q, op, m, t, rq, lq, limit, centre, radius)
      integer, intent(in) :: p, q
      real(dp), intent(in) :: op(3), m(3,3), t(3), rq, lq, limit, centre(3), radius
      real(dp) :: phi
      if (q > 0) then
        call levelset_sample(shapes(shape_id(q)), matmul(m, centre)+t, phi)
        beyond = rq*phi-lq*bodies%radius(p)*radius >= limit
      else
        beyond = floor_phi(p, op+bodies%radius(p)*matmul(rot(:,:,p), centre))-bodies%radius(p)*radius >= limit
      end if
    end function

    ! True if no node of body p within distance radius (radii of p) of centre (body-p frame)
    ! can be a candidate against body q (or the floor when q == 0).
    logical function far(p, q, op, oq, m, t, eps, slack, centre, radius)
      integer, intent(in) :: p, q
      real(dp), intent(in) :: op(3), oq(3), m(3,3), t(3), eps, slack, centre(3), radius
      real(dp) :: world(3), phi, rp
      rp = bodies%radius(p)
      world = op+rp*matmul(rot(:,:,p), centre)
      if (q > 0) then
        far = norm2(world-oq) > shapes(shape_id(q))%bound*bodies%radius(q)+rp*radius+eps
        if (far) return
        call levelset_sample(shapes(shape_id(q)), matmul(m, centre)+t, phi)
        far = bodies%radius(q)*phi > rp*radius+slack
      else
        far = floor_phi(p, world) > rp*radius+eps
      end if
    end function

    ! Height above the floor of the point x given relative to body b.
    real(dp) function floor_phi(b, x)
      integer, intent(in) :: b
      real(dp), intent(in) :: x(3)
      floor_phi = plane_distance(domain%floor, bodies%position(:,b)+x)
    end function

    subroutine add_candidate(x, value)
      real(dp), intent(in) :: x(3), value
      real(dp), allocatable :: grown(:,:), grown_depth(:)
      if (ncand == size(depth)) then
        allocate(grown(3,2*ncand), grown_depth(2*ncand))
        grown(:,:ncand) = cand(:,:ncand)
        grown_depth(:ncand) = depth(:ncand)
        call move_alloc(grown, cand)
        call move_alloc(grown_depth, depth)
      end if
      ncand = ncand+1
      cand(:,ncand) = x
      depth(ncand) = value
    end subroutine

    ! Buckets of candidates by cell of size h (hashed; collisions only cost extra distance tests).
    subroutine hash_candidates(h)
      real(dp), intent(in) :: h
      integer :: c, b
      nbucket = 64
      do while (nbucket < 2*ncand)
        nbucket = 2*nbucket
      end do
      if (allocated(bucket_head)) deallocate(bucket_head, bucket_next)
      allocate(bucket_head(0:nbucket-1), bucket_next(ncand))
      bucket_head = 0
      do c = 1, ncand
        b = bucket(floor(cand(:,c)/h))
        bucket_next(c) = bucket_head(b)
        bucket_head(b) = c
      end do
    end subroutine

    integer function bucket(cell)
      integer, intent(in) :: cell(3)
      integer(i64) :: key
      key = int(cell(1), i64)*73856093_i64+int(cell(2), i64)*19349663_i64+int(cell(3), i64)*83492791_i64
      bucket = int(iand(key, int(nbucket-1, i64)))   ! nbucket is a power of two: modulo
    end function

    ! phi and world gradient of body i and of the other surface at x (relative to i).
    ! inside: x lies where both grids hold the B-spline field (see smooth_region).
    subroutine evaluate_pair(i, j, s, x, pa, ga, pb, gb, inside)
      integer, intent(in) :: i, j
      real(dp), intent(in) :: s(3), x(3)
      real(dp), intent(out) :: pa, ga(3), pb, gb(3)
      logical, intent(out) :: inside
      real(dp) :: g(3), q(3)
      q = matmul(transpose(rot(:,:,i)), x)/bodies%radius(i)
      inside = smooth_region(shapes(shape_id(i)), q)
      call levelset_smooth(shapes(shape_id(i)), q, pa, g)
      pa = bodies%radius(i)*pa
      ga = matmul(rot(:,:,i), g)
      if (j > 0) then
        q = matmul(transpose(rot(:,:,j)), x-s)/bodies%radius(j)
        inside = inside .and. smooth_region(shapes(shape_id(j)), q)
        call levelset_smooth(shapes(shape_id(j)), q, pb, g)
        pb = bodies%radius(j)*pb
        gb = matmul(rot(:,:,j), g)
      else
        pb = floor_phi(i, x)
        gb = domain%floor%normal
      end if
    end subroutine

    ! Local minimum of phi_i + phi_other in the plane normal to the contact, kept at the
    ! middle of the overlap (phi_i = phi_other) along the normal. Trial points outside either
    ! grid's B-spline field are refused; ok is false if the start or a recentred point is outside.
    subroutine refine(i, j, s, x, pa, ga, pb, gb, ok)
      integer, intent(in) :: i, j
      real(dp), intent(in) :: s(3)
      real(dp), intent(inout) :: x(3)
      real(dp), intent(out) :: pa, ga(3), pb, gb(3)
      logical, intent(out) :: ok
      real(dp) :: normal(3), grad(3), tangent(3), alpha, g, xt(3), pat, gat(3), pbt, gbt(3), shift_along, scale
      real(dp) :: x_prev(3), t_prev(3), sv(3), yv(3)
      integer :: iteration, back
      logical :: accepted, inside
      ! First step: Newton for two touching spheres of radius scale (tangential curvature of
      ! phi_i + phi_j about 2/scale); later steps: Barzilai-Borwein, with Armijo backtracking.
      scale = bodies%radius(i)
      if (j > 0) scale = min(scale, bodies%radius(j))
      alpha = 0.5_dp*scale
      call evaluate_pair(i, j, s, x, pa, ga, pb, gb, ok)
      if (.not. ok) return
      do iteration = 1, 30
        normal = gb-ga
        if (norm2(normal) <= epsilon(1.0_dp)) exit
        normal = normal/norm2(normal)
        shift_along = 0.5_dp*(pa-pb)
        if (abs(shift_along) > 1e-12_dp*scale) then
          x = x+shift_along*normal
          call evaluate_pair(i, j, s, x, pa, ga, pb, gb, ok)
          if (.not. ok) return
        end if
        g = pa+pb
        grad = ga+gb
        tangent = grad-dot_product(grad, normal)*normal
        if (norm2(tangent) < 1e-7_dp) exit
        if (iteration > 1) then
          sv = x-x_prev
          yv = tangent-t_prev
          if (dot_product(sv, yv) > 0) alpha = min(max(dot_product(sv, sv)/dot_product(sv, yv), &
            1e-4_dp*scale), 2*scale)
        end if
        x_prev = x
        t_prev = tangent
        accepted = .false.
        do back = 1, 12
          xt = x-alpha*tangent
          call evaluate_pair(i, j, s, xt, pat, gat, pbt, gbt, inside)
          if (inside .and. pat+pbt < g-1e-4_dp*alpha*sum(tangent**2)) then
            x = xt; pa = pat; ga = gat; pb = pbt; gb = gbt
            accepted = .true.
            exit
          end if
          alpha = 0.5_dp*alpha
        end do
        if (.not. accepted) exit
        if (alpha*norm2(tangent) < 1e-7_dp*scale) exit
      end do
    end subroutine

    subroutine append_patch(i, j, shift, key, point, lever_j, anchor, normal, overlap, limit)
      integer, intent(in) :: i, j, shift(3)
      integer(i64), intent(in) :: key(3)
      real(dp), intent(in) :: point(3), lever_j(3), anchor(3), normal(3), overlap, limit
      type(contact_t), allocatable :: grown(:)
      real(dp), allocatable :: g1(:,:), g2(:,:), g3(:,:), g4(:)
      type(contact_t) :: entry
      integer :: k, best
      real(dp) :: d, dbest, offset, approach(3)
      entry = contact_t()
      entry%i = i
      entry%j = j
      entry%shift = shift
      entry%key = key
      entry%normal = normal
      entry%overlap = overlap
      entry%arm_i = settings%contact_radius_ratio*bodies%radius(i)-overlap
      entry%arm_j = 0
      if (j > 0) then
        entry%arm_i = settings%contact_radius_ratio*bodies%radius(i)-0.5_dp*overlap
        entry%arm_j = settings%contact_radius_ratio*bodies%radius(j)-0.5_dp*overlap
      end if
      entry%previous_normal = normal
      entry%previous_arm_i = entry%arm_i
      entry%previous_arm_j = entry%arm_j
      ! History: the previous patch of the same pair and image nearest in i's frame.
      best = 0
      dbest = limit**2
      if (allocated(old%row)) then
        if (i < size(old%row)) then
          do k = old%row(i), old%row(i+1)-1
            if (old%item(k)%j /= j) cycle
            if (any(old%item(k)%key /= key)) cycle
            d = sum((old%anchor(:,k)-anchor)**2)
            if (d < dbest) then
              dbest = d
              best = k
            end if
          end do
        end if
      end if
      d = bodies%radius(i)
      if (j > 0) d = min(d, bodies%radius(j))
      offset = 0
      if (best > 0) then
        entry%tangent = old%item(best)%tangent
        entry%stiffness = old%item(best)%stiffness
        entry%previous_normal = old%item(best)%normal
        entry%previous_arm_i = old%item(best)%arm_i
        entry%previous_arm_j = old%item(best)%arm_j
        offset = min(old%offset(best), overlap)
      else if (allocated(old%row)) then
        ! A new contact deeper than twice the normal approach in one step was missed before:
        ! its force starts from that overlap. (Contacts of the first call, as given, have none.)
        approach = bodies%velocity(:,i)+cross(bodies%omega(:,i), point)
        if (j > 0) approach = approach-bodies%velocity(:,j)-cross(bodies%omega(:,j), lever_j)
        offset = max(0.0_dp, overlap-2*abs(dot_product(approach, normal))*dt)
        if (offset > 0) then
          patches%late = patches%late+1
          patches%max_offset = max(patches%max_offset, offset/d)
        end if
      end if
      if (patches%n == size(patches%item)) then
        allocate(grown(2*patches%n), g1(3,2*patches%n), g2(3,2*patches%n), g3(3,2*patches%n), g4(2*patches%n))
        grown(:patches%n) = patches%item(:patches%n)
        g1(:,:patches%n) = patches%point(:,:patches%n)
        g2(:,:patches%n) = patches%lever_j(:,:patches%n)
        g3(:,:patches%n) = patches%anchor(:,:patches%n)
        g4(:patches%n) = patches%offset(:patches%n)
        call move_alloc(grown, patches%item)
        call move_alloc(g1, patches%point)
        call move_alloc(g2, patches%lever_j)
        call move_alloc(g3, patches%anchor)
        call move_alloc(g4, patches%offset)
      end if
      patches%n = patches%n+1
      patches%item(patches%n) = entry
      patches%point(:,patches%n) = point
      patches%lever_j(:,patches%n) = lever_j
      patches%anchor(:,patches%n) = anchor
      patches%offset(patches%n) = offset
      patches%max_overlap = max(patches%max_overlap, overlap/d)
    end subroutine
  end subroutine

  subroutine write_patches_csv(path, bodies, patches, error)
    character(len=*), intent(in) :: path
    type(particles_t), intent(in) :: bodies
    type(patches_t), intent(in) :: patches
    character(len=:), allocatable, intent(out) :: error
    integer :: unit, stat, k, i
    open(newunit=unit, file=path, status='replace', iostat=stat)
    if (stat /= 0) then
      error = 'Cannot write level-set contacts: '//path
      return
    end if
    write(unit,'(a)') 'i,j,x_m,y_m,z_m,nx,ny,nz,overlap_m,fn_n,ftx_n,fty_n,ftz_n,offset_m'
    do k = 1, patches%n
      i = patches%item(k)%i
      write(unit,'(i0,",",i0,12(",",es25.16e3))') i, patches%item(k)%j, bodies%position(:,i)+patches%point(:,k), &
        patches%item(k)%normal, patches%item(k)%overlap, patches%item(k)%fn, patches%item(k)%ft, patches%offset(k)
    end do
    close(unit)
  end subroutine
end module grain_levelset
