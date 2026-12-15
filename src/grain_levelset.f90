! SPDX-License-Identifier: MPL-2.0
! Level-set rigid bodies (GRAINLS1): each shape carries a signed distance grid phi
! (negative inside) and points on its surface, in the body frame with equivalent-volume
! radius 1. Contact candidates are surface nodes of one body that lie inside, or within a
! search margin of, the other body, floor or wheel. Candidates are grouped into patches
! around their deepest nodes; each patch is refined to the local minimum of
! phi_A + phi_B over the plane normal to the contact, which is minus the overlap. The
! minimiser is the contact point and grad phi_B - grad phi_A the normal (B to A). Each
! wheel part instead uses a constrained minimum of phi_A on its analytic surface;
! this also works on non-smooth edges. Each patch is one Hertz-Mindlin contact (with
! one pull-off force under constant adhesion). Virtual spheres of radius
! contact_radius_ratio x body radius touch there and use the sphere contact law. A contact first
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
  use grain_parallel, only: worker_count
!$ use omp_lib, only: omp_get_thread_num
  use grain_cells, only: cells_t, build_cells, neighbor_cells
  use grain_walls, only: plane_distance
  use grain_wheel, only: wheel_near, wheel_parts, wheel_part_geometry, wheel_part_offset, &
    wheel_wall_radius, wheel_surface_velocity, under_grouser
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
    ! Zero inherits the grain/floor margin, including non-default values.
    real(dp) :: wheel_search_margin = 0.0_dp
  contains
    procedure :: wheel_margin
  end type

  ! Nodes of a pair (j = 0: floor, j < 0: wheel part) that may become candidates, in the order of a full scan:
  ! node(:n_i) of body i, node(n_i+1:n) of body j, with their sampled distances when listed.
  ! Valid while the relative motion since the listed pose
  ! stays within the skin.
  type :: node_list_t
    integer :: j = 0, id_i = 0, id_j = 0, n_i = 0, n = 0
    integer(i64) :: key(3) = 0
    logical :: valid = .false.
    ! Additional displacement certified by the smallest gap of any rejected
    ! group, cluster or node. Useful for pairs with no nearby surface nodes.
    real(dp) :: spare = 0
    ! Relative pose when listed. For the floor, shift_i holds the normal in i.
    real(dp) :: relative(3,3) = 0, shift_i(3) = 0, shift_j(3) = 0, height = 0
    integer, allocatable :: node(:)
    real(dp), allocatable :: value(:)
  end type

  ! Each row has a single writer during a search. Keep its storage across steps;
  ! the ordered CSR below, not this scratch space, is the restart state.
  type :: patch_t
    type(contact_t) :: item
    real(dp) :: point(3), lever_j(3), anchor(3), offset
  end type

  type :: search_row_t
    integer :: n = 0, nlist = 0
    logical :: inside_wheel = .false.
    type(patch_t), allocatable :: patch(:)
    type(node_list_t), allocatable :: list(:)
    integer(i64) :: late = 0, off_grid = 0, lists_built = 0, lists_kept = 0
    real(dp) :: max_offset = 0, max_overlap = 0
  end type

  type :: patches_t
    integer :: n = 0
    real(dp) :: max_overlap = 0                   ! largest overlap / smaller body radius
    integer, allocatable :: row(:)                ! CSR by body i
    type(contact_t), allocatable :: item(:)       ! i < j bodies (0: floor, negative: wheel), normal j -> i
    real(dp), allocatable :: point(:,:)           ! contact point minus position of i (world units)
    real(dp), allocatable :: lever_j(:,:)         ! contact point minus (image) position of j
    real(dp), allocatable :: anchor(:,:)          ! contact point in i's frame, in radii of i
    ! Overlap at which the force of a contact starts (0 unless found late; never grows).
    real(dp), allocatable :: offset(:)
    integer(i64) :: late = 0                      ! contacts found late (offset set at birth)
    integer(i64) :: off_grid = 0                  ! searches dropped for leaving a distance grid
    real(dp) :: max_offset = 0                    ! largest offset / smaller body radius so far
    type(search_row_t), allocatable :: work(:)
    integer(i64) :: lists_built = 0, lists_kept = 0
  end type
contains
  pure real(dp) function wheel_margin(self)
    class(levelset_settings_t), intent(in) :: self
    wheel_margin = self%search_margin
    if (self%wheel_search_margin > 0) wheel_margin = self%wheel_search_margin
  end function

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
    if (any(.not. ieee_is_finite([shape%volume, shape%inertia, shape%bound, shape%origin, shape%pitch, &
        shape%spacing])) .or. &
        any(.not. ieee_is_finite(shape%node)) .or. any(.not. ieee_is_finite(shape%phi))) then
      error = 'Level-set shape values must be finite: '//path
    else if (shape%volume <= 0 .or. any(shape%inertia <= 0) .or. shape%pitch <= 0 .or. shape%spacing <= 0 .or. &
        shape%bound <= 0) then
      error = 'Level-set volume, principal inertia, pitch, spacing and bound must be positive: '//path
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

  ! The gradient of a trilinear interpolant is itself multi-affine.
  ! Its norm is bounded by the largest corner norm. At each vertex, take
  ! the larger incident edge difference along each axis. This avoids combining
  ! unrelated extrema from different parts of the grid into a loose bound.
  subroutine lipschitz_bound(shape)
    type(levelset_shape_t), intent(inout) :: shape
    real(dp) :: dx, dy, dz, centre, largest
    integer :: i, j, k, workers, nx, ny, nz
    workers = worker_count(size(shape%phi), 32768)
    nx = shape%n(1)
    ny = shape%n(2)
    nz = shape%n(3)
    largest = 0
    !$omp parallel do default(none) if(workers > 1) num_threads(workers) schedule(static) &
    !$omp& shared(shape,nx,ny,nz) private(i,j,centre,dx,dy,dz) reduction(max:largest)
    do k = 1, nz
      do j = 1, ny
        do i = 1, nx
          centre = shape%phi(i,j,k)
          dx = max(abs(centre-shape%phi(max(1,i-1),j,k)), abs(centre-shape%phi(min(nx,i+1),j,k)))
          dy = max(abs(centre-shape%phi(i,max(1,j-1),k)), abs(centre-shape%phi(i,min(ny,j+1),k)))
          dz = max(abs(centre-shape%phi(i,j,max(1,k-1))), abs(centre-shape%phi(i,j,min(nz,k+1))))
          largest = max(largest, dx*dx+dy*dy+dz*dz)
        end do
      end do
    end do
    !$omp end parallel do
    ! Small allowance for rounding in the interpolation.
    shape%lipschitz = max(1.0_dp, (1+1e-6_dp)*sqrt(largest)/shape%pitch)
  end subroutine

  ! Interpolating cubic B-spline coefficients (Unser 1993): a causal and an anticausal
  ! recursive filter along each axis, mirror boundaries.
  subroutine prefilter(shape)
    type(levelset_shape_t), intent(inout) :: shape
    real(dp), allocatable :: line(:)
    integer :: i, j, k, workers
    workers = worker_count(size(shape%phi), 32768)
    allocate(shape%coef(shape%n(1), shape%n(2), shape%n(3)))
    ! The recurrence is serial along a line. Other lines of the same axis
    ! are independent; each axis must finish before the next one starts.
    !$omp parallel default(none) if(workers > 1) num_threads(workers) shared(shape) private(line,i,j,k)
    allocate(line(maxval(shape%n)))
    !$omp do schedule(static)
    do k = 1, shape%n(3)
      do j = 1, shape%n(2)
        line(:shape%n(1)) = shape%phi(:,j,k)
        call filter(line(:shape%n(1)))
        shape%coef(:,j,k) = real(line(:shape%n(1)), real32)
      end do
    end do
    !$omp end do
    !$omp do schedule(static)
    do k = 1, shape%n(3)
      do i = 1, shape%n(1)
        line(:shape%n(2)) = shape%coef(i,:,k)
        call filter(line(:shape%n(2)))
        shape%coef(i,:,k) = real(line(:shape%n(2)), real32)
      end do
    end do
    !$omp end do
    !$omp do schedule(static)
    do j = 1, shape%n(2)
      do i = 1, shape%n(1)
        line(:shape%n(3)) = shape%coef(i,j,:)
        call filter(line(:shape%n(3)))
        shape%coef(i,j,:) = real(line(:shape%n(3)), real32)
      end do
    end do
    !$omp end do
    deallocate(line)
    !$omp end parallel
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
  pure subroutine levelset_smooth(shape, q, phi, grad, inside)
    type(levelset_shape_t), intent(in) :: shape
    real(dp), intent(in) :: q(3)
    real(dp), intent(out) :: phi, grad(3)
    logical, intent(out), optional :: inside
    real(dp) :: u(3), t(3), w(0:3,3), d(0:3,3), s, sx, sy, sz, c, ww(0:3,0:3), dw(0:3,0:3), wd(0:3,0:3)
    integer :: base(3), a, b, e, axis
    u = (q-shape%origin)/shape%pitch
    if (any(u < 1) .or. any(u > real(shape%n-3, dp))) then
      if (present(inside)) inside = .false.
      call levelset_sample(shape, q, phi, grad)
      return
    end if
    if (present(inside)) inside = .true.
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
    type(domain_t), intent(inout) :: domain
    type(contact_model_t), intent(in) :: model
    type(levelset_settings_t), intent(in) :: settings
    type(patches_t), intent(inout) :: patches
    real(dp), intent(in) :: dt
    character(len=:), allocatable, intent(out) :: error
    real(dp), intent(in), optional :: history_velocity(:,:), history_omega(:,:)
    logical, intent(in), optional :: same_geometry
    type(particles_t) :: virtual
    real(dp) :: raw_overlap
    logical :: reuse
    real(dp) :: reference, force(3), ci(3), cj(3), hvi(3), hvj(3), hwi(3), hwj(3)
    real(dp) :: wall_velocity(3), wall_omega(3)
    integer :: n, i, j, k, a, b, workers

    n = size(bodies%id)
    reuse = .false.
    if (present(same_geometry)) then
      if (same_geometry .and. allocated(patches%row)) reuse = size(patches%row) == n+1
    end if
    if (.not. reuse) then
      call rebuild_patches(bodies, shapes, shape_id, domain, settings, patches, dt, error)
      if (allocated(error)) return
    end if

    bodies%force = 0
    bodies%torque = 0
    domain%wheel%force = 0
    domain%wheel%torque = 0
    domain%wheel%contacts = 0
    if (patches%n == 0) return
    reference = model%reference_overlap_ratio*settings%contact_radius_ratio*sum(bodies%radius)/n
    workers = worker_count(patches%n, 64)
    ! A virtual pair is used for just one evaluation. Give each thread a
    ! separate pair, padded so writes stay off its neighbours' cache lines.
    allocate(virtual%radius(8*workers), virtual%mass(8*workers), virtual%inertia(8*workers))
    allocate(virtual%velocity(3,8*workers), virtual%omega(3,8*workers))
    !$omp parallel default(none) num_threads(workers) if(workers > 1) &
    !$omp& shared(patches, virtual, bodies, domain, settings, history_velocity, history_omega, reference, model, dt, reuse) &
    !$omp& private(i, j, a, b, ci, cj, hvi, hvj, hwi, hwj, raw_overlap, wall_velocity, wall_omega)
    a = 1
!$  a = 1+8*omp_get_thread_num()
    b = a+1
    !$omp do schedule(static)
    do k = 1, patches%n
      i = patches%item(k)%i
      j = patches%item(k)%j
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
      associate (entry => patches%item(k))
        if (reuse) then
          ! No history transport between the two evaluations at the same pose.
          entry%previous_normal = entry%normal
          entry%previous_arm_i = entry%arm_i
          entry%previous_arm_j = entry%arm_j
        end if
        raw_overlap = entry%overlap
        entry%i = a
        entry%j = merge(b, j, j > 0)
        entry%overlap = max(0.0_dp, raw_overlap-patches%offset(k))
        if (j < 0) then
          wall_velocity = wheel_surface_velocity(domain%wheel, patches%lever_j(:,k), .false.)
          wall_omega = [0.0_dp, domain%wheel%spin, 0.0_dp]
          hvj = wall_velocity
          hwj = wall_omega
          if (present(history_velocity) .and. present(history_omega)) then
            hvj = wheel_surface_velocity(domain%wheel, patches%lever_j(:,k), .true.)
            hwj(2) = domain%wheel%spin_mid
          end if
          call evaluate_contact(virtual, model, entry, reference, dt, hvi-hvj, hwi, hwj, &
            wall_velocity, wall_omega, wheel_wall_radius(domain%wheel, j, entry%normal))
        else
          call evaluate_contact(virtual, model, entry, reference, dt, hvi-hvj, hwi, hwj)
        end if
        entry%overlap = raw_overlap
        entry%i = i
        entry%j = j
      end associate
    end do
    !$omp end do
    !$omp end parallel
    ! A body may participate in many rows. Sum in the original contact order.
    do k = 1, patches%n
      associate (entry => patches%item(k))
        i = entry%i
        j = entry%j
        force = entry%fn*entry%normal+entry%ft
        bodies%force(:,i) = bodies%force(:,i)+force
        bodies%torque(:,i) = bodies%torque(:,i)+cross(patches%point(:,k), force)+entry%mr
        if (j > 0) then
          bodies%force(:,j) = bodies%force(:,j)-force
          bodies%torque(:,j) = bodies%torque(:,j)-cross(patches%lever_j(:,k), force)-entry%mr
        else if (j < 0) then
          domain%wheel%force = domain%wheel%force-force
          domain%wheel%torque = domain%wheel%torque-cross(patches%lever_j(:,k), force)-entry%mr
          domain%wheel%contacts = domain%wheel%contacts+1
        end if
      end associate
    end do
    if (any(.not. ieee_is_finite(bodies%force)) .or. any(.not. ieee_is_finite(bodies%torque))) &
      error = 'Non-finite level-set contact force; check material, dt and overlap.'
  end subroutine levelset_forces

  subroutine rebuild_patches(bodies, shapes, shape_id, domain, settings, patches, dt, error)
    type(particles_t), intent(in) :: bodies
    type(levelset_shape_t), intent(in) :: shapes(:)
    integer, intent(in) :: shape_id(:)
    type(domain_t), intent(in) :: domain
    type(levelset_settings_t), intent(in) :: settings
    type(patches_t), intent(inout) :: patches
    real(dp), intent(in) :: dt
    character(len=:), allocatable, intent(out) :: error
    type(cells_t) :: cells
    type(search_row_t), allocatable :: rows(:)
    real(dp), allocatable :: rot(:,:,:), bound(:)
    real(dp) :: max_radius, width
    integer :: i, k, l, n, capacity, workers

    n = size(bodies%id)
    allocate(rot(3,3,n), bound(n))
    do i = 1, n
      rot(:,:,i) = rotation_matrix(bodies%orientation(:,i))
      bound(i) = shapes(shape_id(i))%bound*bodies%radius(i)
    end do
    ! A 27-cell stencil must span the sum of the enclosing radii AND the
    ! candidate margin. For tiny systems the direct loop costs less.
    if (n > 64) then
      max_radius = maxval(bodies%radius)
      width = 2*maxval(bound)+settings%search_margin*max_radius
      call build_cells(bodies, domain, cells, error, max(0.0_dp, width-2*max_radius)+8*spacing(width))
      if (allocated(error)) return
    end if
    if (allocated(patches%work)) then
      if (size(patches%work) == n) call move_alloc(patches%work, rows)
    end if
    if (.not. allocated(rows)) then
      allocate(rows(n))
      ! Rain appends bodies. Keep the lists of the rows that already existed.
      if (allocated(patches%work)) then
        do i = 1, min(n, size(patches%work))
          rows(i)%nlist = patches%work(i)%nlist
          call move_alloc(patches%work(i)%list, rows(i)%list)
          call move_alloc(patches%work(i)%patch, rows(i)%patch)
        end do
        deallocate(patches%work)
      end if
    end if

    workers = worker_count(n, 2)
    !$omp parallel default(none) num_threads(workers) if(workers > 1) &
    !$omp& shared(bodies, shapes, shape_id, domain, settings, dt, rot, bound, cells, patches, rows)
    call search_rows(bodies, shapes, shape_id, domain, settings, dt, rot, bound, cells, patches, rows)
    !$omp end parallel

    if (any(rows%inside_wheel)) then
      error = 'Particle center is inside the wheel; check positions or reduce dt.'
      return
    end if
    ! Only now is it safe to overwrite the previous geometry and histories.
    if (allocated(patches%row)) then
      if (size(patches%row) /= n+1) deallocate(patches%row)
    end if
    if (.not. allocated(patches%row)) allocate(patches%row(n+1))
    patches%row(1) = 1
    patches%max_overlap = 0
    do i = 1, n
      patches%row(i+1) = patches%row(i)+rows(i)%n
      patches%max_overlap = max(patches%max_overlap, rows(i)%max_overlap)
      patches%max_offset = max(patches%max_offset, rows(i)%max_offset)
      patches%late = patches%late+rows(i)%late
      patches%off_grid = patches%off_grid+rows(i)%off_grid
      patches%lists_built = patches%lists_built+rows(i)%lists_built
      patches%lists_kept = patches%lists_kept+rows(i)%lists_kept
    end do
    patches%n = patches%row(n+1)-1
    if (allocated(patches%item)) then
      if (size(patches%item) < patches%n) &
        deallocate(patches%item, patches%point, patches%lever_j, patches%anchor, patches%offset)
    end if
    if (.not. allocated(patches%item)) then
      capacity = max(16, 2*patches%n)
      allocate(patches%item(capacity), patches%point(3,capacity), patches%lever_j(3,capacity), &
               patches%anchor(3,capacity), patches%offset(capacity))
    end if
    !$omp parallel do default(none) num_threads(workers) if(workers > 1 .and. n >= 512) schedule(static) &
    !$omp& shared(n, patches, rows) private(k,l)
    do i = 1, n
      do l = 1, rows(i)%n
        k = patches%row(i)+l-1
        patches%item(k) = rows(i)%patch(l)%item
        patches%point(:,k) = rows(i)%patch(l)%point
        patches%lever_j(:,k) = rows(i)%patch(l)%lever_j
        patches%anchor(:,k) = rows(i)%patch(l)%anchor
        patches%offset(k) = rows(i)%patch(l)%offset
      end do
    end do
    !$omp end parallel do
    call move_alloc(rows, patches%work)
  end subroutine rebuild_patches

  ! Each worker has private candidate and hash buffers for all rows it visits.
  ! A dynamic schedule balances empty rows and expensive asperity refinements.
  subroutine search_rows(bodies, shapes, shape_id, domain, settings, dt, rot, bound, cells, old, rows)
    type(particles_t), intent(in) :: bodies
    type(levelset_shape_t), intent(in) :: shapes(:)
    integer, intent(in) :: shape_id(:)
    type(domain_t), intent(in) :: domain
    type(levelset_settings_t), intent(in) :: settings
    ! Expose the fixed 3 x 3 blocks to the compiler. These rotations are
    ! applied in both directions at every trial point of the minimisation.
    real(dp), intent(in) :: dt, rot(3,3,size(bodies%id)), bound(size(bodies%id))
    type(cells_t), intent(in) :: cells
    type(patches_t), intent(in) :: old
    type(search_row_t), target, intent(inout) :: rows(:)
    type(search_row_t), pointer :: row
    integer, parameter :: direct_limit = 48
    real(dp), allocatable :: cand(:,:), depth(:), found(:,:), found_depth(:), found_normal(:,:)
    integer, allocatable :: bucket_head(:), bucket_next(:), partner(:), grown(:), label(:)
    integer :: nbucket, offsets(3,27), ox, oy, oz, ncand
    real(dp) :: s(3), cutoff, wheel_rot(3,3), cosine, sine, wheel_search
    integer :: i, j, k, shift(3), nold, neighbors(27), count_cells, cell_id, count_pairs, slot
    integer(i64) :: key(3)
    logical :: lists

    k = 0
    do oz = -1, 1
      do oy = -1, 1
        do ox = -1, 1
          k = k+1
          offsets(:,k) = [ox, oy, oz]
        end do
      end do
    end do
    wheel_search = settings%wheel_margin()
    if (domain%wheel%enabled) then
      cosine = cos(domain%wheel%angle)
      sine = sin(domain%wheel%angle)
      wheel_rot(:,1) = [cosine, 0.0_dp, -sine]
      wheel_rot(:,2) = [0.0_dp, 1.0_dp, 0.0_dp]
      wheel_rot(:,3) = [sine, 0.0_dp, cosine]
    end if
    lists = settings%list_skin > 0
    allocate(cand(3,128), depth(128), partner(32), found(3,144), found_depth(144), label(144))
    allocate(found_normal(3,144))
    allocate(bucket_head(0:255), bucket_next(128))
    !$omp do schedule(dynamic,1)
    do i = 1, size(rows)
      row => rows(i)
      nold = row%nlist
      row%nlist = 0
      row%n = 0
      row%late = 0
      row%off_grid = 0
      row%lists_kept = 0
      row%lists_built = 0
      row%max_offset = 0
      row%max_overlap = 0
      if (domain%floor%enabled) then
        if (plane_distance(domain%floor, bodies%position(:,i)) <= bound(i)+settings%search_margin*bodies%radius(i)) &
          call find_patches(i, 0, [0.0_dp, 0.0_dp, 0.0_dp], [0, 0, 0], [0_i64, 0_i64, 0_i64])
      end if
      row%inside_wheel = .false.
      if (domain%wheel%enabled) call find_wheel(i)
      if (.not. allocated(cells%head)) then
        do j = i+1, size(rows)
          call minimum_image(bodies, domain, i, j, s, shift, key)
          cutoff = bound(i)+bound(j)+settings%search_margin*min(bodies%radius(i), bodies%radius(j))
          if (any(abs(s) > cutoff)) cycle
          if (sum(s**2) <= cutoff**2) call find_patches(i, j, s, shift, key)
        end do
        cycle
      end if
      ! Keep only actual bounding-sphere hits and sort those small rows by j.
      ! The order must match the direct search even at a periodic seam.
      count_pairs = 0
      call neighbor_cells(cells, domain, i, neighbors, count_cells)
      do cell_id = 1, count_cells
        j = cells%head(neighbors(cell_id))
        do while (j > i)
          call minimum_image(bodies, domain, i, j, s, shift, key)
          cutoff = bound(i)+bound(j)+settings%search_margin*min(bodies%radius(i), bodies%radius(j))
          if (sum(s**2) <= cutoff**2) then
            if (count_pairs == size(partner)) then
              allocate(grown(2*count_pairs))
              grown(:count_pairs) = partner
              call move_alloc(grown, partner)
            end if
            slot = count_pairs+1
            do while (slot > 1)
              if (partner(slot-1) < j) exit
              partner(slot) = partner(slot-1)
              slot = slot-1
            end do
            partner(slot) = j
            count_pairs = count_pairs+1
          end if
          j = cells%next(j)
        end do
      end do
      do slot = 1, count_pairs
        j = partner(slot)
        call minimum_image(bodies, domain, i, j, s, shift, key)
        call find_patches(i, j, s, shift, key)
      end do
    end do
    !$omp end do
  contains
    subroutine find_wheel(i)
      integer, intent(in) :: i
      integer :: part, image(3)
      real(dp) :: reach, distance, normal(3), centre(3)
      logical :: active
      reach = bound(i)+wheel_search*bodies%radius(i)
      if (.not. wheel_near(domain%wheel, domain%lengths, domain%periodic, bodies%position(:,i), reach)) return
      do part = 1, wheel_parts(domain%wheel)
        call wheel_part_geometry(domain%wheel, domain%lengths, domain%periodic, part, bodies%position(:,i), &
          distance, normal, image, active)
        if (distance <= 0) then
          row%inside_wheel = .true.
          return
        end if
        ! The closest point to the centre may be hidden even when a local
        ! minimum under an asperity is exposed. Test visibility after refinement.
        if (distance >= reach) cycle
        centre = domain%wheel%center-bodies%position(:,i)+real(image,dp)*domain%lengths
        call find_patches(i, -part, centre, image, [0_i64, 0_i64, 0_i64])
      end do
    end subroutine

    ! Candidates against body j (image at separation s), floor (0) or wheel (<0).
    subroutine find_patches(i, j, s, shift, key)
      integer, intent(in) :: i, j, shift(3)
      real(dp), intent(in) :: s(3)
      integer(i64), intent(in) :: key(3)
      real(dp) :: eps, link, near, merge, x(3), xa(3), point(3), normal(3), overlap, pa, pb, ga(3), gb(3), skin
      real(dp) :: moved_i, moved_j, lip_i, lip_j
      integer :: c, d, m, l, k, nfound, o, cell(3), li
      logical :: seed, changed, ok
      eps = settings%search_margin*bodies%radius(i)
      if (j < 0) eps = wheel_search*bodies%radius(i)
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
      ! The wheel contributes no samples of its own. Keep more starting
      ! points so a neighbouring peak cannot hide the onset of contact.
      if (j < 0) then
        near = 0.5_dp*near
      else
        near = 1.5_dp*near
      end if
      ncand = 0
      skin = settings%list_skin*bodies%radius(i)
      if (j > 0) skin = settings%list_skin*min(bodies%radius(i), bodies%radius(j))
      if (lists .and. list_usable(i, j, eps, skin)) then
        li = take_list(j, key)
        if (current(row%list(li), i, j, s, skin, moved_i, moved_j)) then
          row%lists_kept = row%lists_kept+1
        else
          call build_list(row%list(li), i, j, s, eps, skin)
          row%lists_built = row%lists_built+1
          moved_i = 0
          moved_j = 0
        end if
        if (row%list(li)%n == 0) return
        ! Largest drop of a listed node's sampled distance since the list was built.
        lip_i = shapes(shape_id(i))%lipschitz
        lip_j = 1
        if (j > 0) lip_j = shapes(shape_id(j))%lipschitz
        associate(list => row%list(li))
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
      if (ncand+16 > size(found_depth)) then
        deallocate(found, found_depth, found_normal, label)
        allocate(found_normal(3,2*ncand+16))
        allocate(found(3,2*ncand+16), found_depth(2*ncand+16), label(2*ncand+16))
      end if
      ! Most grazing contacts have so few nodes that checking them directly
      ! costs less than constructing and probing 27 hash buckets per node.
      if (ncand > direct_limit) call hash_candidates(near)
      nfound = 0
      ! Previous contacts of this pair first (they move little per step), then the nodes.
      if (allocated(old%row)) then
        if (i < size(old%row)) then
          do k = old%row(i), old%row(i+1)-1
            if (old%item(k)%j /= j) cycle
            if (any(old%item(k)%key /= key)) cycle
            if (nfound == ncand+16) exit
            x = bodies%radius(i)*matmul(rot(:,:,i), old%anchor(:,k))
            call refine(i, j, s, x, pa, ga, pb, gb, ok)
            if (ok) then
              call keep(nfound, merge, x, -(pa+pb), patch_normal(j, ga, gb))
            else
              row%off_grid = row%off_grid+1
            end if
          end do
        end if
      end if
      ! Every candidate deeper than its neighbours seeds a refinement, so that each local
      ! minimum of phi_i + phi_other (each touching asperity) is a contact of its own.
      do c = 1, ncand
        seed = .true.
        if (ncand <= direct_limit) then
          do d = 1, ncand
            if (depth(d) < depth(c) .or. (depth(d) == depth(c) .and. d < c)) then
              if (sum((cand(:,d)-cand(:,c))**2) < near**2) then
                seed = .false.
                exit
              end if
            end if
          end do
        else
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
        end if
        if (.not. seed) cycle
        ! Seeds next to a contact already found are refined too: an asperity beside a
        ! shallower contact is a minimum of its own (the same minimum is merged by keep).
        if (nfound == ncand+16) exit
        x = cand(:,c)
        call refine(i, j, s, x, pa, ga, pb, gb, ok)
        if (ok) then
          call keep(nfound, merge, x, -(pa+pb), patch_normal(j, ga, gb))
        else
          row%off_grid = row%off_grid+1
        end if
      end do
      if (nfound == 0) return
      ! Constant adhesion: contacts of this pair closer than link (single linkage) share one
      ! pull-off force, as proxy contacts of rigid clumps do.
      label(:nfound) = [(m, m = 1, nfound)]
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
        normal = found_normal(:,m)
        if (norm2(normal) <= epsilon(1.0_dp)) normal = domain%floor%normal
        normal = normal/norm2(normal)
        overlap = max(found_depth(m), tiny(1.0_dp))
        if (j < 0) call wheel_depth(i, point, normal, overlap)
        ! Floor refinement gives the middle of the overlap. Wheel refinement
        ! already returns the point on the wall, including on sharp edges.
        if (j == 0) point = point+0.5_dp*overlap*normal
        xa = matmul(transpose(rot(:,:,i)), point)/bodies%radius(i)
        ! Spring history follows a contact only while its point moves little on body i: when the
        ! contact jumps elsewhere the spring restarts (dissipative, never an energy gain).
        call append_patch(i, j, shift, key, point, point-s, xa, normal, overlap, 0.25_dp*link/bodies%radius(i))
        row%patch(row%n)%item%adhesion_scale = 1.0_dp/real(count(label(:nfound) == label(m)), dp)
      end do
    end subroutine

    ! The final spline evaluation in refine already has both gradients.
    pure function patch_normal(j, ga, gb) result(normal)
      integer, intent(in) :: j
      real(dp), intent(in) :: ga(3), gb(3)
      real(dp) :: normal(3)
      normal = gb
      if (j > 0) normal = gb-ga
    end function

    ! Add a refined minimum with positive overlap; minima closer than merge are one contact.
    subroutine keep(nfound, merge, x, overlap, normal)
      integer, intent(inout) :: nfound
      real(dp), intent(in) :: merge, x(3), overlap, normal(3)
      integer :: q
      if (overlap <= 0) return
      do q = 1, nfound
        if (sum((found(:,q)-x)**2) < merge**2) then
          if (overlap > found_depth(q)) then
            found(:,q) = x
            found_depth(q) = overlap
            found_normal(:,q) = normal
          end if
          return
        end if
      end do
      nfound = nfound+1
      found(:,nfound) = x
      found_depth(nfound) = overlap
      found_normal(:,nfound) = normal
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
      else if (q < 0) then
        t = -oq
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
          value = wall_phi(p, q, x, t)
        end if
      end associate
    end subroutine

    ! A list may skip nodes only if every point outside the other grid is beyond the list
    ! threshold (the sampled phi drops to the grid edge there).
    logical function list_usable(i, j, eps, skin) result(usable)
      integer, intent(in) :: i, j
      real(dp), intent(in) :: eps, skin
      usable = .true.
      if (j <= 0) return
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

    ! Slots 1:row%nlist belong to the current step. In the common case
    ! the next pair is unchanged and even the list metadata stays in place.
    integer function take_list(j, key) result(li)
      integer, intent(in) :: j
      integer(i64), intent(in) :: key(3)
      integer :: k
      type(node_list_t) :: tmp
      if (.not. allocated(row%list)) allocate(row%list(4))
      row%nlist = row%nlist+1
      li = row%nlist
      do k = li, nold
        if (row%list(k)%j /= j .or. any(row%list(k)%key /= key)) cycle
        if (k /= li) then
          call move_list(row%list(li), tmp)
          call move_list(row%list(k), row%list(li))
          call move_list(tmp, row%list(k))
        end if
        return
      end do
      ! Keep a displaced old pair available for subsequent lookups.
      if (nold == size(row%list)) call grow_lists()
      nold = nold+1
      if (li < nold) call move_list(row%list(li), row%list(nold))
      row%list(li)%valid = .false.
      row%list(li)%j = j
      row%list(li)%key = key
    end function

    subroutine grow_lists()
      type(node_list_t), allocatable :: grown(:)
      integer :: k
      allocate(grown(2*size(row%list)))
      do k = 1, nold
        call move_list(row%list(k), grown(k))
      end do
      call move_alloc(grown, row%list)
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

    ! For a change A of relative rotation the two nonzero singular values
    ! are equal. A row-sum bound on A^T A is tighter than the Frobenius norm
    ! for such a matrix and also holds for imperfectly normalised poses.
    pure real(dp) function rotation_bound(a)
      real(dp), intent(in) :: a(3,3)
      real(dp) :: xy, yz, xz, r(3)
      xy = abs(dot_product(a(:,1), a(:,2)))
      yz = abs(dot_product(a(:,2), a(:,3)))
      xz = abs(dot_product(a(:,1), a(:,3)))
      r = sum(a*a, dim=1)+[xy+xz, xy+yz, yz+xz]
      rotation_bound = sqrt(maxval(r))
    end function

    ! True while no node of the pair has moved more than skin + spare relative to the other surface,
    ! since the list was built. A node of i at r_i n in i's frame sits at
    ! R_j^T (R_i r_i n - s) in j's (world units); its displacement is at most
    ! |R_j^T R_i - R_j0^T R_i0| r_i bound_i + |R_j^T s - R_j0^T s0| (operator norm), and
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
        turn = rotation_bound(matmul(transpose(rot(:,:,j)), rot(:,:,i))-list%relative)
        moved_i = turn*bound(i) &
          +norm2(matmul(transpose(rot(:,:,j)), s)-list%shift_i)
        if (moved_i > skin+list%spare) return
        moved_j = turn*bound(j) &
          +norm2(matmul(transpose(rot(:,:,i)), s)-list%shift_j)
        if (moved_j > skin+list%spare) return
      else if (j < 0) then
        ! Rotation about y leaves the rim's distance unchanged. Plates turn
        ! with the wheel, so compare poses in the co-rotating frame.
        if (j == -1) then
          moved_i = rotation_bound(rot(:,:,i)-list%relative)*bound(i)+norm2(s-list%shift_i)
        else
          moved_i = rotation_bound(matmul(transpose(wheel_rot), rot(:,:,i))-list%relative)*bound(i) &
            +norm2(matmul(transpose(wheel_rot), s)-list%shift_i)
        end if
        if (moved_i > skin+list%spare) return
      else
        moved_i = abs(plane_distance(domain%floor, bodies%position(:,i))-list%height) &
          +norm2(matmul(transpose(rot(:,:,i)), domain%floor%normal) &
          -list%shift_i)*bodies%radius(i)*shapes(shape_id(i))%bound
        if (moved_i > skin+list%spare) return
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
      list%spare = bodies%radius(i)
      list%j = j
      list%id_i = bodies%id(i)
      list%id_j = 0
      list%height = 0
      list%n = 0
      if (j > 0) then
        list%id_j = bodies%id(j)
        list%relative = matmul(transpose(rot(:,:,j)), rot(:,:,i))
        list%shift_i = matmul(transpose(rot(:,:,j)), s)
        list%shift_j = matmul(transpose(rot(:,:,i)), s)
      else if (j == -1) then
        list%relative = rot(:,:,i)
        list%shift_i = s
      else if (j < 0) then
        list%relative = matmul(transpose(wheel_rot), rot(:,:,i))
        list%shift_i = matmul(transpose(wheel_rot), s)
      else
        list%shift_i = matmul(transpose(rot(:,:,i)), domain%floor%normal)
        list%height = plane_distance(domain%floor, bodies%position(:,i))
      end if
      call gather(list, i, [0.0_dp, 0.0_dp, 0.0_dp], j, s, list_limit(j, eps, skin))
      list%n_i = list%n
      if (j > 0) call gather(list, j, s, i, [0.0_dp, 0.0_dp, 0.0_dp], list_limit(i, eps, skin))
      ! For populated lists keep the usual limit on the distance change of
      ! listed nodes. Empty lists only have to guard the rejected regions.
      if (list%n > 0) list%spare = 0
    end subroutine

    ! Append, in collect's order, the nodes of p whose sampled distance to q is below limit.
    ! For each rejected region keep its lower distance bound. A node cannot
    ! reach the candidate margin until the pose changes by at least
    ! (lower_bound - eps) / Lipschitz. The list limit already covers skin.
    subroutine gather(list, p, op, q, oq, limit)
      type(node_list_t), intent(inout) :: list
      integer, intent(in) :: p, q
      real(dp), intent(in) :: op(3), oq(3), limit
      real(dp) :: m(3,3), t(3), value, x(3), rq, slack, lq, lower
      integer :: g, gc, c, k, node
      integer, allocatable :: grown(:)
      real(dp), allocatable :: grown_value(:)
      call side_frame(p, op, q, oq, limit, m, t, rq, slack)
      lower = huge(1.0_dp)
      lq = 1
      if (q > 0) lq = shapes(shape_id(q))%lipschitz
      associate(sp => shapes(shape_id(p)))
        do g = 1, sp%ngroup
          if (beyond(p, q, op, m, t, rq, lq, limit, lower, sp%group_center(:,g), sp%group_radius(g))) cycle
          do gc = sp%group_start(g), sp%group_start(g+1)-1
          c = sp%group_cluster(gc)
          if (beyond(p, q, op, m, t, rq, lq, limit, lower, sp%cluster_center(:,c), sp%cluster_radius(c))) cycle
          do k = sp%cluster_start(c), sp%cluster_start(c+1)-1
            node = sp%cluster_node(k)
            call node_distance(p, op, q, m, t, rq, node, limit, value, x)
            if (value >= limit) then
              lower = min(lower, value)
              cycle
            end if
            if (.not. allocated(list%node)) allocate(list%node(32), list%value(32))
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
      list%spare = min(list%spare, (lower-limit)/(lq*(1+1e-6_dp)))
    end subroutine

    ! Reject a whole cell when it cannot pass the bounding-sphere test in
    ! far(), or the Lipschitz lower bound rules out a candidate. Cell centres
    ! are means of nodes or clusters, so the same pose bound applies to them.
    logical function beyond(p, q, op, m, t, rq, lq, limit, lower, centre, radius)
      integer, intent(in) :: p, q
      real(dp), intent(in) :: op(3), m(3,3), t(3), rq, lq, limit, centre(3), radius
      real(dp), intent(inout) :: lower
      real(dp) :: phi, coord(3), gap, cell_radius
      cell_radius = bodies%radius(p)*radius
      if (q > 0) then
        coord = matmul(m, centre)+t
        gap = rq*sqrt(sum(coord**2))-(bound(q)+cell_radius)*(1+1e-12_dp)
        if (gap < limit) then
          call levelset_sample(shapes(shape_id(q)), coord, phi)
          gap = rq*phi-lq*cell_radius
        end if
      else
        gap = wall_phi(p, q, op+bodies%radius(p)*matmul(rot(:,:,p), centre), t)-cell_radius
      end if
      beyond = gap >= limit
      if (beyond) lower = min(lower, gap)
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
        far = wall_phi(p, q, world, t) > rp*radius+eps
      end if
    end function

    ! Analytic walls are 1-Lipschitz. An inactive face participates in
    ! screening too, so its activation never invalidates a list.
    real(dp) function wall_phi(p, q, x, t)
      integer, intent(in) :: p, q
      real(dp), intent(in) :: x(3), t(3)
      real(dp) :: normal(3)
      logical :: active
      if (q == 0) then
        wall_phi = floor_phi(p, x)
      else
        call wheel_part_offset(domain%wheel, -q, x+t, wall_phi, normal, active)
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
      if (size(bucket_head) < nbucket) then
        deallocate(bucket_head, bucket_next)
        allocate(bucket_head(0:nbucket-1), bucket_next(nbucket/2))
      end if
      bucket_head(:nbucket-1) = 0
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
    ! inside: x lies where both grids hold the B-spline field.
    subroutine evaluate_pair(i, j, s, x, pa, ga, pb, gb, inside)
      integer, intent(in) :: i, j
      real(dp), intent(in) :: s(3), x(3)
      real(dp), intent(out) :: pa, ga(3), pb, gb(3)
      logical, intent(out) :: inside
      real(dp) :: g(3), q(3)
      logical :: other_inside
      q = matmul(transpose(rot(:,:,i)), x)/bodies%radius(i)
      call levelset_smooth(shapes(shape_id(i)), q, pa, g, inside)
      pa = bodies%radius(i)*pa
      ga = matmul(rot(:,:,i), g)
      if (j > 0) then
        q = matmul(transpose(rot(:,:,j)), x-s)/bodies%radius(j)
        call levelset_smooth(shapes(shape_id(j)), q, pb, g, other_inside)
        inside = inside .and. other_inside
        pb = bodies%radius(j)*pb
        gb = matmul(rot(:,:,j), g)
      else
        pb = floor_phi(i, x)
        gb = domain%floor%normal
      end if
    end subroutine

    ! Minimise grain phi on one convex wheel part. A projected gradient
    ! step finds the closest point of the cylinder or box to x-alpha*grad.
    ! At a sharp edge the projection supplies a normal in the normal cone,
    ! where differentiating the wall distance at x itself would be ambiguous.
    subroutine refine_wheel(i, part, s, x, phi, grad, normal, ok)
      integer, intent(in) :: i, part
      real(dp), intent(in) :: s(3)
      real(dp), intent(inout) :: x(3)
      real(dp), intent(out) :: phi, grad(3), normal(3)
      logical, intent(out) :: ok
      real(dp), parameter :: cosine_tolerance = 1e-8_dp
      real(dp) :: r, alpha, distance, q(3), g(3), trial(3), nt(3), pt, gt(3), dx(3), curvature
      integer :: iteration, back
      logical :: active, exposed, accepted, inside
      r = bodies%radius(i)
      call wheel_part_offset(domain%wheel, part, x-s, distance, normal, active)
      x = x-distance*normal
      q = matmul(transpose(rot(:,:,i)), x)/r
      call levelset_smooth(shapes(shape_id(i)), q, phi, g, ok)
      if (.not. ok) return
      phi = r*phi
      grad = matmul(rot(:,:,i), g)
      alpha = r
      ! Nearly flat ridges may need more than a hundred projected steps.
      iterations: do iteration = 1, 250
        accepted = .false.
        do back = 1, 12
          trial = x-alpha*grad
          call wheel_part_offset(domain%wheel, part, trial-s, distance, nt, exposed)
          if (distance <= 0) exit
          trial = trial-distance*nt
          dx = trial-x
          if (norm2(dx) < 1e-8_dp*alpha) then
            normal = nt
            active = exposed
            exit iterations
          end if
          q = matmul(transpose(rot(:,:,i)), trial)/r
          call levelset_smooth(shapes(shape_id(i)), q, pt, g, inside)
          if (inside) then
            pt = r*pt
            if (pt < phi+1e-4_dp*dot_product(grad, dx)) then
              gt = matmul(rot(:,:,i), g)
              curvature = dot_product(dx, gt-grad)
              if (curvature > 0) alpha = min(2*r, max(1e-4_dp*r, dot_product(dx, dx)/curvature))
              x = trial
              phi = pt
              grad = gt
              normal = nt
              active = exposed
              accepted = .true.
              exit
            end if
          end if
          alpha = 0.5_dp*alpha
        end do
        if (.not. accepted) exit
      end do iterations
      ! Only the exposed, opposing surface can support a reaction.
      if (part == 1 .and. normal(2) == 0) then
        if (under_grouser(domain%wheel, x-s)) active = .false.
      end if
      ! A step limit or failed line search can leave many starts on the
      ! slope of one minimum. At a stationary point the negative gradient
      ! must align with the projection normal, also at edges and corners.
      if (.not. active) phi = 0
      if (phi < 0) then
        if (dot_product(grad, normal) >= -(1-cosine_tolerance)*norm2(grad)) phi = 0
      end if
    end subroutine

    ! A spline interpolating a distance field need not have unit gradient.
    ! Measure the actual distance to its zero surface along the wall normal.
    ! Newton steps must stay local to the initial depth and within the spline.
    ! Retain the signed-distance estimate if no local outward root is resolved.
    subroutine wheel_depth(i, point, normal, overlap)
      integer, intent(in) :: i
      real(dp), intent(in) :: point(3), normal(3)
      real(dp), intent(inout) :: overlap
      real(dp) :: q(3), direction(3), r, depth, phi, g(3), slope
      integer :: iteration
      logical :: inside
      r = bodies%radius(i)
      direction = -matmul(transpose(rot(:,:,i)), normal)
      depth = overlap/r
      associate (shape => shapes(shape_id(i)))
        do iteration = 1, 4
          q = matmul(transpose(rot(:,:,i)), point)/r+depth*direction
          call levelset_smooth(shape, q, phi, g, inside)
          if (.not. inside) return
          if (abs(phi) <= 1e-10_dp) then
            overlap = r*depth
            return
          end if
          slope = dot_product(g, direction)
          if (slope <= epsilon(1.0_dp)) return
          depth = depth-phi/slope
          if (depth <= 0 .or. abs(depth-overlap/r) > shape%pitch) return
        end do
      end associate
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
      if (j < 0) then
        pb = 0
        call refine_wheel(i, -j, s, x, pa, ga, gb, ok)
        return
      end if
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
      type(patch_t), allocatable :: larger(:)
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
      else if (allocated(old%row) .and. (j >= 0 .or. dt > 0)) then
        ! A new contact deeper than twice the normal approach in one step was missed before:
        ! its force starts from that overlap. (Contacts of the first call, as given, have none.)
        approach = bodies%velocity(:,i)+cross(bodies%omega(:,i), point)
        if (j > 0) approach = approach-bodies%velocity(:,j)-cross(bodies%omega(:,j), lever_j)
        if (j < 0) approach = approach-wheel_surface_velocity(domain%wheel, lever_j, .false.)
        offset = max(0.0_dp, overlap-2*abs(dot_product(approach, normal))*dt)
        if (offset > 0) then
          row%late = row%late+1
          row%max_offset = max(row%max_offset, offset/d)
        end if
      end if
      if (.not. allocated(row%patch)) allocate(row%patch(4))
      if (row%n == size(row%patch)) then
        allocate(larger(2*row%n))
        larger(:row%n) = row%patch
        call move_alloc(larger, row%patch)
      end if
      row%n = row%n+1
      associate (patch => row%patch(row%n))
        patch%item = entry
        patch%point = point
        patch%lever_j = lever_j
        patch%anchor = anchor
        patch%offset = offset
      end associate
      row%max_overlap = max(row%max_overlap, overlap/d)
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
