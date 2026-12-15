! SPDX-License-Identifier: MPL-2.0
! Experimental rigid clumps: contact proxies reuse the sphere contact law;
! original mesh volume and principal inertia define each rigid body.
! Level-set bodies (GRAINLS1 shape files) share the integrator, deposition and
! vibration; their contacts are patches found on the surface (grain_levelset).
module grain_clump_simulator
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use grain_kinds, only: dp,i64,pi
  use grain_config, only: config_t
  use grain_particles, only: particles_t,initialize_particles
  use grain_contact_types, only: contacts_t
  use grain_contact_force, only: update_forces,contact_model_t
  use grain_domain, only: domain_t,wrap_particles,minimum_image
  use grain_deposition, only: deposition_t,deposition_state_t,initialize_deposition,insert_rain,uniform,check_settling
  use grain_rigid, only: clump_shape_t,read_clump,rotation_matrix,rigid_omega,rigid_drift
  use grain_vectors, only: cross
  use grain_parallel, only: worker_count
  use grain_cells, only: refresh_bead_pairs
  use grain_io, only: diagnostics_file_t,wheel_file_t,write_particles_csv,write_contacts_csv,write_summary
  use grain_checkpoint, only: write_snapshot, write_rigid_checkpoint, read_rigid_checkpoint, checkpoint_shape_identity
  use grain_vibration, only: box_motion,vibration_end
  use grain_levelset, only: levelset_shape_t,levelset_settings_t,patches_t,is_levelset_file,read_levelset, &
    levelset_forces,write_patches_csv
  use grain_wheel, only: place_wheel,begin_wheel_step,end_wheel_step,wheel_reaction,sample_wheel, &
    wheel_floor_clearance,wheel_outer_radius
  implicit none
  private
  public :: run_clumps
  ! Largest body count for the n**2 body-pair contact mask (see rebuild_proxies).
  integer, parameter :: mask_bodies = 1000
contains
  subroutine run_clumps(cfg,error)
    type(config_t), intent(in) :: cfg
    character(len=:), allocatable, intent(out) :: error
    type(clump_shape_t), allocatable :: shapes(:)
    integer, allocatable :: shape_id(:),first_bead(:)
    type(particles_t) :: bodies,beads
    type(contacts_t) :: contacts
    type(deposition_t) :: source
    type(deposition_state_t) :: state
    type(domain_t) :: contact_domain
    real(dp), allocatable :: momentum(:,:),principal(:,:),offset(:,:),vhalf(:,:),lhalf(:,:),vh(:,:),wh(:,:)
    real(dp), allocatable :: grown(:,:), bead_reference(:,:)
    real(dp) :: r(3,3),u1,u2,u3,kinetic,translation,rotation,overlap,residual,weight,scale,bound
    ! Box-frame vibration as for spheres: coordinates follow the floor and every body
    ! feels -m*a_box at its centre of mass (no torque in a non-rotating frame).
    real(dp) :: gravity_now(3),box_x(3),box_v(3),box_a(3),ready_time
    ! Active contact model: adhesion stays off until settle_then_adhere switches it on.
    type(contact_model_t) :: model
    type(diagnostics_file_t) :: diagnostics
    ! The wheel acts on the beads like on spheres; contact_domain carries its state.
    type(wheel_file_t) :: wheel_file
    logical :: wheel, wheel_restored
    real(dp) :: largest_bead
    integer :: n,i,a,k,j,axis,h,ns,ntotal
    integer(i64) :: completed
    integer(i64), allocatable :: shape_identity(:,:)
    logical :: generated, restarting, checkpointing
    character(len=:), allocatable :: status
    type(levelset_shape_t), allocatable :: lshapes(:)
    type(levelset_settings_t) :: lset
    type(patches_t) :: patches
    logical :: levelset
    character(len=:), allocatable :: path

    if (cfg%contact%rolling /= 'none') then
      error='Rigid clumps currently require rolling.model="none" (the shape resists rolling).'
      return
    end if
    ! JKR pull-off scales with the contact radius, i.e. with the proxy-sphere size.
    if (cfg%contact%adhesion%model == 'jkr') then
      error='Rigid clumps support adhesion.model="constant" only, not JKR.'
      return
    end if
    if (cfg%contact%tangential /= 'mindlin') then
      error='Rigid clumps currently require contact.tangential="mindlin".'
      return
    end if
    if (cfg%deposition%kinetic_scope /= 'total') then
      error='Rigid clumps require deposition.kinetic_scope="total".'
      return
    end if
    ns=max(1,size(cfg%shape_files))
    wheel = cfg%domain%wheel%enabled
    wheel_restored = .false.
    restarting = len(cfg%restart_file) > 0
    checkpointing = len(cfg%checkpoint_file) > 0
    if (restarting .or. checkpointing) allocate(shape_identity(2,ns))
    allocate(shapes(ns),lshapes(ns))
    do h=1,ns
      if (size(cfg%shape_files)>0) then
        path=trim(cfg%shape_files(h))
      else
        path=cfg%shape_file
      end if
      if (checkpointing) then
        if (path == cfg%checkpoint_file .or. path == cfg%checkpoint_file//'.tmp') then
          error='checkpoint.file must differ from the input shape files.'
          return
        end if
      end if
      if (h==1) levelset=is_levelset_file(path)
      ! Level-set contacts sample surface nodes against a static floor with cached
      ! node lists; a moving wheel would need its own node search and wall velocity.
      if (levelset .and. wheel) then
        error='[wheel] supports spheres and sphere clumps (GRAINCLUMP1); level-set bodies are not implemented.'
        return
      end if
      if (is_levelset_file(path) .neqv. levelset) then
        error='Do not mix level-set (GRAINLS1) and clump (GRAINCLUMP1) shapes in one run.'
        return
      end if
      if (levelset) then
        ! The integrator and deposition read volume, inertia and bound from the clump record.
        call read_levelset(path,lshapes(h),error)
        if (allocated(error)) return
        shapes(h)%volume=lshapes(h)%volume
        shapes(h)%inertia=lshapes(h)%inertia
        shapes(h)%bound=lshapes(h)%bound
      else
        call read_clump(path,shapes(h),error)
      end if
      if (allocated(error)) return
      if (allocated(shape_identity)) then
        call checkpoint_shape_identity(path,shape_identity(:,h),error)
        if (allocated(error)) return
      end if
    end do
    if (checkpointing) then
      if (cfg%checkpoint_file == cfg%particles_file//'.shapes.csv' .or. &
          (.not. levelset .and. cfg%checkpoint_file == cfg%particles_file//'.beads.csv')) then
        error='checkpoint.file must differ from the rigid body output files.'
        return
      end if
    end if
    if (levelset .and. cfg%contact%adhesion%clump_merge_given) then
      error='adhesion.clump_merge_ratio applies to sphere-proxy clumps; level-set patches use levelset.patch_ratio.'
      return
    end if
    if (.not. levelset .and. cfg%levelset_given) then
      error='[levelset] requires level-set (GRAINLS1) shape files.'
      return
    end if

    lset=levelset_settings_t(cfg%levelset_patch_ratio,cfg%levelset_contact_radius_ratio,cfg%levelset_search_margin, &
      cfg%levelset_list_skin)
    bound=maxval(shapes%bound)
    ntotal=size(cfg%radii)
    if (cfg%deposition%mode/='explicit') ntotal=cfg%deposition%count
    allocate(shape_id(ntotal))
    if (size(cfg%shape_ids)>0) then
      if (size(cfg%shape_ids)/=ntotal) then
        error='particles.shape_ids must have one ID per requested particle.'
        return
      end if
      shape_id=cfg%shape_ids
    else
      shape_id=[(1+modulo(i-1,ns),i=1,ntotal)]
    end if
    do axis=1,3
      if (.not. cfg%domain%periodic(axis)) cycle
      scale=cfg%radius
      if (cfg%deposition%distribution /= 'fixed') scale=cfg%deposition%radius_max
      if (size(cfg%radii)>0) scale=maxval(cfg%radii)
      if (4*bound*scale >= cfg%domain%lengths(axis)) then
        error='Periodic clump domains must exceed four maximum bounding radii.'
        return
      end if
    end do
    if (wheel) then
      ! One wheel image per bead, as for spheres: the largest bead sets the envelope.
      scale=cfg%radius
      if (size(cfg%radii)>0) scale=maxval(cfg%radii)
      largest_bead=0
      do h=1,ns
        largest_bead=max(largest_bead,maxval(shapes(h)%radius))
      end do
      largest_bead=largest_bead*scale
      if (cfg%domain%periodic(1) .and. cfg%domain%lengths(1) <= &
          2*wheel_outer_radius(cfg%domain%wheel)+4*largest_bead) then
        error='domain.lengths x must exceed the wheel diameter including grousers plus four bead radii.'
        return
      end if
      if (cfg%domain%periodic(2) .and. cfg%domain%wheel%width > 0 .and. &
          cfg%domain%lengths(2) <= cfg%domain%wheel%width+4*largest_bead) then
        error='domain.lengths y must exceed wheel.width plus four bead radii.'
        return
      end if
    end if
    contact_domain=cfg%domain
    contact_domain%gravity=0
    if (wheel) call place_wheel(contact_domain%wheel,cfg%domain%lengths,cfg%domain%periodic)
    generated=cfg%deposition%mode /= 'explicit'
    source=cfg%deposition
    source%radius_min=source%radius_min*bound
    source%radius_max=source%radius_max*bound
    source%radius_std=source%radius_std*bound
    if (allocated(source%radius_edges)) source%radius_edges=source%radius_edges*bound
    completed=0
    if (restarting) then
      if (levelset) then
        call read_rigid_checkpoint(cfg%restart_file,cfg%signature,max(1,shapes(shape_id)%n),completed,bodies, &
          momentum,state,shape_identity,contacts,error,patches)
      else if (wheel) then
        call read_rigid_checkpoint(cfg%restart_file,cfg%signature,shapes(shape_id)%n,completed,bodies, &
          momentum,state,shape_identity,contacts,error,wheel=contact_domain%wheel, &
          wheel_signature=cfg%wheel_signature,wheel_found=wheel_restored)
      else
        call read_rigid_checkpoint(cfg%restart_file,cfg%signature,shapes(shape_id)%n,completed,bodies, &
          momentum,state,shape_identity,contacts,error)
      end if
      if (.not. allocated(error)) then
        if (completed > cfg%steps) error='run.steps is earlier than the checkpoint step.'
      end if
      if (.not. allocated(error)) then
        n=size(bodies%id)
        if ((source%mode /= 'rain' .and. n /= ntotal) .or. (generated .and. state%inserted /= n)) &
          error='Rigid checkpoint particle count does not match the deposition state.'
      end if
      if (allocated(error)) then
        if (cfg%resuming) error='checkpoint.resume = "auto" cannot continue from '//cfg%restart_file// &
          ' (left unchanged; move it away to start over): '//error
        return
      end if
      if (cfg%resuming) print '(3a,i0)', 'Resuming from ', cfg%checkpoint_file, ' at step ', completed
      ! Recover shape-dependent properties without drawing new orientations
      ! or reconstructing angular momentum from the rounded angular velocity.
      call setup_bodies(n+1)
    else if (generated) then
      call initialize_deposition(source,cfg%domain,cfg%radius*bound,cfg%density,bodies,state)
      bodies%radius=bodies%radius/bound
    else
      call initialize_particles(bodies,cfg%radius,cfg%density,cfg%positions,cfg%velocities, &
        cfg%angular_velocities,cfg%orientations)
      bodies%radius=cfg%radii
    end if
    n=size(bodies%id)
    if (.not. restarting) then
      allocate(momentum(3,n),source=0.0_dp)
      call setup_bodies(1)
    end if
    model=cfg%contact
    if (.not. state%adhesion_active) model%adhesion%model='none'
    call rebuild_proxies()
    if (allocated(error)) return
    call box_motion(cfg%vibration,completed*cfg%dt,box_x,box_v,box_a)
    gravity_now=cfg%domain%gravity-box_a
    if (restarting .and. (wheel_restored .or. .not. wheel)) then
      ! The checkpoint contains the force and torque for the next half kick.
      ! Refresh only derived kinematics and leave saved contact histories alone.
      call update_velocities()
    else
      ! A wheel placed on a bed checkpoint adds its contacts to the saved ones.
      call forces(0.0_dp)
    end if
    if (allocated(error)) return
    ready_time = vibration_end(cfg%vibration)
    if (cfg%resuming) then
      call diagnostics%open(cfg%diagnostics_file, rigid=.true., error=error, keep_through=completed)
      if (wheel .and. .not. allocated(error)) call wheel_file%open(cfg%wheel_file, error, keep_through=completed)
    else
      call diagnostics%open(cfg%diagnostics_file, rigid=.true., error=error)
      if (wheel .and. .not. allocated(error)) call wheel_file%open(cfg%wheel_file, error)
    end if
    ! A wheel placed by this run records its starting state.
    if (wheel .and. .not. wheel_restored .and. .not. allocated(error)) &
      call wheel_file%append(completed, real(completed, dp)*cfg%dt, contact_domain%wheel, cfg%domain%lengths, error)
    if (.not. allocated(error)) call evolve()
    call diagnostics%close(error)
    call wheel_file%close(error)
    if (allocated(error)) return
    if (cfg%snapshot_interval>0) then
      call write_snapshot(cfg%snapshot_prefix,completed,cfg%dt,bodies,error)
      if (allocated(error)) return
    end if
    call measure()
    if (.not. ieee_is_finite(kinetic) .or. any(.not. ieee_is_finite(bodies%orientation))) then
      error='Non-finite rigid clump state; reduce dt.'
      return
    end if
    if (wheel) then
      if (any(.not. ieee_is_finite([contact_domain%wheel%center, contact_domain%wheel%velocity, &
          contact_domain%wheel%force, contact_domain%wheel%torque]))) then
        error='Non-finite wheel state; check the wheel load, mass and dt.'
        return
      end if
    end if
    if (checkpointing) then
      call save_checkpoint(completed)
      if (allocated(error)) return
    end if
    call write_particles_csv(cfg%particles_file,bodies,error)
    if (allocated(error)) return
    if (levelset) then
      if (len(cfg%contacts_file)>0) call write_patches_csv(cfg%contacts_file,bodies,patches,error)
      if (allocated(error)) return
    else
      ! Variable member counts: the adjacent shapes CSV maps body IDs to bead ranges.
      call write_particles_csv(cfg%particles_file//'.beads.csv',beads,error)
      if (allocated(error)) return
      if (len(cfg%contacts_file)>0) call write_contacts_csv(cfg%contacts_file,contacts,error)
      if (allocated(error)) return
    end if
    status='completed'
    if (generated) status='max_steps'
    if (state%converged) status='converged'
    k=contacts%n
    if (levelset) k=patches%n
    if (len(cfg%summary_file)>0) then
      if (wheel) then
        call write_summary(cfg%summary_file,status,completed,cfg%dt,n,k,kinetic,overlap,residual,error, &
          translation,rotation,'total',wheel=contact_domain%wheel,lengths=cfg%domain%lengths)
      else
        call write_summary(cfg%summary_file,status,completed,cfg%dt,n,k,kinetic,overlap,residual,error, &
          translation,rotation,'total')
      end if
    end if
    if (levelset) then
      print '(a,i0,a,i0,3a)', 'Level-set bodies: ',n,' bodies, ',ns,' shapes; status=',status
      if (lset%list_skin>0) print '(a,i0,a,i0)', 'Level-set node lists: built ',patches%lists_built, &
        ', kept ',patches%lists_kept
      print '(a,i0,a,es10.3)', 'Level-set contacts found late (force from an offset): ',patches%late, &
        ', largest offset / radius ',patches%max_offset
      print '(a,i0)', 'Level-set contact searches dropped for leaving a distance grid: ',patches%off_grid
    else
      print '(a,i0,a,i0,3a)', 'Rigid clumps: ',n,' bodies, ',ns,' shapes; status=',status
    end if
  contains
    subroutine evolve()
      integer(i64) :: step
      integer :: i, oldn, workers
      real(dp) :: time
      logical :: changed, enable_adhesion

      if (state%converged) return
      if (cfg%snapshot_interval>0 .and. completed==0) then
        call write_snapshot(cfg%snapshot_prefix,0_i64,cfg%dt,bodies,error)
        if (allocated(error)) return
      end if
      do step=completed+1_i64,int(cfg%steps,i64)
        oldn=n
        time=real(step,dp)*cfg%dt
        call box_motion(cfg%vibration,time,box_x,box_v,box_a)
        gravity_now=cfg%domain%gravity-box_a
        if (generated) then
          ! Source placement sees the contact-envelope bound, not equivalent radius.
          bodies%radius=bodies%radius*bound
          call insert_rain(source,cfg%domain,cfg%radius*bound,cfg%density, &
            (step-1)*cfg%dt,bodies,state,changed)
          bodies%radius=bodies%radius/bound
          n=size(bodies%id)
          if (changed) then
            allocate(grown(3,n),source=0.0_dp)
            grown(:,:oldn)=momentum
            call move_alloc(grown,momentum)
            call setup_bodies(oldn+1)
            call rebuild_proxies()
            if (allocated(error)) return
            call forces(0.0_dp)
            if (allocated(error)) return
            state%quiet=0
          end if
        end if
        if (wheel) then
          ! The wheel moves through the same stages as the bodies (see step_dem).
          call begin_wheel_step(contact_domain%wheel,cfg%domain%lengths,cfg%domain%periodic,cfg%dt)
          if (cfg%domain%floor%enabled) then
            if (wheel_floor_clearance(contact_domain%wheel,cfg%domain%floor) <= 0) then
              error='The wheel reached the floor; raise wheel.center, deepen the bed or reduce the load.'
              return
            end if
          end if
        end if
        call kick(cfg%dt/2)
        vhalf=bodies%velocity
        lhalf=momentum
        bodies%position=bodies%position+cfg%dt*bodies%velocity
        workers=worker_count(n,128)
        !$omp parallel do default(none) if(workers>1) num_threads(workers) schedule(static) &
        !$omp& shared(n,bodies,momentum,principal,cfg)
        do i=1,n
          call rigid_drift(bodies%orientation(:,i),momentum(:,i),principal(:,i),cfg%dt)
        end do
        !$omp end parallel do
        call wrap_particles(bodies,cfg%domain,error)
        if (allocated(error)) return
        call update_geometry()
        if (allocated(error)) return
        ! Write the midpoint velocities directly into the history buffers.
        call body_velocities(vh,wh)
        ! Full-step predictor for dashpots; spring history uses midpoint velocity.
        call kick(cfg%dt/2)
        call forces(cfg%dt,vh,wh)
        if (allocated(error)) return
        if (wheel) call end_wheel_step(contact_domain%wheel,cfg%dt)
        bodies%velocity=vhalf
        momentum=lhalf
        call kick(cfg%dt/2)
        ! Neither bodies nor wheel moved during the last kick. Only velocities changed.
        call forces(0.0_dp,same_geometry=.true.)
        if (allocated(error)) return
        completed=step
        if (wheel) then
          call sample_wheel(contact_domain%wheel)
          if (modulo(step,int(cfg%wheel_interval,i64))==0) then
            call wheel_file%append(step,time,contact_domain%wheel,cfg%domain%lengths,error)
            if (allocated(error)) return
            contact_domain%wheel%force_sum=0
            contact_domain%wheel%torque_sum=0
            contact_domain%wheel%samples=0
          end if
        end if
        if (modulo(step,int(cfg%deposition%check_interval,i64))==0) then
          call measure()
          call diagnostics%append(step, time, n, kinetic, overlap, residual, translation, rotation, &
            box_x, box_v, box_a, state%adhesion_active, error)
          if (allocated(error)) return
          call check_settling(source, state, step, time, ready_time, n, kinetic, overlap, residual, enable_adhesion)
          if (enable_adhesion) then
            model%adhesion = cfg%contact%adhesion
            call forces(0.0_dp)
            if (allocated(error)) return
            print '(a,i0)', 'Adhesion enabled after settling at step ',step
          end if
        end if
        if (cfg%snapshot_interval>0) then
          if (modulo(step,int(cfg%snapshot_interval,i64))==0) then
            call write_snapshot(cfg%snapshot_prefix,step,cfg%dt,bodies,error)
            if (allocated(error)) return
          end if
        end if
        if (cfg%checkpoint_interval>0) then
          if (modulo(step,int(cfg%checkpoint_interval,i64))==0) then
            call save_checkpoint(step)
            if (allocated(error)) return
          end if
        end if
        if (state%converged) exit
      end do
    end subroutine evolve

    subroutine save_checkpoint(step)
      integer(i64), intent(in) :: step

      ! A run resuming from this checkpoint keeps the diagnostics and wheel rows up to its step.
      call diagnostics%flush(error)
      if (allocated(error)) return
      call wheel_file%flush(error)
      if (allocated(error)) return
      if (levelset) then
        call write_rigid_checkpoint(cfg%checkpoint_file,cfg%signature,step,bodies,momentum,state, &
          shape_identity,n,contacts,error,patches)
      else if (wheel) then
        call write_rigid_checkpoint(cfg%checkpoint_file,cfg%signature,step,bodies,momentum,state, &
          shape_identity,size(beads%id),contacts,error,wheel=contact_domain%wheel, &
          wheel_signature=cfg%wheel_signature)
      else
        call write_rigid_checkpoint(cfg%checkpoint_file,cfg%signature,step,bodies,momentum,state, &
          shape_identity,size(beads%id),contacts,error)
      end if
    end subroutine save_checkpoint

    subroutine setup_bodies(first)
      integer, intent(in) :: first
      integer :: b,h
      if (allocated(principal)) deallocate(principal)
      allocate(principal(3,n))
      do b=1,n
        h=shape_id(b)
        bodies%mass(b)=cfg%density*shapes(h)%volume*bodies%radius(b)**3
        principal(:,b)=cfg%density*shapes(h)%inertia*bodies%radius(b)**5
        bodies%inertia(b)=sum(principal(:,b))/3
        if (b<first) cycle
        if (generated) then
          u1=uniform(state%rng); u2=2*pi*uniform(state%rng); u3=2*pi*uniform(state%rng)
          bodies%orientation(:,b)=[sqrt(u1)*cos(u3),sqrt(1-u1)*sin(u2), &
            sqrt(1-u1)*cos(u2),sqrt(u1)*sin(u3)]
        end if
        r=rotation_matrix(bodies%orientation(:,b))
        momentum(:,b)=matmul(r,principal(:,b)*matmul(transpose(r),bodies%omega(:,b)))
      end do
    end subroutine
    subroutine rebuild_proxies()
      integer :: map_unit, stat
      real(dp), allocatable :: x(:,:)
      if (allocated(vh)) deallocate(vh,wh)
      if (levelset) then
        allocate(vh(3,n),wh(3,n))
        open(newunit=map_unit,file=cfg%particles_file//'.shapes.csv',status='replace',iostat=stat)
        if (stat/=0) then
          error='Cannot write body shape map.'
          return
        end if
        write(map_unit,'(a)') 'id,shape_id'
        do i=1,n
          write(map_unit,'(i0,",",i0)') i,shape_id(i)
        end do
        close(map_unit)
        return
      end if
      if (allocated(offset)) deallocate(offset)
      if (allocated(first_bead)) deallocate(first_bead)
      allocate(first_bead(n+1))
      first_bead(1)=1
      do i=1,n
        first_bead(i+1)=first_bead(i)+shapes(shape_id(i))%n
      end do
      k=first_bead(n+1)-1
      allocate(x(3,k),vh(3,k),wh(3,k),offset(3,k))
      x=0; vh=0; wh=0
      call initialize_particles(beads,1.0_dp,1.0_dp,x,vh,wh)
      allocate(beads%owner(size(x,2)))
      ! The body-pair mask costs n**2 per force evaluation; large beds rely on
      ! the bead cells alone. Both find the same contacts in the same order.
      if (n <= mask_bodies) allocate(beads%owner_neighbors(n,n))
      allocate(beads%owner_radius(n))
      beads%owner_radius=bodies%radius(:n)
      do i=1,n
        h=shape_id(i)
        do a=1,shapes(h)%n
          k=first_bead(i)+a-1
          beads%owner(k)=i
          beads%radius(k)=bodies%radius(i)*shapes(h)%radius(a)
          ! Restitution dashpots use parent translational effective mass.
          beads%mass(k)=bodies%mass(i)
          beads%inertia(k)=bodies%inertia(i)
        end do
      end do
      open(newunit=map_unit,file=cfg%particles_file//'.shapes.csv',status='replace',iostat=stat)
      if (stat/=0) then
        error='Cannot write body shape map.'
        return
      end if
      write(map_unit,'(a)') 'id,shape_id,first_bead,last_bead'
      do i=1,n
        write(map_unit,'(i0,3(",",i0))') i,shape_id(i),first_bead(i),first_bead(i+1)-1
      end do
      close(map_unit)
      call update_geometry()
    end subroutine

    ! Rebuild offsets, wrapped positions and the broad phase once per drift
    ! or change of bead layout. Kicks leave all three unchanged.
    subroutine update_geometry()
      integer :: b,c,shift(3),i,a,h,k,workers
      real(dp) :: r(3,3)
      integer(i64) :: key(3)
      real(dp) :: separation(3),cutoff
      if (levelset) return
      ! Exact broad phase: disjoint body bounds cannot have member contacts.
      ! This avoids repeating periodic-image arithmetic for every distant bead pair.
      if (allocated(beads%owner_neighbors)) then
        beads%owner_neighbors=.false.
        do b=1,n
          do c=b+1,n
            call minimum_image(bodies,cfg%domain,b,c,separation,shift,key)
            cutoff=shapes(shape_id(b))%bound*bodies%radius(b)+shapes(shape_id(c))%bound*bodies%radius(c)
            beads%owner_neighbors(b,c)=sum(separation**2)<=cutoff**2
            beads%owner_neighbors(c,b)=beads%owner_neighbors(b,c)
          end do
        end do
      end if
      workers=worker_count(n,128)
      !$omp parallel do default(none) if(workers>1) num_threads(workers) schedule(static) &
      !$omp& shared(n,bodies,beads,shape_id,shapes,first_bead,offset) private(r,h,a,k)
      do i=1,n
        r=rotation_matrix(bodies%orientation(:,i))
        h=shape_id(i)
        do a=1,shapes(h)%n
          k=first_bead(i)+a-1
          offset(:,k)=matmul(r,shapes(h)%center(:,a))*bodies%radius(i)
          beads%position(:,k)=bodies%position(:,i)+offset(:,k)
          beads%image(:,k)=bodies%image(:,i)
        end do
      end do
      !$omp end parallel do
      call wrap_particles(beads,cfg%domain,error)
      if (allocated(error)) return
      if (.not. allocated(beads%owner_neighbors) .and. size(beads%id)>=2048) &
        call refresh_bead_pairs(beads,cfg%domain,bead_reference,error)
    end subroutine update_geometry

    subroutine update_velocities()
      if (levelset) then
        call body_velocities()
      else
        call body_velocities(beads%velocity,beads%omega)
      end if
    end subroutine update_velocities

    ! The predictor and corrector write bead velocities for the force law.
    ! At the midpoint the same calculation fills the spring-history buffers.
    subroutine body_velocities(velocity,omega)
      real(dp), optional, intent(out) :: velocity(:,:),omega(:,:)
      integer :: i,k,workers
      workers=worker_count(n,128)
      !$omp parallel do default(none) if(workers>1) num_threads(workers) schedule(static) &
      !$omp& shared(n,bodies,momentum,principal,levelset,first_bead,velocity,omega,offset) private(k)
      do i=1,n
        bodies%omega(:,i)=rigid_omega(bodies%orientation(:,i),momentum(:,i),principal(:,i))
        if (levelset) then
          if (present(velocity)) velocity(:,i)=bodies%velocity(:,i)
          if (present(omega)) omega(:,i)=bodies%omega(:,i)
        else
          do k=first_bead(i),first_bead(i+1)-1
            velocity(:,k)=bodies%velocity(:,i)+cross(bodies%omega(:,i),offset(:,k))
            omega(:,k)=bodies%omega(:,i)
          end do
        end if
      end do
      !$omp end parallel do
    end subroutine body_velocities

    subroutine forces(dt,history_v,history_w,same_geometry)
      real(dp), intent(in) :: dt
      real(dp), optional, intent(in) :: history_v(:,:),history_w(:,:)
      logical, optional, intent(in) :: same_geometry
      integer :: i,k,workers
      call update_velocities()
      if (levelset) then
        call levelset_forces(bodies,lshapes,shape_id,cfg%domain,model,lset,patches,dt,error,history_v,history_w, &
          same_geometry)
        if (allocated(error)) return
        do i=1,n
          bodies%force(:,i)=bodies%force(:,i)+bodies%mass(i)*gravity_now
        end do
        return
      end if
      call update_forces(beads,contact_domain,model,contacts,dt,error,history_v,history_w,reuse_geometry=same_geometry)
      if (allocated(error)) return
      if (wheel) call wheel_reaction(contact_domain%wheel,cfg%domain%lengths,cfg%domain%periodic,beads,contacts)
      ! One writer per body. Preserve the bead order in both sums.
      workers=worker_count(n,128)
      !$omp parallel do default(none) if(workers>1) num_threads(workers) schedule(static) &
      !$omp& shared(n,bodies,beads,gravity_now,first_bead,offset) private(k)
      do i=1,n
        bodies%force(:,i)=bodies%mass(i)*gravity_now
        bodies%torque(:,i)=0
        do k=first_bead(i),first_bead(i+1)-1
          bodies%force(:,i)=bodies%force(:,i)+beads%force(:,k)
          bodies%torque(:,i)=bodies%torque(:,i)+beads%torque(:,k)+cross(offset(:,k),beads%force(:,k))
        end do
      end do
      !$omp end parallel do
    end subroutine
    subroutine kick(dt)
      real(dp), intent(in) :: dt
      do i=1,n
        bodies%velocity(:,i)=bodies%velocity(:,i)+dt*bodies%force(:,i)/bodies%mass(i)
        momentum(:,i)=momentum(:,i)+dt*bodies%torque(:,i)
      end do
    end subroutine
    subroutine measure()
      translation=0; rotation=0; overlap=0; residual=0
      do i=1,n
        translation=translation+0.5_dp*bodies%mass(i)*sum(bodies%velocity(:,i)**2)
        rotation=rotation+0.5_dp*dot_product(momentum(:,i),bodies%omega(:,i))
        weight=max(tiny(1.0_dp),bodies%mass(i)*norm2(cfg%domain%gravity))
        residual=max(residual,norm2(bodies%force(:,i))/weight, &
          norm2(bodies%torque(:,i))/(weight*bodies%radius(i)))
      end do
      kinetic=translation+rotation
      if (levelset) then
        overlap=patches%max_overlap
        return
      end if
      do k=1,contacts%n
        i=contacts%item(k)%i; j=contacts%item(k)%j
        scale=beads%radius(i)
        if (j>0) scale=min(scale,beads%radius(j))
        overlap=max(overlap,contacts%item(k)%overlap/scale)
      end do
    end subroutine
  end subroutine
end module
