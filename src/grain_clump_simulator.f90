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
  use grain_contacts, only: contacts_t
  use grain_contact_force, only: update_forces,contact_model_t
  use grain_domain, only: domain_t,wrap_particles,minimum_image
  use grain_deposition, only: deposition_t,deposition_state_t,initialize_deposition,insert_rain,uniform
  use grain_rigid, only: clump_shape_t,read_clump,rotation_matrix,rigid_omega,rigid_drift
  use grain_vectors, only: cross
  use grain_io, only: write_particles_csv,write_contacts_csv,write_summary
  use grain_checkpoint, only: write_snapshot
  use grain_vibration, only: box_motion,vibration_end
  use grain_levelset, only: levelset_shape_t,levelset_settings_t,patches_t,is_levelset_file,read_levelset, &
    levelset_forces,write_patches_csv
  implicit none
  private
  public :: run_clumps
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
    real(dp), allocatable :: x(:,:),v(:,:),w(:,:),grown(:,:)
    real(dp) :: r(3,3),u1,u2,u3,kinetic,translation,rotation,overlap,residual,weight,scale,bound
    ! Box-frame vibration as for spheres: coordinates follow the floor and every body
    ! feels -m*a_box at its centre of mass (no torque in a non-rotating frame).
    real(dp) :: gravity_now(3),box_x(3),box_v(3),box_a(3),time
    ! Active contact model: adhesion stays off until settle_then_adhere switches it on.
    type(contact_model_t) :: model
    real(dp) :: kinetic_limit,force_limit
    integer :: n,oldn,i,a,k,j,unit,stat,quiet,axis,h,ns,ntotal
    integer(i64) :: step,completed
    logical :: changed,generated,converged
    character(len=:), allocatable :: status
    type(levelset_shape_t), allocatable :: lshapes(:)
    type(levelset_settings_t) :: lset
    type(patches_t) :: patches
    logical :: levelset
    character(len=:), allocatable :: path

    ! Explicitly reject capabilities that would otherwise silently retain sphere
    ! assumptions. Checkpoints require a new rigid-body format before support.
    if (len(cfg%restart_file)>0 .or. len(cfg%checkpoint_file)>0) then
      error='Rigid clumps do not yet support checkpoints; omit [checkpoint].'
      return
    end if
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
    allocate(shapes(ns),lshapes(ns))
    do h=1,ns
      if (size(cfg%shape_files)>0) then
        path=trim(cfg%shape_files(h))
      else
        path=cfg%shape_file
      end if
      if (h==1) levelset=is_levelset_file(path)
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
    end do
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
    generated=cfg%deposition%mode /= 'explicit'
    source=cfg%deposition
    source%radius_min=source%radius_min*bound
    source%radius_max=source%radius_max*bound
    source%radius_std=source%radius_std*bound
    if (allocated(source%radius_edges)) source%radius_edges=source%radius_edges*bound
    if (generated) then
      call initialize_deposition(source,cfg%domain,cfg%radius*bound,cfg%density,bodies,state)
      bodies%radius=bodies%radius/bound
    else
      call initialize_particles(bodies,cfg%radius,cfg%density,cfg%positions,cfg%velocities, &
        cfg%angular_velocities,cfg%orientations)
      bodies%radius=cfg%radii
    end if
    n=size(bodies%id)
    allocate(momentum(3,n),source=0.0_dp)
    model=cfg%contact
    if (.not. state%adhesion_active) model%adhesion%model='none'
    call setup_bodies(1)
    call rebuild_proxies()
    if (allocated(error)) return
    call box_motion(cfg%vibration,0.0_dp,box_x,box_v,box_a)
    gravity_now=cfg%domain%gravity-box_a
    call forces(0.0_dp)
    if (allocated(error)) return
    unit=0
    if (len(cfg%diagnostics_file)>0) then
      open(newunit=unit,file=cfg%diagnostics_file,status='replace',iostat=stat)
      if (stat /= 0) then
        error='Cannot open clump diagnostics.'
        return
      end if
      write(unit,'(a)') 'step,time_s,n,kinetic_energy_j,max_overlap_ratio,force_ratio,'// &
        'translational_kinetic_energy_j,rotational_kinetic_energy_j,'// &
        'box_x_m,box_y_m,box_z_m,box_vx_m_s,box_vy_m_s,box_vz_m_s,box_ax_m_s2,box_ay_m_s2,box_az_m_s2,'// &
        'adhesion_active'
    end if
    completed=0
    quiet=0
    converged=.false.
    if (cfg%snapshot_interval>0) then
      call write_snapshot(cfg%snapshot_prefix,0_i64,cfg%dt,bodies,error)
      if (allocated(error)) return
    end if
    do step=1,int(cfg%steps,i64)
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
          quiet=0
        end if
      end if
      call kick(cfg%dt/2)
      vhalf=bodies%velocity
      lhalf=momentum
      bodies%position=bodies%position+cfg%dt*bodies%velocity
      do i=1,n
        call rigid_drift(bodies%orientation(:,i),momentum(:,i),principal(:,i),cfg%dt)
      end do
      call wrap_particles(bodies,cfg%domain,error)
      if (allocated(error)) return
      call update_proxies()
      if (allocated(error)) return
      if (levelset) then
        vh=bodies%velocity
        wh=bodies%omega
      else
        vh=beads%velocity
        wh=beads%omega
      end if
      ! Full-step predictor for dashpots; spring history uses midpoint velocity.
      call kick(cfg%dt/2)
      call forces(cfg%dt,vh,wh)
      if (allocated(error)) return
      bodies%velocity=vhalf
      momentum=lhalf
      call kick(cfg%dt/2)
      ! Positions did not move since the call above (level-set bodies reuse its contacts).
      call forces(0.0_dp,same_geometry=.true.)
      if (allocated(error)) return
      completed=step
      if (modulo(step,int(cfg%deposition%check_interval,i64))==0) then
        call measure()
        if (unit /= 0) write(unit,'(i0,",",es25.16e3,",",i0,14(",",es25.16e3),",",i0)') &
          step,step*cfg%dt,n,kinetic,overlap,residual,translation,rotation,box_x,box_v,box_a, &
          merge(1,0,state%adhesion_active)
        ! Even a zero-amplitude window delays rest detection, as for spheres.
        if (time < vibration_end(cfg%vibration)) quiet=0
        if (generated .and. n==source%count .and. step>=source%min_steps .and. &
            time >= vibration_end(cfg%vibration)) then
          kinetic_limit=source%kinetic_tolerance
          force_limit=source%force_tolerance
          if (.not. state%adhesion_active) then
            kinetic_limit=source%pre_adhesion_kinetic_tolerance
            force_limit=source%pre_adhesion_force_tolerance
          end if
          if (kinetic<=kinetic_limit .and. overlap<=source%overlap_tolerance .and. &
              residual<=force_limit) then
            quiet=quiet+1
          else
            quiet=0
          end if
          if (quiet>=source%quiet_checks) then
            if (.not. state%adhesion_active) then
              ! settle_then_adhere: switch adhesion on at rest and relax again (as for spheres).
              state%adhesion_active=.true.
              model=cfg%contact
              quiet=0
              call forces(0.0_dp)
              if (allocated(error)) return
              print '(a,i0)', 'Adhesion enabled after settling at step ',step
            else
              converged=.true.
            end if
          end if
        end if
      end if
      if (cfg%snapshot_interval>0) then
        if (modulo(step,int(cfg%snapshot_interval,i64))==0) then
          call write_snapshot(cfg%snapshot_prefix,step,cfg%dt,bodies,error)
          if (allocated(error)) return
        end if
      end if
      if (converged) exit
    end do
    if (unit /= 0) close(unit)
    if (cfg%snapshot_interval>0) then
      call write_snapshot(cfg%snapshot_prefix,completed,cfg%dt,bodies,error)
      if (allocated(error)) return
    end if
    call measure()
    if (.not. ieee_is_finite(kinetic) .or. any(.not. ieee_is_finite(bodies%orientation))) then
      error='Non-finite rigid clump state; reduce dt.'
      return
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
    if (converged) status='converged'
    k=contacts%n
    if (levelset) k=patches%n
    if (len(cfg%summary_file)>0) call write_summary(cfg%summary_file,status,completed,cfg%dt,n, &
      k,kinetic,overlap,residual,error,translation,rotation,'total')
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
      integer :: map_unit
      if (levelset) then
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
      if (allocated(x)) deallocate(x,v,w,offset)
      if (allocated(first_bead)) deallocate(first_bead)
      allocate(first_bead(n+1))
      first_bead(1)=1
      do i=1,n
        first_bead(i+1)=first_bead(i)+shapes(shape_id(i))%n
      end do
      k=first_bead(n+1)-1
      allocate(x(3,k),v(3,k),w(3,k),offset(3,k))
      x=0; v=0; w=0
      call initialize_particles(beads,1.0_dp,1.0_dp,x,v,w)
      allocate(beads%owner(size(x,2)))
      allocate(beads%owner_neighbors(n,n))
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
    end subroutine
    subroutine update_proxies()
      integer :: b,c,shift(3)
      integer(i64) :: key(3)
      real(dp) :: separation(3),cutoff
      if (levelset) then
        do i=1,n
          bodies%omega(:,i)=rigid_omega(bodies%orientation(:,i),momentum(:,i),principal(:,i))
        end do
        return
      end if
      ! Exact broad phase: disjoint body bounds cannot have member contacts.
      ! This avoids repeating periodic-image arithmetic for every distant bead pair.
      beads%owner_neighbors=.false.
      do b=1,n
        do c=b+1,n
          call minimum_image(bodies,cfg%domain,b,c,separation,shift,key)
          cutoff=shapes(shape_id(b))%bound*bodies%radius(b)+shapes(shape_id(c))%bound*bodies%radius(c)
          beads%owner_neighbors(b,c)=sum(separation**2)<=cutoff**2
          beads%owner_neighbors(c,b)=beads%owner_neighbors(b,c)
        end do
      end do
      do i=1,n
        bodies%omega(:,i)=rigid_omega(bodies%orientation(:,i),momentum(:,i),principal(:,i))
        r=rotation_matrix(bodies%orientation(:,i))
        h=shape_id(i)
        do a=1,shapes(h)%n
          k=first_bead(i)+a-1
          offset(:,k)=matmul(r,shapes(h)%center(:,a))*bodies%radius(i)
          beads%position(:,k)=bodies%position(:,i)+offset(:,k)
          beads%image(:,k)=bodies%image(:,i)
          beads%velocity(:,k)=bodies%velocity(:,i)+cross(bodies%omega(:,i),offset(:,k))
          beads%omega(:,k)=bodies%omega(:,i)
        end do
      end do
      call wrap_particles(beads,cfg%domain,error)
    end subroutine
    subroutine forces(dt,history_v,history_w,same_geometry)
      real(dp), intent(in) :: dt
      real(dp), optional, intent(in) :: history_v(:,:),history_w(:,:)
      logical, optional, intent(in) :: same_geometry
      call update_proxies()
      if (allocated(error)) return
      if (levelset) then
        call levelset_forces(bodies,lshapes,shape_id,cfg%domain,model,lset,patches,dt,error,history_v,history_w, &
          same_geometry)
        if (allocated(error)) return
        do i=1,n
          bodies%force(:,i)=bodies%force(:,i)+bodies%mass(i)*gravity_now
        end do
        return
      end if
      contact_domain=cfg%domain
      contact_domain%gravity=0
      call update_forces(beads,contact_domain,model,contacts,dt,error,history_v,history_w)
      if (allocated(error)) return
      do i=1,n
        bodies%force(:,i)=bodies%mass(i)*gravity_now
        bodies%torque(:,i)=0
        h=shape_id(i)
        do a=1,shapes(h)%n
          k=first_bead(i)+a-1
          bodies%force(:,i)=bodies%force(:,i)+beads%force(:,k)
          bodies%torque(:,i)=bodies%torque(:,i)+beads%torque(:,k)+cross(offset(:,k),beads%force(:,k))
        end do
      end do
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
