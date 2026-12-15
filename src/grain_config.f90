! SPDX-License-Identifier: MPL-2.0
module grain_config
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use, intrinsic :: iso_fortran_env, only: int32
  use grain_kinds, only: dp, i64
  use grain_domain, only: domain_t
  use grain_contact_law, only: contact_model_t
  use grain_adhesion, only: jkr_gap
  use grain_deposition, only: deposition_t
  use grain_vectors, only: norm
  use grain_orientation, only: valid_orientation
  use grain_vibration, only: vibration_t, vibration_end
  use grain_tribocharging, only: tribocharging_t
  use grain_wheel, only: wheel_outer_radius, wheel_floor_clearance
  use grain_checkpoint, only: checkpoint_signature_length
  use tomlf, only: toml_table, toml_array, toml_key, toml_error, toml_parse, toml_serialize, get_value, set_value, &
    toml_len => len
  implicit none
  private
  public :: config_t, read_config, parse_config
  integer, parameter :: longest_text_array = 2000

  ! See docs/reference/input.md for defaults and supported keys.
  type :: config_t
    real(dp) :: dt = 0.0_dp
    integer :: steps = 0
    type(domain_t) :: domain
    type(contact_model_t) :: contact
    type(deposition_t) :: deposition
    type(vibration_t) :: vibration
    type(tribocharging_t) :: tribocharging
    real(dp) :: radius = 0.0_dp, density = 0.0_dp
    real(dp), allocatable :: positions(:, :), velocities(:, :), angular_velocities(:, :)
    real(dp), allocatable :: orientations(:, :)
    real(dp), allocatable :: radii(:)
    character(len=:), allocatable :: shape_file
    character(len=1024), allocatable :: shape_files(:)
    integer, allocatable :: shape_ids(:)
    ! Level-set bodies (GRAINLS1 shape files): patch grouping, virtual contact radius and
    ! candidate search margin, the latter two in body radii ([levelset] table).
    logical :: levelset_given = .false.
    real(dp) :: levelset_patch_ratio = 0.2_dp, levelset_contact_radius_ratio = 1.0_dp
    real(dp) :: levelset_search_margin = 0.02_dp
    ! Node-list skin in body radii (0: scan all nodes every step); does not change results.
    real(dp) :: levelset_list_skin = 0.01_dp
    character(len=:), allocatable :: particles_file
    character(len=:), allocatable :: contacts_file
    character(len=:), allocatable :: diagnostics_file, summary_file
    character(len=:), allocatable :: checkpoint_file, restart_file, signature, snapshot_prefix
    character(len=:), allocatable :: restart_signature
    integer :: checkpoint_interval = 0, snapshot_interval = 0
    ! [wheel] lives in domain%wheel. Its settings bind a checkpoint through
    ! wheel_signature, so a bed checkpoint without a wheel can receive one.
    character(len=:), allocatable :: wheel_file, wheel_signature
    integer :: wheel_interval = 1000
    ! Optional [wheel] override. Zero in memory inherits [levelset] search_margin.
    real(dp) :: wheel_levelset_search_margin = 0.0_dp
    ! checkpoint.resume: "off" or "auto". read_config sets resuming when "auto" finds
    ! checkpoint.file; restart_file then names that file.
    character(len=4) :: resume = 'off'
    logical :: resuming = .false.
  end type config_t

contains

  ! An unallocated error denotes success. Never use config after an error.
  subroutine read_config(filename, config, error)
    character(len=*), intent(in) :: filename
    type(config_t), intent(out) :: config
    character(len=:), allocatable, intent(out) :: error
    type(toml_table), allocatable :: table
    type(toml_error), allocatable :: parse_error
    character(len=512) :: message
    integer :: unit, stat, slash, i, saved_length
    integer(i64) :: bytes
    character(len=:), allocatable :: shape_path, source

    ! Read the whole file at once: toml-f's line-by-line unit reader grows its
    ! buffer quadratically, which takes minutes for 1e5 explicit positions.
    open(newunit=unit, file=filename, status='old', action='read', access='stream', form='unformatted', &
      iostat=stat, iomsg=message)
    if (stat == 0) inquire(unit=unit, size=bytes, iostat=stat, iomsg=message)
    if (stat == 0 .and. (bytes < 0 .or. bytes > huge(0))) then
      stat = 1
      message = 'unsupported file size'
    end if
    if (stat == 0) then
      allocate(character(len=int(bytes)) :: source)
      if (bytes > 0) read(unit, iostat=stat, iomsg=message) source
      close(unit)
    end if
    if (stat /= 0) then
      error = 'Cannot read '//filename//': '//trim(message)
      return
    end if
    call toml_parse(table, source, parse_error)
    if (allocated(parse_error)) then
      error = 'Invalid TOML in '//filename//': '//parse_error%message
      return
    end if
    call decode_config(table, config, error)
    if (allocated(error)) return
    if (config%particles_file(1:1) /= '/') then
      slash = scan(filename, '/', back=.true.)
      config%particles_file = filename(:slash)//config%particles_file
    end if
    if (len(config%contacts_file) > 0) then
      if (config%contacts_file(1:1) /= '/') then
        slash = scan(filename, '/', back=.true.)
        config%contacts_file = filename(:slash)//config%contacts_file
      end if
    end if
    call resolve_path(filename,config%diagnostics_file)
    call resolve_path(filename,config%summary_file)
    call resolve_path(filename,config%checkpoint_file)
    call resolve_path(filename,config%restart_file)
    ! A rerun with resume="auto" continues from the run's own checkpoint when one
    ! exists. The restart reader validates it, so a bad file stops the run.
    if (config%resume == 'auto') then
      inquire(file=config%checkpoint_file, exist=config%resuming)
      if (config%resuming) config%restart_file = config%checkpoint_file
    end if
    ! Through v0.5.1 even large explicit beds used the complete TOML text.
    ! Only pay the quadratic serialization cost to import such a checkpoint.
    ! Even the shortest position triplet [0,0,0] takes seven characters.
    if (len(config%restart_file) > 0 .and. allocated(config%positions)) then
      if (size(config%positions,2) > longest_text_array) then
        saved_length = checkpoint_signature_length(config%restart_file)
        if (saved_length > len(config%signature) .and. saved_length >= 7_i64*size(config%positions,2)) then
          call toml_parse(table, source, parse_error)
          if (allocated(parse_error)) then
            error = 'Cannot reconstruct the original checkpoint settings: '//parse_error%message
            return
          end if
          call keep_physical_settings(table)
          config%restart_signature = toml_serialize(table)
        end if
      end if
    end if
    call resolve_path(filename,config%snapshot_prefix)
    call resolve_path(filename,config%wheel_file)
    call resolve_path(filename,config%shape_file)
    do i=1,size(config%shape_files)
      shape_path=trim(config%shape_files(i))
      call resolve_path(filename,shape_path)
      if (len(shape_path)>1024) then
        error="Resolved shape path exceeds 1024 characters."
        return
      end if
      config%shape_files(i)=shape_path
    end do
  end subroutine read_config

  ! In-memory form for tests and callers without a file; output paths stay relative.
  subroutine parse_config(source, config, error)
    character(len=*), intent(in) :: source
    type(config_t), intent(out) :: config
    character(len=:), allocatable, intent(out) :: error
    type(toml_table), allocatable :: table
    type(toml_error), allocatable :: parse_error

    call toml_parse(table, source, parse_error)
    if (allocated(parse_error)) then
      error = 'Invalid TOML: '//parse_error%message
      return
    end if
    call decode_config(table, config, error)
  end subroutine parse_config

  subroutine decode_config(table, config, error)
    type(toml_table), intent(inout) :: table
    type(config_t), intent(out) :: config
    character(len=:), allocatable, intent(out) :: error
    type(toml_table), pointer :: section
    character(len=:), allocatable :: resume
    integer(i64) :: steps
    integer :: stat, n, i

    call check_keys(table, [character(len=16) :: 'run', 'domain', 'particles', 'output', &
      'material', 'contact', 'rolling', 'adhesion', 'deposition', 'checkpoint', 'vibration', &
      'tribocharging', 'levelset', 'wheel'], '', error)
    if (allocated(error)) return

    call get_section(table, 'run', section, error)
    if (allocated(error)) return
    call check_keys(section, [character(len=16) :: 'dt', 'steps'], 'run.', error)
    call read_real(section, 'dt', 'run.dt', config%dt, error)
    if (allocated(error)) return
    if (config%dt <= 0.0_dp) then
      error = 'run.dt must be positive.'
      return
    end if
    call get_value(section, 'steps', steps, stat=stat)
    if (stat /= 0) then
      error = 'run.steps must be an integer.'
      return
    end if
    if (steps < 0_i64 .or. steps > int(huge(config%steps), i64)) then
      error = 'run.steps must be between 0 and the default integer maximum.'
      return
    end if
    config%steps = int(steps)
    if (config%dt > huge(1.0_dp) / real(max(1, config%steps), dp)) then
      error = 'run.dt * run.steps must be finite.'
      return
    end if

    if (table%has_key('domain')) then
      call get_section(table, 'domain', section, error)
      if (allocated(error)) return
      call check_keys(section, [character(len=16) :: 'gravity', 'lengths', 'periodic_axes', &
        'floor_offset', 'floor_normal'], 'domain.', error)
      if (section%has_key('gravity')) &
        call read_vector(section, 'gravity', 'domain.gravity', config%domain%gravity, error)
      if (section%has_key('lengths')) &
        call read_vector(section, 'lengths', 'domain.lengths', config%domain%lengths, error)
      if (section%has_key('periodic_axes')) call read_periodic(section, config%domain, error)
      if (section%has_key('floor_offset')) then
        config%domain%floor%enabled = .true.
        call read_real(section, 'floor_offset', 'domain.floor_offset', config%domain%floor%offset, error)
      end if
      if (section%has_key('floor_normal')) then
        call read_vector(section, 'floor_normal', 'domain.floor_normal', config%domain%floor%normal, error)
        if (.not. config%domain%floor%enabled) error = 'domain.floor_normal requires domain.floor_offset.'
      end if
      if (allocated(error)) return
    end if

    call get_section(table, 'particles', section, error)
    if (allocated(error)) return
    call check_keys(section, [character(len=20) :: 'radius', 'density', 'positions', &
      'velocities', 'angular_velocities', 'radii', 'count', 'distribution', 'radius_min', 'radius_max', &
      'log_sigma', 'radius_std', 'bounds_mode', 'radius_edges', 'radius_weights', 'orientations', &
      'shape_file', 'shape_files', 'shape_ids'], 'particles.', error)
    config%shape_file = ''
    call read_path(section,'shape_file',config%shape_file,error)
    call read_shapes(section,config,error)
    call read_real(section, 'radius', 'particles.radius', config%radius, error)
    call read_real(section, 'density', 'particles.density', config%density, error)
    if (allocated(error)) return
    if (config%radius <= 0.0_dp .or. config%density <= 0.0_dp) then
      error = 'particles.radius and particles.density must be positive.'
      return
    end if
    if (table%has_key('deposition')) then
      call read_particle_source(section,config,error)
      if (allocated(error)) return
      allocate(config%positions(3,0),config%velocities(3,0),config%angular_velocities(3,0),config%radii(0))
      allocate(config%orientations(4,0))
    else
    if (section%has_key('count') .or. section%has_key('distribution') .or. section%has_key('radius_min') .or. &
        section%has_key('radius_max') .or. section%has_key('log_sigma') .or. section%has_key('radius_std') .or. &
        section%has_key('bounds_mode') .or. section%has_key('radius_edges') .or. section%has_key('radius_weights')) then
      error = 'particles.count and distribution settings require [deposition].'
      return
    end if
    call read_matrix(section, 'positions', config%positions, error)
    if (allocated(error)) return
    n = size(config%positions, 2)
    allocate(config%radii(n),source=config%radius)
    if (section%has_key('radii')) call read_radii(section,config%radii,error)
    if (allocated(error)) return
    if (section%has_key('velocities')) then
      call read_matrix(section, 'velocities', config%velocities, error)
      if (allocated(error)) return
      if (size(config%velocities, 2) /= n) then
        error = 'particles.velocities must have one vector per position.'
        return
      end if
    else
      allocate(config%velocities(3, n), source=0.0_dp)
    end if
    if (section%has_key('angular_velocities')) then
      call read_matrix(section, 'angular_velocities', config%angular_velocities, error)
      if (allocated(error)) return
      if (size(config%angular_velocities, 2) /= n) then
        error = 'particles.angular_velocities must have one vector per position.'
        return
      end if
    else
      allocate(config%angular_velocities(3, n), source=0.0_dp)
    end if
    if (section%has_key('orientations')) then
      call read_matrix(section, 'orientations', config%orientations, error, components=4)
      if (allocated(error)) return
      if (size(config%orientations,2) /= n) then
        error = 'particles.orientations must have one quaternion per position.'
        return
      end if
      do i=1,n
        if (.not. valid_orientation(config%orientations(:,i))) then
          error = 'particles.orientations must contain unit quaternions [qw,qx,qy,qz] (norm-squared tolerance 1e-10).'
          return
        end if
        config%orientations(:,i) = config%orientations(:,i)/norm2(config%orientations(:,i))
      end do
    else
      allocate(config%orientations(4,n), source=0.0_dp)
      config%orientations(1,:) = 1.0_dp
    end if
    end if

    config%particles_file = 'particles.csv'
    config%contacts_file = ''
    config%diagnostics_file = ''
    config%summary_file = ''
    config%snapshot_prefix = ''
    config%checkpoint_file = ''
    config%restart_file = ''
    config%wheel_file = ''
    config%wheel_signature = ''
    if (table%has_key('output')) then
      call get_section(table, 'output', section, error)
      if (allocated(error)) return
      call check_keys(section, [character(len=20) :: 'particles_file', 'contacts_file', &
        'diagnostics_file','summary_file','snapshot_prefix','snapshot_interval','wheel_file', &
        'wheel_interval'], 'output.', error)
      if (allocated(error)) return
      if (section%has_key('particles_file')) then
        call get_value(section, 'particles_file', config%particles_file, stat=stat)
        if (stat /= 0) then
          error = 'output.particles_file must be a string.'
          return
        end if
        if (len_trim(config%particles_file) == 0) then
          error = 'output.particles_file must not be empty.'
          return
        end if
      end if
      if (section%has_key('contacts_file')) then
        call get_value(section, 'contacts_file', config%contacts_file, stat=stat)
        if (stat /= 0) then
          error = 'output.contacts_file must be a string.'
          return
        end if
        if (len_trim(config%contacts_file) == 0) then
          error = 'output.contacts_file must not be empty when specified.'
          return
        end if
        if (config%contacts_file == config%particles_file) then
          error = 'output.contacts_file and output.particles_file must differ.'
          return
        end if
      end if
      call read_path(section,'diagnostics_file',config%diagnostics_file,error)
      call read_path(section,'summary_file',config%summary_file,error)
      call read_path(section,'snapshot_prefix',config%snapshot_prefix,error)
      if (section%has_key('snapshot_interval')) &
        call read_integer(section,'snapshot_interval',config%snapshot_interval,1,error)
      if ((config%snapshot_interval > 0) .neqv. (len(config%snapshot_prefix) > 0)) &
        error = 'output.snapshot_prefix and snapshot_interval must be specified together.'
      if (allocated(error)) return
      if (len(config%diagnostics_file) > 0) then
        if (config%diagnostics_file == config%particles_file .or. config%diagnostics_file == config%contacts_file) &
          error = 'output filenames must differ.'
      end if
      if (len(config%summary_file) > 0) then
        if (config%summary_file == config%particles_file .or. config%summary_file == config%contacts_file .or. &
          config%summary_file == config%diagnostics_file) error = 'output filenames must differ.'
      end if
      call read_path(section,'wheel_file',config%wheel_file,error)
      if (section%has_key('wheel_interval')) &
        call read_integer(section,'wheel_interval',config%wheel_interval,1,error)
      if (allocated(error)) return
      if (section%has_key('wheel_interval') .and. len(config%wheel_file) == 0) &
        error = 'output.wheel_interval requires output.wheel_file.'
      if (len(config%wheel_file) > 0) then
        if (config%wheel_file == config%particles_file .or. config%wheel_file == config%contacts_file .or. &
          config%wheel_file == config%diagnostics_file .or. config%wheel_file == config%summary_file) &
          error = 'output filenames must differ.'
        if (.not. table%has_key('wheel')) error = 'output.wheel_file requires [wheel].'
      end if
      if (allocated(error)) return
    end if
    if (table%has_key('checkpoint')) then
      call get_section(table,'checkpoint',section,error)
      if (allocated(error)) return
      call check_keys(section,[character(len=16) :: 'file','interval','restart','resume'],'checkpoint.',error)
      call read_path(section,'file',config%checkpoint_file,error)
      call read_path(section,'restart',config%restart_file,error)
      if (section%has_key('interval')) call read_integer(section,'interval',config%checkpoint_interval,1,error)
      if (config%checkpoint_interval > 0 .and. len(config%checkpoint_file) == 0) &
        error = 'checkpoint.interval requires checkpoint.file.'
      if (allocated(error)) return
      if (section%has_key('resume')) then
        call get_value(section,'resume',resume,stat=stat)
        if (stat /= 0 .or. .not. allocated(resume)) then
          error = 'checkpoint.resume must be "off" or "auto".'
          return
        end if
        if (resume /= 'off' .and. resume /= 'auto') then
          error = 'checkpoint.resume must be "off" or "auto".'
          return
        end if
        config%resume = resume
      end if
      if (config%resume == 'auto' .and. len(config%checkpoint_file) == 0) then
        error = 'checkpoint.resume = "auto" requires checkpoint.file (the checkpoint to continue from).'
        return
      end if
      if (len(config%checkpoint_file) > 0) then
        if (config%checkpoint_file == config%particles_file .or. config%checkpoint_file == config%contacts_file .or. &
            config%checkpoint_file == config%diagnostics_file .or. config%checkpoint_file == config%summary_file .or. &
            config%checkpoint_file == config%wheel_file) &
          error = 'checkpoint.file must differ from output files.'
      end if
    end if
    call read_contact_settings(table, config%contact, error)
    if (allocated(error)) return
    call read_cohesive_settings(table, config%contact, error)
    if (allocated(error)) return
    if (config%contact%adhesion%clump_merge_given .and. len(config%shape_file) == 0 .and. &
        size(config%shape_files) == 0) then
      error = 'adhesion.clump_merge_ratio applies only to rigid clumps (particles.shape_file or shape_files).'
      return
    end if
    if (table%has_key('deposition')) call read_deposition_settings(table,config,error)
    if (allocated(error)) return
    call validate_domain(config, error)
    if (allocated(error)) return
    if (table%has_key('vibration')) call read_vibration_settings(table,config,error)
    if (allocated(error)) return
    if (table%has_key('tribocharging')) call read_tribocharging_settings(table,config,error)
    if (allocated(error)) return
    if (table%has_key('levelset')) call read_levelset_settings(table,config,error)
    if (allocated(error)) return
    if (table%has_key('wheel')) call read_wheel_settings(table,config,error)
    if (allocated(error)) return
    call keep_physical_settings(table)
    call digest_long_arrays(table, config)
    config%signature = toml_serialize(table)
    config%restart_signature = config%signature
  end subroutine decode_config

  subroutine keep_physical_settings(table)
    type(toml_table), intent(inout) :: table
    type(toml_table), pointer :: section

    ! Bind checkpoints to every physical/deposition setting; output paths,
    ! restart controls and the final step limit may change on continuation.
    ! [wheel] is bound separately (wheel_signature in the checkpoint's wheel block).
    call table%delete('output')
    call table%delete('checkpoint')
    call table%delete('wheel')
    call get_value(table,'run',section)
    call section%delete('steps')
  end subroutine keep_physical_settings

  ! toml-f serializes in quadratic time, so long explicit particle arrays enter
  ! the signature as their length and a hash of the parsed values. Inputs up to
  ! 2000 rows keep their exact text (as in earlier checkpoints).
  subroutine digest_long_arrays(table, config)
    type(toml_table), intent(inout) :: table
    type(config_t), intent(in) :: config
    type(toml_table), pointer :: section

    if (.not. allocated(config%positions)) return
    if (size(config%positions, 2) <= longest_text_array) return
    call get_value(table, 'particles', section)
    if (.not. associated(section)) return
    call replace('positions', real_digest(reshape(config%positions, [size(config%positions)])))
    if (allocated(config%velocities)) &
      call replace('velocities', real_digest(reshape(config%velocities, [size(config%velocities)])))
    if (allocated(config%angular_velocities)) call replace('angular_velocities', &
      real_digest(reshape(config%angular_velocities, [size(config%angular_velocities)])))
    if (allocated(config%orientations)) &
      call replace('orientations', real_digest(reshape(config%orientations, [size(config%orientations)])))
    if (allocated(config%radii)) call replace('radii', real_digest(config%radii))
    if (allocated(config%shape_ids)) call replace('shape_ids', integer_digest(config%shape_ids))
  contains
    subroutine replace(key, text)
      character(len=*), intent(in) :: key, text

      if (.not. section%has_key(key)) return
      call section%delete(key)
      call set_value(section, key, text)
    end subroutine replace
  end subroutine digest_long_arrays

  ! Count and two polynomial hashes (moduli below 2**31) of 32-bit words.
  function real_digest(values) result(text)
    real(dp), intent(in) :: values(:)
    character(len=:), allocatable :: text
    integer(int32) :: halves(2)
    integer(i64) :: hashes(2)
    integer :: k, m

    hashes = 0
    do k = 1, size(values)
      halves = transfer(values(k), halves)
      do m = 1, 2
        call mix(hashes, iand(int(halves(m), i64), 4294967295_i64))
      end do
    end do
    text = digest_text(size(values), hashes)
  end function real_digest

  function integer_digest(values) result(text)
    integer, intent(in) :: values(:)
    character(len=:), allocatable :: text
    integer(i64) :: hashes(2)
    integer :: k

    hashes = 0
    do k = 1, size(values)
      call mix(hashes, iand(int(values(k), i64), 4294967295_i64))
    end do
    text = digest_text(size(values), hashes)
  end function integer_digest

  pure subroutine mix(hashes, word)
    integer(i64), intent(inout) :: hashes(2)
    integer(i64), intent(in) :: word

    hashes(1) = modulo(hashes(1)*1000003_i64+word, 2147483647_i64)
    hashes(2) = modulo(hashes(2)*1000033_i64+word, 2147483629_i64)
  end subroutine mix

  function digest_text(count, hashes) result(text)
    integer, intent(in) :: count
    integer(i64), intent(in) :: hashes(2)
    character(len=:), allocatable :: text
    character(len=64) :: buffer

    write(buffer, '(a,i0,a,z8.8,z8.8)') 'digest:', count, ':', hashes
    text = trim(buffer)
  end function digest_text

  subroutine read_vibration_settings(table,config,error)
    type(toml_table), intent(inout) :: table
    type(config_t), intent(inout) :: config
    character(len=:), allocatable, intent(inout) :: error
    type(toml_table), pointer :: section
    real(dp) :: frequency, amplitude
    call get_section(table,'vibration',section,error)
    if (allocated(error)) return
    call check_keys(section,[character(len=16) :: 'amplitude','frequency_hz','start_time', &
      'cycles','ramp_cycles'],'vibration.',error)
    call read_vector(section,'amplitude','vibration.amplitude',config%vibration%amplitude,error)
    call read_real(section,'frequency_hz','vibration.frequency_hz',config%vibration%frequency_hz,error)
    if (section%has_key('start_time')) &
      call read_real(section,'start_time','vibration.start_time',config%vibration%start_time,error)
    if (section%has_key('cycles')) call read_integer(section,'cycles',config%vibration%cycles,1,error)
    if (section%has_key('ramp_cycles')) call read_integer(section,'ramp_cycles',config%vibration%ramp_cycles,1,error)
    if (allocated(error)) return
    frequency = config%vibration%frequency_hz
    amplitude = maxval(abs(config%vibration%amplitude))
    if (frequency <= 0 .or. config%vibration%start_time < 0) then
      error = 'vibration.frequency_hz must be positive and start_time nonnegative.'
      return
    end if
    if (config%vibration%ramp_cycles > config%vibration%cycles/2) then
      error = 'vibration.cycles must be at least twice ramp_cycles.'
      return
    end if
    if (frequency > 0.05_dp/config%dt) then
      error = 'vibration requires at least 20 integration steps per cycle; reduce run.dt.'
      return
    end if
    if (frequency < real(config%vibration%cycles,dp)/huge(1.0_dp) .or. &
        frequency > sqrt(huge(1.0_dp))/100) then
      error = 'vibration frequency is outside the finite numerical range.'
      return
    end if
    if (amplitude > huge(1.0_dp)/max(1.0_dp,(100*frequency)**2)) then
      error = 'vibration amplitude and frequency produce non-finite box motion.'
      return
    end if
    config%vibration%enabled = .true.
    if (.not. ieee_is_finite(vibration_end(config%vibration))) &
      error = 'vibration end time must be finite.'
    if (config%deposition%mode == 'rain') error = 'vibration currently supports settle, settle_then_adhere or explicit particles.'
  end subroutine read_vibration_settings

  subroutine read_tribocharging_settings(table,config,error)
    type(toml_table), intent(inout) :: table
    type(config_t), intent(inout) :: config
    character(len=:), allocatable, intent(inout) :: error
    type(toml_table), pointer :: section
    character(len=:), allocatable :: name
    type(toml_key), allocatable :: keys(:)
    integer(i64) :: sign_value
    integer :: stat
    call get_section(table,'tribocharging',section,error)
    if (allocated(error)) return
    call check_keys(section,[character(len=24) :: 'model','stochastic','seed','site_length','patch_length', &
      'donor_fraction','acceptor_fraction','transfer_probability','carrier_sign','area_scale', &
      'repelling_field','breakdown_field','breakdown','area_increment','field','coulomb_force','cutoff', &
      'floor_exchange','floor_donor_fraction','floor_acceptor_fraction'], &
      'tribocharging.',error)
    if (allocated(error)) return
    call get_value(section,'model',name,stat=stat)
    if (stat /= 0 .or. .not. allocated(name)) then
      error = 'tribocharging.model must be "none" or "donor_acceptor".'
      return
    end if
    associate (t => config%tribocharging)
      select case (name)
      case ('none')
        call section%get_keys(keys)
        if (size(keys) > 1) error = 'tribocharging.model="none" cannot include model parameters.'
        return
      case ('donor_acceptor')
        t%model = name
      case default
        error = 'tribocharging.model must be "none" or "donor_acceptor".'
        return
      end select
      if (config%contact%normal == 'none') then
        error = '[tribocharging] requires an active contact.normal model.'
        return
      end if
      if (len(config%shape_file) > 0 .or. size(config%shape_files) > 0) then
        error = '[tribocharging] supports spheres only; rigid clumps are not implemented.'
        return
      end if
      call read_real(section,'site_length','tribocharging.site_length',t%site_length,error)
      call read_real(section,'donor_fraction','tribocharging.donor_fraction',t%donor_fraction,error)
      call read_real(section,'acceptor_fraction','tribocharging.acceptor_fraction',t%acceptor_fraction,error)
      call read_real(section,'transfer_probability','tribocharging.transfer_probability', &
        t%transfer_probability,error)
      if (allocated(error)) return
      t%patch_length = t%site_length
      if (section%has_key('patch_length')) &
        call read_real(section,'patch_length','tribocharging.patch_length',t%patch_length,error)
      if (section%has_key('area_scale')) &
        call read_real(section,'area_scale','tribocharging.area_scale',t%area_scale,error)
      if (section%has_key('repelling_field')) &
        call read_real(section,'repelling_field','tribocharging.repelling_field',t%repelling_field,error)
      if (section%has_key('breakdown_field')) &
        call read_real(section,'breakdown_field','tribocharging.breakdown_field',t%breakdown_field,error)
      if (section%has_key('breakdown')) then
        call get_value(section,'breakdown',name,stat=stat)
        if (stat /= 0) name = ''
        select case (name)
        case ('upper','lower','stochastic')
          t%breakdown = name
        case default
          error = 'tribocharging.breakdown must be "upper", "lower" or "stochastic".'
        end select
      end if
      if (section%has_key('area_increment')) then
        call get_value(section,'area_increment',name,stat=stat)
        if (stat /= 0) name = ''
        select case (name)
        case ('new_maximum','any_increase')
          t%area_increment = name
        case default
          error = 'tribocharging.area_increment must be "new_maximum" or "any_increase".'
        end select
      end if
      if (section%has_key('field')) then
        call get_value(section,'field',name,stat=stat)
        if (stat /= 0) name = ''
        select case (name)
        case ('pair','local')
          t%field = name
        case default
          error = 'tribocharging.field must be "pair" or "local".'
        end select
      end if
      if (section%has_key('coulomb_force')) then
        call get_value(section,'coulomb_force',t%coulomb_force,stat=stat)
        if (stat /= 0) error = 'tribocharging.coulomb_force must be a boolean.'
      end if
      if (section%has_key('cutoff')) call read_real(section,'cutoff','tribocharging.cutoff',t%cutoff,error)
      if (allocated(error)) return
      if (t%cutoff < 0) then
        error = 'tribocharging.cutoff must be nonnegative (0: five times the largest radius).'
        return
      else if (t%cutoff > 0 .and. t%field /= 'local' .and. .not. t%coulomb_force) then
        error = 'tribocharging.cutoff requires field = "local" or coulomb_force = true.'
        return
      end if
      t%floor_donor_fraction = t%donor_fraction
      t%floor_acceptor_fraction = t%acceptor_fraction
      if (section%has_key('floor_donor_fraction')) call read_real(section,'floor_donor_fraction', &
        'tribocharging.floor_donor_fraction',t%floor_donor_fraction,error)
      if (section%has_key('floor_acceptor_fraction')) call read_real(section,'floor_acceptor_fraction', &
        'tribocharging.floor_acceptor_fraction',t%floor_acceptor_fraction,error)
      if (section%has_key('seed')) call read_integer(section,'seed',t%seed,0,error)
      if (allocated(error)) return
      if (section%has_key('carrier_sign')) then
        call get_value(section,'carrier_sign',sign_value,stat=stat)
        if (stat /= 0) sign_value = 0
        if (sign_value /= 1_i64 .and. sign_value /= -1_i64) then
          error = 'tribocharging.carrier_sign must be -1 (electrons) or 1.'
          return
        end if
        t%carrier_sign = int(sign_value)
      end if
      if (section%has_key('stochastic')) then
        call get_value(section,'stochastic',t%stochastic,stat=stat)
        if (stat /= 0) error = 'tribocharging.stochastic must be a boolean.'
      end if
      if (section%has_key('floor_exchange')) then
        call get_value(section,'floor_exchange',t%floor_exchange,stat=stat)
        if (stat /= 0) error = 'tribocharging.floor_exchange must be a boolean.'
      end if
      if (allocated(error)) return
      if (t%site_length < 1.0e-11_dp .or. t%patch_length < t%site_length) then
        error = 'tribocharging.site_length must be at least 1e-11 m and patch_length at least site_length.'
      else if (t%patch_length/t%site_length > 1.0e4_dp) then
        error = 'tribocharging.patch_length must not exceed 1e4 site lengths.'
      else if (min(t%donor_fraction,t%acceptor_fraction) < 0 .or. t%donor_fraction+t%acceptor_fraction > 1) then
        error = 'tribocharging donor and acceptor fractions must be nonnegative and sum to at most 1.'
      else if (min(t%floor_donor_fraction,t%floor_acceptor_fraction) < 0 .or. &
          t%floor_donor_fraction+t%floor_acceptor_fraction > 1) then
        error = 'tribocharging floor fractions must be nonnegative and sum to at most 1.'
      else if (t%transfer_probability < 0 .or. t%transfer_probability > 1) then
        error = 'tribocharging.transfer_probability must lie in [0, 1].'
      else if (t%area_scale <= 0) then
        error = 'tribocharging.area_scale must be positive.'
      else if (t%repelling_field < 0 .or. t%breakdown_field < 0) then
        error = 'tribocharging.repelling_field and breakdown_field must be nonnegative (0 disables them).'
      else if (t%breakdown_field <= 0 .and. section%has_key('breakdown')) then
        error = 'tribocharging.breakdown requires a positive breakdown_field.'
      else if (.not. t%floor_exchange .and. (section%has_key('floor_donor_fraction') .or. &
          section%has_key('floor_acceptor_fraction'))) then
        error = 'tribocharging floor fractions require floor_exchange = true.'
      end if
    end associate
  end subroutine read_tribocharging_settings

  subroutine read_wheel_settings(table,config,error)
    type(toml_table), intent(inout) :: table
    type(config_t), intent(inout) :: config
    character(len=:), allocatable, intent(inout) :: error
    type(toml_table), pointer :: section
    character(len=:), allocatable :: name
    real(dp) :: slip, rmax, gap, young, outer
    integer :: stat
    call get_section(table,'wheel',section,error)
    if (allocated(error)) return
    call check_keys(section,[character(len=24) :: 'radius','width','center','speed','slip','angular_velocity', &
      'start_time','ramp_time','vertical','load','mass','friction','adhesion','grousers','grouser_height', &
      'grouser_thickness','initial_angle','levelset_search_margin'],'wheel.',error)
    if (allocated(error)) return
    if (config%contact%normal == 'none') then
      error = '[wheel] requires an active contact.normal model.'
    else if (table%has_key('deposition')) then
      error = '[wheel] cannot be combined with [deposition]; load the bed with explicit positions or a checkpoint.'
    else if (config%vibration%enabled) then
      error = '[wheel] cannot be combined with [vibration].'
    else if (config%tribocharging%model /= 'none') then
      error = '[wheel] cannot be combined with [tribocharging].'
    end if
    if (allocated(error)) return
    if (section%has_key('levelset_search_margin')) then
      call read_real(section,'levelset_search_margin','wheel.levelset_search_margin', &
        config%wheel_levelset_search_margin,error)
      if (allocated(error)) return
      if (len(config%shape_file) == 0 .and. size(config%shape_files) == 0) then
        error = 'wheel.levelset_search_margin requires level-set (GRAINLS1) shape files.'
      else if (config%wheel_levelset_search_margin <= 0) then
        error = 'wheel.levelset_search_margin must be positive.'
      else if (config%levelset_contact_radius_ratio < 2*config%wheel_levelset_search_margin) then
        error = 'levelset.contact_radius_ratio must be at least twice wheel.levelset_search_margin.'
      end if
      if (allocated(error)) return
    end if
    associate (w => config%domain%wheel)
      call read_real(section,'radius','wheel.radius',w%radius,error)
      call read_vector(section,'center','wheel.center',w%initial_center,error)
      call read_real(section,'speed','wheel.speed',w%speed,error)
      if (section%has_key('width')) call read_real(section,'width','wheel.width',w%width,error)
      if (section%has_key('start_time')) call read_real(section,'start_time','wheel.start_time',w%start_time,error)
      if (section%has_key('ramp_time')) call read_real(section,'ramp_time','wheel.ramp_time',w%ramp_time,error)
      if (section%has_key('initial_angle')) &
        call read_real(section,'initial_angle','wheel.initial_angle',w%initial_angle,error)
      if (section%has_key('grousers')) call read_integer(section,'grousers',w%grousers,0,error)
      if (allocated(error)) return
      if (w%radius <= 0) then
        error = 'wheel.radius must be positive.'
      else if (w%width < 0) then
        error = 'wheel.width must be nonnegative (0: the rim spans the periodic y length).'
      else if (w%speed < 0) then
        error = 'wheel.speed must be nonnegative (the wheel rolls along +x).'
      else if (w%start_time < 0 .or. w%ramp_time < 0) then
        error = 'wheel.start_time and wheel.ramp_time must be nonnegative.'
      else if (w%grousers > 360) then
        error = 'wheel.grousers must be between 0 and 360.'
      end if
      if (allocated(error)) return

      if (section%has_key('slip') .eqv. section%has_key('angular_velocity')) then
        error = 'wheel requires exactly one of slip and angular_velocity.'
        return
      end if
      if (section%has_key('slip')) then
        call read_real(section,'slip','wheel.slip',slip,error)
        if (allocated(error)) return
        if (slip < 0 .or. slip >= 1) then
          error = 'wheel.slip must be in [0, 1).'
          return
        end if
        w%target_spin = w%speed/(w%radius*(1-slip))
      else
        call read_real(section,'angular_velocity','wheel.angular_velocity',w%target_spin,error)
        if (allocated(error)) return
      end if

      name = 'fixed'
      if (section%has_key('vertical')) then
        call get_value(section,'vertical',name,stat=stat)
        if (stat /= 0 .or. .not. allocated(name)) name = ''
      end if
      select case (name)
      case ('fixed')
        if (section%has_key('load') .or. section%has_key('mass')) &
          error = 'wheel.load and wheel.mass apply only to vertical = "load".'
      case ('load')
        w%load_mode = .true.
        call read_real(section,'load','wheel.load',w%load,error)
        call read_real(section,'mass','wheel.mass',w%mass,error)
        if (.not. allocated(error) .and. (w%load <= 0 .or. w%mass <= 0)) &
          error = 'wheel.load and wheel.mass must be positive.'
      case default
        error = 'wheel.vertical must be "fixed" or "load".'
      end select
      if (allocated(error)) return

      config%contact%wheel_friction = config%contact%friction
      if (section%has_key('friction')) then
        call read_real(section,'friction','wheel.friction',config%contact%wheel_friction,error)
        if (allocated(error)) return
        if (config%contact%wheel_friction < 0) then
          error = 'wheel.friction must be nonnegative.'
          return
        end if
      end if
      if (section%has_key('adhesion')) then
        call get_value(section,'adhesion',config%contact%wheel_adhesion,stat=stat)
        if (stat /= 0) then
          error = 'wheel.adhesion must be a boolean.'
        else if (config%contact%adhesion%model == 'none') then
          error = 'wheel.adhesion requires an [adhesion] model.'
        end if
        if (allocated(error)) return
      end if

      if (w%grousers > 0) then
        call read_real(section,'grouser_height','wheel.grouser_height',w%grouser_height,error)
        call read_real(section,'grouser_thickness','wheel.grouser_thickness',w%grouser_thickness,error)
        if (allocated(error)) return
        if (w%grouser_height <= 0 .or. w%grouser_thickness <= 0) then
          error = 'wheel.grouser_height and grouser_thickness must be positive.'
        else if (w%grouser_thickness >= w%radius) then
          error = 'wheel.grouser_thickness must be smaller than wheel.radius.'
        end if
      else if (section%has_key('grouser_height') .or. section%has_key('grouser_thickness')) then
        error = 'wheel.grouser_height and grouser_thickness require grousers > 0.'
      end if
      if (allocated(error)) return

      ! One wheel image per sphere: the contact envelope must fit in half a period.
      rmax = config%radius
      if (size(config%radii) > 0) rmax = max(rmax, maxval(config%radii))
      gap = 0
      if (config%contact%adhesion%model == 'jkr' .and. config%contact%wheel_adhesion) then
        young = 1/((1-config%contact%poisson**2)/config%contact%young + &
          (1-config%contact%wall_poisson**2)/config%contact%wall_young)
        gap = jkr_gap(rmax,young,config%contact%adhesion%work)
      end if
      outer = wheel_outer_radius(w)
      if (w%width <= 0 .and. .not. config%domain%periodic(2)) then
        error = 'wheel.width = 0 (the rim spans the y period) requires periodic y.'
      else if (config%domain%periodic(1) .and. config%domain%lengths(1) <= 2*outer+4*rmax+2*gap) then
        error = 'domain.lengths x must exceed the wheel diameter including grousers plus four particle radii ' &
          //'(unique wheel image).'
      else if (config%domain%periodic(2) .and. w%width > 0 .and. &
          config%domain%lengths(2) <= w%width+4*rmax+2*gap) then
        error = 'domain.lengths y must exceed wheel.width plus four particle radii (unique wheel image).'
      end if
      if (allocated(error)) return
      w%reach_margin = gap
      w%enabled = .true.
      w%center = w%initial_center
      w%angle = w%initial_angle
      if (config%domain%floor%enabled) then
        if (wheel_floor_clearance(w, config%domain%floor) <= 0) then
          error = 'The wheel overlaps the floor at the start; raise wheel.center.'
          return
        end if
      end if
    end associate
    config%wheel_signature = toml_serialize(section)
  end subroutine read_wheel_settings

  subroutine read_levelset_settings(table,config,error)
    type(toml_table), intent(inout) :: table
    type(config_t), intent(inout) :: config
    character(len=:), allocatable, intent(inout) :: error
    type(toml_table), pointer :: section
    if (len(config%shape_file) == 0 .and. size(config%shape_files) == 0) then
      error = '[levelset] applies only to level-set bodies (particles.shape_file or shape_files).'
      return
    end if
    call get_section(table,'levelset',section,error)
    if (allocated(error)) return
    call check_keys(section,[character(len=24) :: 'patch_ratio','contact_radius_ratio','search_margin', &
      'list_skin'],'levelset.',error)
    if (allocated(error)) return
    if (section%has_key('patch_ratio')) &
      call read_real(section,'patch_ratio','levelset.patch_ratio',config%levelset_patch_ratio,error)
    if (section%has_key('contact_radius_ratio')) call read_real(section,'contact_radius_ratio', &
      'levelset.contact_radius_ratio',config%levelset_contact_radius_ratio,error)
    if (section%has_key('search_margin')) &
      call read_real(section,'search_margin','levelset.search_margin',config%levelset_search_margin,error)
    if (section%has_key('list_skin')) &
      call read_real(section,'list_skin','levelset.list_skin',config%levelset_list_skin,error)
    if (allocated(error)) return
    if (config%levelset_list_skin < 0) then
      error = 'levelset.list_skin must be zero or positive.'
      return
    end if
    if (config%levelset_patch_ratio <= 0 .or. config%levelset_contact_radius_ratio <= 0 .or. &
        config%levelset_search_margin <= 0) then
      error = 'levelset.patch_ratio, contact_radius_ratio and search_margin must be positive.'
      return
    end if
    if (config%levelset_contact_radius_ratio < 2*config%levelset_search_margin) &
      error = 'levelset.contact_radius_ratio must be at least twice search_margin.'
    config%levelset_given = .true.
  end subroutine read_levelset_settings

  subroutine resolve_path(filename,path)
    character(len=*), intent(in) :: filename
    character(len=:), allocatable, intent(inout) :: path
    integer :: slash
    if (len(path) == 0) return
    if (path(1:1) == '/') return
    slash = scan(filename,'/',back=.true.)
    if (slash > 0) path = filename(:slash)//path
  end subroutine

  subroutine read_path(section,key,path,error)
    type(toml_table), intent(inout) :: section
    character(len=*), intent(in) :: key
    character(len=:), allocatable, intent(inout) :: path,error
    integer :: stat
    if (allocated(error) .or. .not. section%has_key(key)) return
    call get_value(section,key,path,stat=stat)
    if (stat /= 0) then
      error = key//' must be a string.'
    else if (len_trim(path) == 0) then
      error = key//' must not be empty.'
    end if
  end subroutine

  subroutine read_integer(section,key,value,minimum,error)
    type(toml_table), intent(inout) :: section
    character(len=*), intent(in) :: key
    integer, intent(inout) :: value
    integer, intent(in) :: minimum
    character(len=:), allocatable, intent(inout) :: error
    integer(i64) :: parsed
    integer :: stat
    if (allocated(error)) return
    call get_value(section,key,parsed,stat=stat)
    if (stat /= 0) then
      error = key//' must be an integer.'
    else if (parsed < minimum .or. parsed > huge(value)-1) then
      error = key//' is outside the supported integer range.'
    else
      value = int(parsed)
    end if
  end subroutine

  subroutine read_radii(section,radii,error)
    type(toml_table), intent(inout) :: section
    real(dp), intent(inout) :: radii(:)
    character(len=:), allocatable, intent(inout) :: error
    type(toml_array), pointer :: array
    integer :: i,stat
    if (allocated(error)) return
    call get_value(section,'radii',array,requested=.false.,stat=stat)
    if (stat /= 0 .or. .not. associated(array)) then
      error = 'particles.radii must be an array.'
      return
    end if
    if (toml_len(array) /= size(radii)) then
      error = 'particles.radii must have one radius per position.'
      return
    end if
    do i=1,size(radii)
      call get_value(array,i,radii(i),stat=stat)
      if (stat /= 0) then
        error = 'particles.radii entries must be real numbers.'
        return
      end if
    end do
    if (any(.not. ieee_is_finite(radii)) .or. any(radii <= 0)) error = 'particles.radii must be finite and positive.'
  end subroutine

  subroutine read_particle_source(section,config,error)
    type(toml_table), intent(inout) :: section
    type(config_t), intent(inout) :: config
    character(len=:), allocatable, intent(inout) :: error
    character(len=:), allocatable :: name
    integer :: stat
    if (allocated(error)) return
    if (section%has_key('positions') .or. section%has_key('velocities') .or. section%has_key('angular_velocities') &
        .or. section%has_key('radii') .or. section%has_key('orientations')) then
      error = 'Generated deposition cannot also specify explicit particle arrays.'
      return
    end if
    call read_integer(section,'count',config%deposition%count,1,error)
    if (allocated(error)) return
    if (section%has_key('distribution')) then
      call get_value(section,'distribution',name,stat=stat)
      if (stat /= 0) then
        error = 'particles.distribution must be a string.'
        return
      end if
      select case (name)
      case ('fixed','uniform','normal','lognormal','loguniform','histogram')
        config%deposition%distribution = name
      case default
        error = 'particles.distribution must be fixed, uniform, normal, lognormal, loguniform or histogram.'
        return
      end select
    end if
    if (config%deposition%distribution == 'fixed') then
      if (section%has_key('radius_min') .or. section%has_key('radius_max') .or. section%has_key('log_sigma') .or. &
          section%has_key('radius_std') .or. section%has_key('bounds_mode') .or. section%has_key('radius_edges') .or. &
          section%has_key('radius_weights')) &
        error = 'Fixed radii do not accept distribution parameters.'
      config%deposition%radius_min = config%radius
      config%deposition%radius_max = config%radius
      return
    end if
    call read_real(section,'radius_min','particles.radius_min',config%deposition%radius_min,error)
    call read_real(section,'radius_max','particles.radius_max',config%deposition%radius_max,error)
    if (allocated(error)) return
    if (config%deposition%radius_min <= 0 .or. &
        config%deposition%radius_max <= config%deposition%radius_min) then
      error = 'Require 0 < radius_min < radius_max.'
      return
    end if
    if (section%has_key('bounds_mode')) then
      call get_value(section,'bounds_mode',name,stat=stat)
      if (stat /= 0) then
        error = 'particles.bounds_mode must be a string.'
        return
      end if
      if (name /= 'clip' .and. name /= 'truncate') then
        error = 'particles.bounds_mode must be clip or truncate.'
        return
      end if
      config%deposition%bounds_mode = name
    end if
    if (section%has_key('log_sigma') .and. config%deposition%distribution /= 'lognormal') &
      error = 'log_sigma applies only to a lognormal distribution.'
    if (section%has_key('radius_std') .and. config%deposition%distribution /= 'normal') &
      error = 'radius_std applies only to a normal distribution.'
    if ((section%has_key('radius_edges') .or. section%has_key('radius_weights')) .and. &
        config%deposition%distribution /= 'histogram') &
      error = 'radius_edges and radius_weights apply only to a histogram distribution.'
    if (allocated(error)) return
    select case (config%deposition%distribution)
    case ('normal','lognormal')
      if (config%deposition%distribution == 'normal') then
        call read_real(section,'radius_std','particles.radius_std',config%deposition%radius_std,error)
        if (allocated(error)) return
        if (config%deposition%radius_std <= 0) error = 'particles.radius_std must be positive.'
      else
        if (section%has_key('log_sigma')) &
          call read_real(section,'log_sigma','particles.log_sigma',config%deposition%log_sigma,error)
        if (allocated(error)) return
        if (config%deposition%log_sigma <= 0) error = 'particles.log_sigma must be positive.'
      end if
      if (allocated(error)) return
      if (config%deposition%bounds_mode == 'truncate') then
        if (config%radius < config%deposition%radius_min .or. config%radius > config%deposition%radius_max) &
          error = 'Normal mean / lognormal median (particles.radius) must be inside the truncation bounds.'
      end if
    case ('histogram')
      call read_radius_histogram(section,config%deposition,error)
    end select
  end subroutine

  subroutine read_radius_histogram(section,settings,error)
    type(toml_table), intent(inout) :: section
    type(deposition_t), intent(inout) :: settings
    character(len=:), allocatable, intent(inout) :: error
    real(dp), allocatable :: weights(:), log_weights(:)
    logical, allocatable :: active(:)
    real(dp) :: lower,upper,width,peak,total
    integer :: i,n
    call read_real_list(section,'radius_edges',settings%radius_edges,error)
    call read_real_list(section,'radius_weights',weights,error)
    if (allocated(error)) return
    n = size(weights)
    if (n < 1 .or. size(settings%radius_edges) /= n+1) then
      error = 'particles.radius_edges must have one more entry than the nonempty radius_weights.'
      return
    end if
    if (any(settings%radius_edges <= 0) .or. &
        any(settings%radius_edges(2:) <= settings%radius_edges(:n))) then
      error = 'particles.radius_edges must be positive and strictly increasing.'
      return
    end if
    if (any(weights < 0) .or. .not. any(weights > 0)) then
      error = 'particles.radius_weights must be nonnegative with at least one positive entry.'
      return
    end if
    allocate(log_weights(n),active(n),settings%radius_cdf(n))
    active = .false.
    log_weights = 0
    do i=1,n
      if (weights(i) <= 0) cycle
      lower = settings%radius_edges(i)
      upper = settings%radius_edges(i+1)
      log_weights(i) = log(weights(i))
      if (settings%bounds_mode == 'truncate') then
        width = min(upper,settings%radius_max)-max(lower,settings%radius_min)
        if (width <= 0) cycle
        ! Weights are bin probabilities/counts, not probability densities.
        ! Restrict each bin's uniform density to the permitted interval.
        log_weights(i) = log_weights(i)+log(width)-log(upper-lower)
      end if
      active(i) = .true.
    end do
    if (.not. any(active)) then
      error = 'Histogram has no positive probability inside radius_min/radius_max.'
      return
    end if
    ! Normalize after restricting support; logs avoid overflowing a sum of
    ! large counts or losing all retained mass when excluded counts dominate.
    peak = maxval(log_weights,mask=active)
    total = 0
    do i=1,n
      if (active(i)) total = total+exp(log_weights(i)-peak)
      settings%radius_cdf(i) = total
    end do
    settings%radius_cdf = settings%radius_cdf/total
  end subroutine

  subroutine read_real_list(section,key,values,error)
    type(toml_table), intent(inout) :: section
    character(len=*), intent(in) :: key
    real(dp), allocatable, intent(out) :: values(:)
    character(len=:), allocatable, intent(inout) :: error
    type(toml_array), pointer :: array
    integer :: i,stat
    if (allocated(error)) return
    call get_value(section,key,array,requested=.false.,stat=stat)
    if (stat /= 0 .or. .not. associated(array)) then
      error = 'particles.'//key//' must be an array of finite numbers.'
      return
    end if
    allocate(values(toml_len(array)))
    do i=1,size(values)
      call get_value(array,i,values(i),stat=stat)
      if (stat /= 0) then
        error = 'particles.'//key//' must contain only numbers.'
        return
      end if
      if (.not. ieee_is_finite(values(i))) then
        error = 'particles.'//key//' must contain only finite numbers.'
        return
      end if
    end do
  end subroutine

  subroutine read_deposition_settings(table,config,error)
    type(toml_table), intent(inout) :: table
    type(config_t), intent(inout) :: config
    character(len=:), allocatable, intent(inout) :: error
    type(toml_table), pointer :: section
    character(len=:), allocatable :: mode,scope
    integer :: stat
    call get_section(table,'deposition',section,error)
    if (allocated(error)) return
    call check_keys(section,[character(len=32) :: 'mode','seed','interval','height','speed','kinetic_tolerance', &
      'force_tolerance','overlap_tolerance','check_interval','quiet_checks','min_steps', &
      'pre_adhesion_kinetic_tolerance','pre_adhesion_force_tolerance','kinetic_scope'],'deposition.',error)
    if (allocated(error)) return
    call get_value(section,'mode',mode,stat=stat)
    if (stat /= 0) then
      error = 'deposition.mode must be a string.'
      return
    end if
    select case (mode)
    case ('rain','settle','settle_then_adhere')
      config%deposition%mode = mode
    case default
      error = 'deposition.mode must be rain, settle or settle_then_adhere.'
      return
    end select
    if (section%has_key('kinetic_scope')) then
      call get_value(section,'kinetic_scope',scope,stat=stat)
      if (stat /= 0) then
        error = 'deposition.kinetic_scope must be total or translation.'
        return
      end if
      if (scope /= 'total' .and. scope /= 'translation') then
        error = 'deposition.kinetic_scope must be total or translation.'
        return
      end if
      config%deposition%kinetic_scope = scope
    end if
    if (section%has_key('seed')) call read_integer(section,'seed',config%deposition%seed,1,error)
    if (section%has_key('check_interval')) &
      call read_integer(section,'check_interval',config%deposition%check_interval,1,error)
    if (section%has_key('quiet_checks')) call read_integer(section,'quiet_checks',config%deposition%quiet_checks,1,error)
    if (section%has_key('min_steps')) call read_integer(section,'min_steps',config%deposition%min_steps,0,error)
    if (section%has_key('interval')) call read_real(section,'interval','deposition.interval',config%deposition%interval,error)
    if (section%has_key('height')) call read_real(section,'height','deposition.height',config%deposition%height,error)
    if (section%has_key('speed')) call read_real(section,'speed','deposition.speed',config%deposition%speed,error)
    if (section%has_key('kinetic_tolerance')) &
      call read_real(section,'kinetic_tolerance','deposition.kinetic_tolerance',config%deposition%kinetic_tolerance,error)
    if (section%has_key('force_tolerance')) &
      call read_real(section,'force_tolerance','deposition.force_tolerance',config%deposition%force_tolerance,error)
    if (section%has_key('overlap_tolerance')) &
      call read_real(section,'overlap_tolerance','deposition.overlap_tolerance',config%deposition%overlap_tolerance,error)
    if (allocated(error)) return
    config%deposition%pre_adhesion_kinetic_tolerance = config%deposition%kinetic_tolerance
    config%deposition%pre_adhesion_force_tolerance = config%deposition%force_tolerance
    if (section%has_key('pre_adhesion_kinetic_tolerance')) &
      call read_real(section,'pre_adhesion_kinetic_tolerance','deposition.pre_adhesion_kinetic_tolerance', &
        config%deposition%pre_adhesion_kinetic_tolerance,error)
    if (section%has_key('pre_adhesion_force_tolerance')) &
      call read_real(section,'pre_adhesion_force_tolerance','deposition.pre_adhesion_force_tolerance', &
        config%deposition%pre_adhesion_force_tolerance,error)
    if (allocated(error)) return
    if (mode /= 'settle_then_adhere' .and. &
        (section%has_key('pre_adhesion_kinetic_tolerance') .or. section%has_key('pre_adhesion_force_tolerance'))) then
      error = 'Pre-adhesion thresholds apply only to settle_then_adhere.'
      return
    end if
    if (config%deposition%interval <= 0 .or. config%deposition%height <= 0 .or. config%deposition%speed < 0 .or. &
        config%deposition%kinetic_tolerance <= 0 .or. config%deposition%force_tolerance <= 0 .or. &
        config%deposition%overlap_tolerance <= 0 .or. config%deposition%pre_adhesion_kinetic_tolerance <= 0 .or. &
        config%deposition%pre_adhesion_force_tolerance <= 0) then
      error = 'Deposition intervals, height and tolerances must be positive; speed must be nonnegative.'
    else if (.not. all(config%domain%periodic(:2)) .or. .not. config%domain%floor%enabled .or. &
        norm(config%domain%floor%normal-[0.0_dp,0.0_dp,1.0_dp]) > 1e-12_dp .or. &
        any(abs(config%domain%gravity(:2)) > 0) .or. config%domain%gravity(3) >= 0) then
      error = 'Deposition requires x/y periodicity, a horizontal +z floor, and downward gravity.'
    else if (mode == 'settle_then_adhere' .and. config%contact%adhesion%model == 'none') then
      error = 'settle_then_adhere requires a nonzero adhesion model.'
    end if
  end subroutine

  subroutine read_periodic(table, domain, error)
    type(toml_table), intent(inout) :: table
    type(domain_t), intent(inout) :: domain
    character(len=:), allocatable, intent(inout) :: error
    type(toml_array), pointer :: axes
    character(len=:), allocatable :: name
    integer :: i, axis, stat

    if (allocated(error)) return
    call get_value(table, 'periodic_axes', axes, requested=.false., stat=stat)
    if (stat /= 0 .or. .not. associated(axes)) then
      error = 'domain.periodic_axes must be an array of axis names.'
      return
    end if
    do i = 1, toml_len(axes)
      call get_value(axes, i, name, stat=stat)
      if (stat /= 0) then
        error = 'domain.periodic_axes entries must be "x" or "y".'
        return
      end if
      select case (name)
      case ('x')
        axis = 1
      case ('y')
        axis = 2
      case default
        error = 'domain.periodic_axes supports only "x" and "y".'
        return
      end select
      if (domain%periodic(axis)) then
        error = 'domain.periodic_axes contains a duplicate axis.'
        return
      end if
      domain%periodic(axis) = .true.
    end do
  end subroutine read_periodic

  subroutine read_contact_settings(table, model, error)
    type(toml_table), intent(inout) :: table
    type(contact_model_t), intent(out) :: model
    character(len=:), allocatable, intent(inout) :: error
    type(toml_table), pointer :: section
    character(len=:), allocatable :: name
    type(toml_key), allocatable :: keys(:)
    integer :: stat

    if (allocated(error)) return
    if (table%has_key('contact')) then
      call get_section(table, 'contact', section, error)
      if (allocated(error)) return
      call check_keys(section, [character(len=32) :: 'normal', 'restitution', 'friction', &
        'reference_overlap_ratio', 'tangential_damping_ratio', 'tangential'], 'contact.', error)
      if (allocated(error)) return
      call get_value(section, 'normal', name, stat=stat)
      if (stat /= 0) then
        error = 'contact.normal must be "none", "linear" or "hertz".'
        return
      end if
      select case (name)
      case ('none', 'linear', 'hertz')
        model%normal = name
      case default
        error = 'contact.normal must be "none", "linear" or "hertz".'
        return
      end select
      if (model%normal == 'none') then
        call section%get_keys(keys)
        if (size(keys) > 1) error = 'contact.normal="none" cannot include active contact parameters.'
      else
        if (section%has_key('tangential')) then
          call get_value(section,'tangential',name,stat=stat)
          if (stat /= 0) then
            error = 'contact.tangential must be a string.'
            return
          end if
          if (name /= 'mindlin' .and. name /= 'mdr') then
            error = 'contact.tangential must be mindlin or mdr.'
            return
          end if
          model%tangential = name
        end if
        call read_real(section, 'restitution', 'contact.restitution', model%restitution, error)
        call read_real(section, 'friction', 'contact.friction', model%friction, error)
        if (section%has_key('reference_overlap_ratio')) call read_real(section, 'reference_overlap_ratio', &
          'contact.reference_overlap_ratio', model%reference_overlap_ratio, error)
        if (section%has_key('tangential_damping_ratio')) call read_real(section, 'tangential_damping_ratio', &
          'contact.tangential_damping_ratio', model%tangential_damping_ratio, error)
        if (allocated(error)) return
        if (model%restitution <= 0.0_dp .or. model%restitution > 1.0_dp) then
          error = 'contact.restitution must be in (0, 1].'
        else if (model%friction < 0.0_dp .or. model%tangential_damping_ratio < 0.0_dp) then
          error = 'contact.friction and contact.tangential_damping_ratio must be nonnegative.'
        else if (model%reference_overlap_ratio <= 0.0_dp) then
          error = 'contact.reference_overlap_ratio must be positive.'
        end if
      end if
    end if
    if (allocated(error)) return
    if (model%normal == 'none') then
      if (table%has_key('material')) error = '[material] requires an active contact.normal model.'
      return
    end if
    call get_section(table, 'material', section, error)
    if (allocated(error)) return
    call check_keys(section, [character(len=24) :: 'young_modulus', 'poisson_ratio', &
      'wall_young_modulus', 'wall_poisson_ratio'], 'material.', error)
    call read_real(section, 'young_modulus', 'material.young_modulus', model%young, error)
    if (section%has_key('poisson_ratio')) &
      call read_real(section, 'poisson_ratio', 'material.poisson_ratio', model%poisson, error)
    if (allocated(error)) return
    model%wall_young = model%young
    model%wall_poisson = model%poisson
    if (section%has_key('wall_young_modulus')) &
      call read_real(section, 'wall_young_modulus', 'material.wall_young_modulus', model%wall_young, error)
    if (section%has_key('wall_poisson_ratio')) &
      call read_real(section, 'wall_poisson_ratio', 'material.wall_poisson_ratio', model%wall_poisson, error)
    if (allocated(error)) return
    if (model%young <= 0.0_dp .or. model%wall_young <= 0.0_dp) then
      error = 'material young_modulus values must be positive.'
    else if (model%poisson <= -1.0_dp .or. model%poisson >= 0.5_dp .or. &
      model%wall_poisson <= -1.0_dp .or. model%wall_poisson >= 0.5_dp) then
      error = 'material poisson_ratio values must be in (-1, 0.5).'
    end if
  end subroutine read_contact_settings

  subroutine read_cohesive_settings(table, model, error)
    type(toml_table), intent(inout) :: table
    type(contact_model_t), intent(inout) :: model
    character(len=:), allocatable, intent(inout) :: error
    type(toml_table), pointer :: section
    character(len=:), allocatable :: name
    integer :: stat
    if (allocated(error)) return
    if (model%normal == 'none' .and. (table%has_key('rolling') .or. table%has_key('adhesion'))) then
      error = '[rolling] and [adhesion] require an active contact.normal model.'
      return
    end if
    if (table%has_key('rolling')) then
      call get_section(table, 'rolling', section, error)
      if (allocated(error)) return
      call check_keys(section, [character(len=16) :: 'model','friction','damping_ratio'], 'rolling.', error)
      if (allocated(error)) return
      name = 'epsd'
      if (section%has_key('model')) then
        call get_value(section, 'model', name, stat=stat)
        if (stat /= 0) then
          error = 'rolling.model must be a string.'
          return
        end if
      end if
      select case (name)
      case ('none', 'epsd', 'constant')
        model%rolling = name
      case default
        error = 'rolling.model must be "none", "epsd" or "constant".'
        return
      end select
      if (model%rolling /= 'none') call read_real(section,'friction','rolling.friction',model%rolling_friction,error)
      if (section%has_key('damping_ratio')) &
        call read_real(section,'damping_ratio','rolling.damping_ratio',model%rolling_damping,error)
      if (allocated(error)) return
      if (model%rolling_friction < 0 .or. model%rolling_damping < 0) &
        error = 'rolling.friction and rolling.damping_ratio must be nonnegative.'
      if (model%rolling == 'none' .and. (section%has_key('friction') .or. section%has_key('damping_ratio'))) &
        error = 'rolling.model="none" cannot include active rolling parameters.'
      if (model%rolling == 'constant' .and. section%has_key('damping_ratio')) &
        error = 'rolling.damping_ratio applies only to EPSD.'
    end if
    if (allocated(error)) return
    if (table%has_key('adhesion')) then
      call get_section(table, 'adhesion', section, error)
      if (allocated(error)) return
      call check_keys(section, [character(len=20) :: 'model','pull_off_force','work_of_adhesion', &
        'clump_merge_ratio'], 'adhesion.', error)
      if (allocated(error)) return
      name = 'constant'
      if (section%has_key('model')) then
        call get_value(section, 'model', name, stat=stat)
        if (stat /= 0) then
          error = 'adhesion.model must be a string.'
          return
        end if
      end if
      select case (name)
      case ('none')
        if (section%has_key('pull_off_force') .or. section%has_key('work_of_adhesion')) &
          error = 'adhesion.model="none" cannot include active adhesion parameters.'
      case ('constant')
        call read_real(section,'pull_off_force','adhesion.pull_off_force',model%adhesion%force,error)
        if (model%adhesion%force <= 0) error = 'adhesion.pull_off_force must be positive.'
        if (section%has_key('work_of_adhesion')) error = 'work_of_adhesion applies only to JKR.'
        if (section%has_key('clump_merge_ratio')) then
          call read_real(section,'clump_merge_ratio','adhesion.clump_merge_ratio', &
            model%adhesion%clump_merge_ratio,error)
          if (.not. allocated(error) .and. model%adhesion%clump_merge_ratio < 0) &
            error = 'adhesion.clump_merge_ratio must be nonnegative.'
          model%adhesion%clump_merge_given = .true.
        end if
      case ('jkr')
        call read_real(section,'work_of_adhesion','adhesion.work_of_adhesion',model%adhesion%work,error)
        if (model%adhesion%work <= 0) error = 'adhesion.work_of_adhesion must be positive.'
        if (model%normal /= 'hertz') error = 'JKR requires contact.normal="hertz".'
        if (section%has_key('pull_off_force')) error = 'pull_off_force applies only to constant adhesion.'
      case default
        error = 'adhesion.model must be "none", "constant" or "jkr".'
      end select
      if (allocated(error)) return
      if (name /= 'constant' .and. section%has_key('clump_merge_ratio')) &
        error = 'adhesion.clump_merge_ratio applies only to constant adhesion.'
      if (allocated(error)) return
      model%adhesion%model = name
    end if
  end subroutine read_cohesive_settings

  subroutine validate_domain(config, error)
    type(config_t), intent(inout) :: config
    character(len=:), allocatable, intent(out) :: error
    integer :: axis
    real(dp) :: length, gap, young, rmax

    if (any(config%domain%lengths < 0.0_dp)) then
      error = 'domain.lengths must be nonnegative.'
      return
    end if
    rmax = config%radius
    if (config%deposition%mode /= 'explicit') rmax = config%deposition%radius_max
    if (size(config%radii) > 0) rmax = max(rmax,maxval(config%radii))
    do axis = 1, 3
      if (.not. config%domain%periodic(axis)) cycle
      gap = 0
      if (config%contact%adhesion%model == 'jkr') then
        young = config%contact%young/(2*(1-config%contact%poisson**2))
        gap = jkr_gap(rmax/2,young,config%contact%adhesion%work)
      end if
      if (config%domain%lengths(axis) <= 4.0_dp * rmax + 2*gap) then
        error = 'domain.lengths on periodic axes must exceed four particle radii (unique contact image).'
        return
      end if
    end do
    if (.not. config%domain%floor%enabled) return
    if (config%contact%normal == 'none') then
      error = 'domain.floor_offset requires an active contact.normal model.'
      return
    end if
    length = norm(config%domain%floor%normal)
    if (.not. ieee_is_finite(length) .or. length <= tiny(1.0_dp)) then
      error = 'domain.floor_normal must have a finite, nonzero norm.'
      return
    end if
    config%domain%floor%normal = config%domain%floor%normal / length
    do axis = 1, 3
      if (.not. config%domain%periodic(axis)) cycle
      if (abs(config%domain%floor%normal(axis)) > 32.0_dp*epsilon(1.0_dp)) then
        error = 'domain.floor_normal must be perpendicular to each periodic axis.'
        return
      end if
    end do
  end subroutine validate_domain

  subroutine get_section(table, key, section, error)
    type(toml_table), intent(inout) :: table
    character(len=*), intent(in) :: key
    type(toml_table), pointer, intent(out) :: section
    character(len=:), allocatable, intent(inout) :: error
    integer :: stat

    nullify(section)
    if (allocated(error)) return
    call get_value(table, key, section, requested=.false., stat=stat)
    if (stat /= 0 .or. .not. associated(section)) error = 'Expected table ['//key//'].'
  end subroutine get_section

  subroutine check_keys(table, allowed, prefix, error)
    type(toml_table), intent(inout) :: table
    character(len=*), intent(in) :: allowed(:), prefix
    character(len=:), allocatable, intent(inout) :: error
    type(toml_key), allocatable :: keys(:)
    integer :: i

    if (allocated(error)) return
    call table%get_keys(keys)
    do i = 1, size(keys)
      if (any(keys(i)%key == allowed)) cycle
      error = 'Unknown or unsupported key: '//prefix//keys(i)%key
      return
    end do
  end subroutine check_keys

  subroutine read_real(table, key, context, value, error)
    type(toml_table), intent(inout) :: table
    character(len=*), intent(in) :: key, context
    real(dp), intent(out) :: value
    character(len=:), allocatable, intent(inout) :: error
    integer :: stat

    if (allocated(error)) return
    call get_value(table, key, value, stat=stat)
    if (stat /= 0) then
      error = context//' must be a number.'
    else if (.not. ieee_is_finite(value)) then
      error = context//' must be finite.'
    end if
  end subroutine read_real

  subroutine read_vector(table, key, context, vector, error)
    type(toml_table), intent(inout) :: table
    character(len=*), intent(in) :: key, context
    real(dp), intent(out) :: vector(3)
    character(len=:), allocatable, intent(inout) :: error
    type(toml_array), pointer :: array
    integer :: stat

    if (allocated(error)) return
    call get_value(table, key, array, requested=.false., stat=stat)
    if (stat /= 0 .or. .not. associated(array)) then
      error = context//' must be an array of three numbers.'
      return
    end if
    call array_vector(array, context, vector, error)
  end subroutine read_vector

  subroutine array_vector(array, context, vector, error)
    type(toml_array), intent(inout) :: array
    character(len=*), intent(in) :: context
    real(dp), intent(out) :: vector(:)
    character(len=:), allocatable, intent(inout) :: error
    integer :: i, stat
    character(len=16) :: count_text

    if (toml_len(array) /= size(vector)) then
      write(count_text,'(i0)') size(vector)
      error = context//' must contain exactly '//trim(count_text)//' numbers.'
      return
    end if
    do i = 1, size(vector)
      call get_value(array, i, vector(i), stat=stat)
      if (stat /= 0) then
        error = context//' must contain only numbers.'
        return
      end if
      if (.not. ieee_is_finite(vector(i))) then
        error = context//' must contain only finite numbers.'
        return
      end if
    end do
  end subroutine array_vector

  subroutine read_shapes(table,config,error)
    type(toml_table), intent(inout) :: table
    type(config_t), intent(inout) :: config
    character(len=:), allocatable, intent(inout) :: error
    type(toml_array), pointer :: array
    character(len=:), allocatable :: path
    integer :: i,stat
    if (allocated(error)) return
    allocate(config%shape_files(0),config%shape_ids(0))
    if (table%has_key('shape_files')) then
      if (len(config%shape_file)>0) then
        error='Use only one of particles.shape_file and shape_files.'
        return
      end if
      call get_value(table,'shape_files',array,stat=stat)
      if (stat/=0 .or. .not. associated(array)) then
        error='particles.shape_files must be a nonempty string array.'
        return
      end if
      if (toml_len(array)<1) then
        error='particles.shape_files must be nonempty.'
        return
      end if
      deallocate(config%shape_files)
      allocate(config%shape_files(toml_len(array)))
      do i=1,size(config%shape_files)
        call get_value(array,i,path,stat=stat)
        if (stat/=0) then
          error='particles.shape_files entries must be strings.'
          return
        end if
        if (len_trim(path)==0 .or. len(path)>1024) then
          error='Shape paths must contain 1..1024 characters.'
          return
        end if
        config%shape_files(i)=path
      end do
    end if
    if (table%has_key('shape_ids')) then
      if (len(config%shape_file)==0 .and. size(config%shape_files)==0) then
        error='shape_ids require shape_file or shape_files.'
        return
      end if
      call get_value(table,'shape_ids',array,stat=stat)
      if (stat/=0 .or. .not. associated(array)) then
        error='particles.shape_ids must be an integer array.'
        return
      end if
      if (toml_len(array)==0) then
        error='particles.shape_ids must not be empty.'
        return
      end if
      deallocate(config%shape_ids)
      allocate(config%shape_ids(toml_len(array)))
      do i=1,size(config%shape_ids)
        call get_value(array,i,config%shape_ids(i),stat=stat)
        if (stat/=0) then
          error='particles.shape_ids must contain integers.'
          return
        end if
      end do
      if (any(config%shape_ids<1) .or. any(config%shape_ids>max(1,size(config%shape_files)))) &
        error='particles.shape_ids are outside the shape library.'
    end if
  end subroutine read_shapes

  subroutine read_matrix(table, key, matrix, error, components)
    type(toml_table), intent(inout) :: table
    character(len=*), intent(in) :: key
    real(dp), allocatable, intent(out) :: matrix(:, :)
    character(len=:), allocatable, intent(inout) :: error
    integer, optional, intent(in) :: components
    type(toml_array), pointer :: array, row
    integer :: stat, i, n, width
    character(len=32) :: index_text

    if (allocated(error)) return
    width = 3
    if (present(components)) width = components
    call get_value(table, key, array, requested=.false., stat=stat)
    if (stat /= 0 .or. .not. associated(array)) then
      error = 'particles.'//key//' must be an array of vectors.'
      return
    end if
    n = toml_len(array)
    if (n == 0) then
      error = 'particles.'//key//' must not be empty.'
      return
    end if
    allocate(matrix(width, n))
    do i = 1, n
      call get_value(array, i, row, stat=stat)
      if (stat /= 0 .or. .not. associated(row)) then
        error = 'particles.'//key//' must be an array of vectors.'
        return
      end if
      write(index_text, '(i0)') i
      call array_vector(row, 'particles.'//key//'['//trim(index_text)//']', matrix(:, i), error)
      if (allocated(error)) return
    end do
  end subroutine read_matrix
end module grain_config
