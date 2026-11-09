! SPDX-License-Identifier: MIT
module pem3d_config
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use pem3d_kinds, only: dp, i64
  use pem3d_domain, only: domain_t
  use pem3d_contact_force, only: contact_model_t
  use pem3d_vectors, only: norm
  use tomlf, only: toml_table, toml_array, toml_key, toml_error, toml_parse, get_value, toml_len => len
  implicit none
  private
  public :: config_t, read_config, parse_config

  ! See docs/inputs.md for defaults and supported keys.
  type :: config_t
    real(dp) :: dt = 0.0_dp
    integer :: steps = 0
    type(domain_t) :: domain
    type(contact_model_t) :: contact
    real(dp) :: radius = 0.0_dp, density = 0.0_dp
    real(dp), allocatable :: positions(:, :), velocities(:, :), angular_velocities(:, :)
    character(len=:), allocatable :: particles_file
    character(len=:), allocatable :: contacts_file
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
    integer :: unit, stat, slash

    open(newunit=unit, file=filename, status='old', action='read', iostat=stat, iomsg=message)
    if (stat /= 0) then
      error = 'Cannot read '//filename//': '//trim(message)
      return
    end if
    call toml_parse(table, unit, parse_error)
    close(unit)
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
    integer(i64) :: steps
    integer :: stat, n

    call check_keys(table, [character(len=16) :: 'run', 'domain', 'particles', 'output', &
      'material', 'contact'], '', error)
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
      'velocities', 'angular_velocities'], 'particles.', error)
    call read_real(section, 'radius', 'particles.radius', config%radius, error)
    call read_real(section, 'density', 'particles.density', config%density, error)
    if (allocated(error)) return
    if (config%radius <= 0.0_dp .or. config%density <= 0.0_dp) then
      error = 'particles.radius and particles.density must be positive.'
      return
    end if
    call read_matrix(section, 'positions', config%positions, error)
    if (allocated(error)) return
    n = size(config%positions, 2)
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

    config%particles_file = 'particles.csv'
    config%contacts_file = ''
    if (table%has_key('output')) then
      call get_section(table, 'output', section, error)
      if (allocated(error)) return
      call check_keys(section, [character(len=16) :: 'particles_file', 'contacts_file'], 'output.', error)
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
    end if
    call read_contact_settings(table, config%contact, error)
    if (allocated(error)) return
    call validate_domain(config, error)
  end subroutine decode_config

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
        'reference_overlap_ratio', 'tangential_damping_ratio'], 'contact.', error)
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

  subroutine validate_domain(config, error)
    type(config_t), intent(inout) :: config
    character(len=:), allocatable, intent(out) :: error
    integer :: axis
    real(dp) :: length

    if (any(config%domain%lengths < 0.0_dp)) then
      error = 'domain.lengths must be nonnegative.'
      return
    end if
    do axis = 1, 3
      if (.not. config%domain%periodic(axis)) cycle
      if (config%domain%lengths(axis) <= 4.0_dp * config%radius) then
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
    real(dp), intent(out) :: vector(3)
    character(len=:), allocatable, intent(inout) :: error
    integer :: i, stat

    if (toml_len(array) /= 3) then
      error = context//' must contain exactly three numbers.'
      return
    end if
    do i = 1, 3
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

  subroutine read_matrix(table, key, matrix, error)
    type(toml_table), intent(inout) :: table
    character(len=*), intent(in) :: key
    real(dp), allocatable, intent(out) :: matrix(:, :)
    character(len=:), allocatable, intent(inout) :: error
    type(toml_array), pointer :: array, row
    integer :: stat, i, n
    character(len=32) :: index_text

    if (allocated(error)) return
    call get_value(table, key, array, requested=.false., stat=stat)
    if (stat /= 0 .or. .not. associated(array)) then
      error = 'particles.'//key//' must be an array of three-component vectors.'
      return
    end if
    n = toml_len(array)
    if (n == 0) then
      error = 'particles.'//key//' must not be empty.'
      return
    end if
    allocate(matrix(3, n))
    do i = 1, n
      call get_value(array, i, row, stat=stat)
      if (stat /= 0 .or. .not. associated(row)) then
        error = 'particles.'//key//' must be an array of three-component vectors.'
        return
      end if
      write(index_text, '(i0)') i
      call array_vector(row, 'particles.'//key//'['//trim(index_text)//']', matrix(:, i), error)
      if (allocated(error)) return
    end do
  end subroutine read_matrix
end module pem3d_config
