! SPDX-License-Identifier: MPL-2.0
program test_config
  use grain_kinds, only: dp
  use grain_config, only: config_t, parse_config, read_config
  use test_support, only: check, close_to
  implicit none
  type(config_t) :: config
  character(len=:), allocatable :: error, bed_signature
  character(len=1), parameter :: nl = new_line('a')
  character(len=*), parameter :: run = '[run]'//nl//'dt = 1e-5'//nl//'steps = 1000'//nl
  character(len=*), parameter :: particles = '[particles]'//nl//'radius = 35e-6'//nl &
    //'density = 3000'//nl//'positions = [[0, 0, 0.0005], [0.0001, 0, 0.0007]]'//nl
  character(len=*), parameter :: valid = run//particles
  character(len=*), parameter :: dem = valid//'[contact]'//nl//'normal = "hertz"'//nl &
    //'restitution = 0.9'//nl//'friction = 0.5'//nl &
    //'[material]'//nl//'young_modulus = 1e8'//nl//'poisson_ratio = 0.25'//nl

  call parse_config(valid, config, error)
  call success()
  call check(config%steps == 1000, 'integer steps')
  call close_to(config%dt, 1.0e-5_dp, 0.0_dp, 'floating-point time step')
  call close_to(config%domain%gravity(3), -1.62_dp, 0.0_dp, 'default lunar gravity')
  call check(all(shape(config%positions) == [3, 2]), 'input vectors stored as (3,n)')
  call close_to(config%positions(3, 2), 0.0007_dp, 0.0_dp, 'particle/axis order')
  call check(all(abs(config%velocities) <= tiny(1.0_dp)), 'default velocities')
  call check(all(abs(config%angular_velocities) <= tiny(1.0_dp)), 'default angular velocities')
  call check(all(abs(config%orientations(1,:)-1.0_dp) <= tiny(1.0_dp)), 'default identity orientations')
  call check(config%particles_file == 'particles.csv', 'default output filename')

  call parse_config(valid//'velocities = [[1,2,3], [4,5,6]]'//nl &
    //'angular_velocities = [[-1,-2,-3], [-4,-5,-6]]'//nl &
    //'[domain]'//nl//'gravity = [1,2,3]'//nl &
    //'[output]'//nl//'particles_file = "custom.csv"'//nl, config, error)
  call success()
  call close_to(config%velocities(2, 2), 5.0_dp, 0.0_dp, 'velocity array')
  call close_to(config%angular_velocities(3, 1), -3.0_dp, 0.0_dp, 'angular velocity array')
  call close_to(config%domain%gravity(1), 1.0_dp, 0.0_dp, 'integer-valued gravity array')
  call check(config%particles_file == 'custom.csv', 'output override')

  call parse_config(valid//'orientations = [[0.5,0.5,0.5,0.5],[-1,0,0,0]]',config,error)
  call success()
  call close_to(config%orientations(4,1),0.5_dp,0.0_dp,'quaternion component order')
  call close_to(config%orientations(1,2),-1.0_dp,0.0_dp,'negative quaternion sign is retained')
  call reject(valid//'orientations = [[0,0,0,0],[1,0,0,0]]','unit quaternions')
  call reject(valid//'orientations = [[2,0,0,0],[1,0,0,0]]','unit quaternions')
  call reject(valid//'orientations = [[1,0,0]]','particles.orientations')
  call reject(valid//'orientations = [[1,0,0,0]]','one quaternion')
  call reject(valid//'orientations = [[nan,0,0,0],[1,0,0,0]]','finite')

  call parse_config(replace(valid, 'steps = 1000', 'steps = 0'), config, error)
  call success()
  call check(config%steps == 0, 'zero steps exports initial state')
  call reject('', 'run')
  call reject('not valid TOML', 'Invalid TOML')
  call reject(particles, 'run')
  call reject(run, 'particles')
  call reject('run = 5'//nl//particles, 'run')
  call reject(replace(valid, 'dt = 1e-5', 'dt = "fast"'), 'run.dt')
  call reject(replace(valid, 'dt = 1e-5', 'dt = 0'), 'run.dt')
  call reject(replace(valid, 'dt = 1e-5', 'dt = -1'), 'run.dt')
  call reject(replace(valid, 'dt = 1e-5', 'dt = nan'), 'run.dt')
  call reject(replace(valid, 'dt = 1e-5', 'dt = inf'), 'run.dt')
  call reject(replace(valid, 'dt = 1e-5', 'dt = 1e308'), 'run.dt * run.steps')
  call reject(replace(valid, 'steps = 1000', 'steps = -1'), 'run.steps')
  call reject(replace(valid, 'steps = 1000', 'steps = 1.5'), 'run.steps')
  call reject(replace(valid, 'steps = 1000', 'steps = 2147483648'), 'run.steps')
  call reject(replace(valid, 'radius = 35e-6', 'radius = 0'), 'particles.radius')
  call reject(replace(valid, 'density = 3000', 'density = -1'), 'particles.density')
  call reject(replace(valid, 'density = 3000', 'density = nan'), 'particles.density')
  call reject(replace(valid, 'positions = [[0, 0, 0.0005], [0.0001, 0, 0.0007]]', &
    'positions = []'), 'particles.positions')
  call reject(replace(valid, 'positions = [[0, 0, 0.0005], [0.0001, 0, 0.0007]]', &
    'positions = [[0, 1]]'), 'particles.positions')
  call reject(replace(valid, 'positions = [[0, 0, 0.0005], [0.0001, 0, 0.0007]]', &
    'positions = [0, 1, 2]'), 'particles.positions')
  call reject(replace(valid, 'positions = [[0, 0, 0.0005], [0.0001, 0, 0.0007]]', &
    'positions = [[0, nan, 2]]'), 'particles.positions')
  call reject(valid//'velocities = [[0,0,0]]', 'particles.velocities')
  call reject(valid//'angular_velocities = "none"', 'particles.angular_velocities')
  call reject(valid//'angular_velocities = [[0,0,0]]', 'particles.angular_velocities')
  call reject(valid//'[domain]'//nl//'gravity = [0,0]', 'domain.gravity')
  call reject(valid//'[domain]'//nl//'gravity = [0,0,inf]', 'domain.gravity')
  call reject(valid//'[domain]'//nl//'gravity = [0,"down",0]', 'domain.gravity')
  call reject(valid//'[output]'//nl//'particles_file = ""', 'output.particles_file')
  call reject(valid//'[output]'//nl//'particles_file = 1', 'output.particles_file')
  call reject(valid//'[contact]'//nl//'model = "hertz"', 'contact')
  call reject(valid//'[domain]'//nl//'periodic_axes = ["x","y"]', 'domain.lengths')
  call reject(replace(valid, 'steps = 1000', 'step = 1000'), 'run.step')
  call reject(valid//'count = 2', 'particles.count')

  call parse_config(dem//'[domain]'//nl//'lengths = [0.001,0.001,0]'//nl &
    //'periodic_axes = ["x","y"]'//nl//'floor_offset = 0'//nl &
    //'floor_normal = [0,0,2]'//nl//'[output]'//nl//'contacts_file = "contacts.csv"', config, error)
  call success()
  call check(config%contact%normal == 'hertz', 'Hertz selection')
  call check(all(config%domain%periodic .eqv. [.true.,.true.,.false.]), 'x/y periodic axes')
  call check(config%domain%floor%enabled, 'floor enabled by offset')
  call close_to(config%domain%floor%normal(3), 1.0_dp, 0.0_dp, 'floor normal normalized')
  call close_to(config%contact%wall_young, config%contact%young, 0.0_dp, 'default wall material')
  call check(config%contacts_file == 'contacts.csv', 'contact output filename')
  call parse_config(replace(dem, 'normal = "hertz"', 'normal = "linear"'), config, error)
  call success()
  call reject(replace(dem, 'normal = "hertz"', 'normal = "unknown"'), 'contact.normal')
  call reject(replace(dem, 'restitution = 0.9', 'restitution = 0'), 'contact.restitution')
  call reject(replace(dem, 'restitution = 0.9', 'restitution = 1.1'), 'contact.restitution')
  call reject(replace(dem, 'friction = 0.5', 'friction = -0.1'), 'contact.friction')
  call reject(replace(dem, 'friction = 0.5', 'friction = nan'), 'contact.friction')
  call reject(replace(dem, 'young_modulus = 1e8', 'young_modulus = 0'), 'material')
  call reject(replace(dem, 'poisson_ratio = 0.25', 'poisson_ratio = 0.5'), 'poisson_ratio')
  call reject(replace(dem, 'poisson_ratio = 0.25', 'poisson_ratio = -1'), 'poisson_ratio')
  call reject(valid//'[material]'//nl//'young_modulus = 1e8', 'contact.normal')
  call reject(valid//'[contact]'//nl//'normal = "hertz"'//nl//'restitution = 0.9'//nl//'friction = 0', 'material')
  call reject(valid//'[domain]'//nl//'floor_offset = 0', 'contact.normal')
  call reject(dem//'[domain]'//nl//'periodic_axes = ["x","x"]', 'duplicate')
  call reject(dem//'[domain]'//nl//'periodic_axes = ["z"]', 'periodic_axes')
  call reject(dem//'[domain]'//nl//'periodic_axes = [1]', 'periodic_axes')
  call reject(dem//'[domain]'//nl//'periodic_axes = "x"', 'periodic_axes')
  call reject(dem//'[domain]'//nl//'periodic_axes = ["x"]'//nl//'lengths = [1e-4,0,0]', 'domain.lengths')
  call reject(dem//'[domain]'//nl//'lengths = [-1,0,0]', 'domain.lengths')
  call reject(dem//'[domain]'//nl//'floor_normal = [0,0,1]', 'floor_offset')
  call reject(dem//'[domain]'//nl//'floor_offset = 0'//nl//'floor_normal = [0,0,0]', 'floor_normal')
  call reject(dem//'[domain]'//nl//'periodic_axes = ["x"]'//nl//'lengths = [0.001,0,0]'//nl &
    //'floor_offset = 0'//nl//'floor_normal = [1,0,1]', 'floor_normal')
  call reject(dem//'[output]'//nl//'contacts_file = ""', 'contacts_file')
  call reject(dem//'[output]'//nl//'contacts_file = "particles.csv"', 'must differ')
  call reject(dem//'[adhesion]'//nl//'model = "jkr"', 'adhesion')

  call parse_config(valid//'[vibration]'//nl//'amplitude=[0,0,0.0000035]'//nl// &
    'frequency_hz=100'//nl//'cycles=30'//nl//'ramp_cycles=5',config,error)
  call success()
  call check(config%vibration%enabled,'vibration section enables preparation window')
  call close_to(config%vibration%amplitude(3),3.5e-6_dp,1e-20_dp,'vibration amplitude in metres')
  call reject(valid//'[vibration]'//nl//'amplitude=[0,0,0]'//nl//'frequency_hz=0','frequency_hz')
  call reject(valid//'[vibration]'//nl//'amplitude=[0,0,nan]'//nl//'frequency_hz=100','finite')
  call reject(valid//'[vibration]'//nl//'amplitude=[0,0,0]'//nl//'frequency_hz=100'//nl// &
    'cycles=2'//nl//'ramp_cycles=2','twice')
  call reject(valid//'[vibration]'//nl//'amplitude=[0,0,0]'//nl//'frequency_hz=1e6','20 integration')
  call reject(valid//'[vibration]'//nl//'amplitude=[0,0,0]'//nl//'frequency_hz=100'//nl// &
    'start_time=-1','start_time')

  call parse_config(valid, config, error)
  call success()
  call check(config%resume == 'off' .and. .not. config%resuming, 'checkpoint.resume defaults to off')
  call parse_config(valid//'[checkpoint]'//nl//'file = "state.bin"'//nl//'resume = "auto"', config, error)
  call success()
  call check(config%resume == 'auto', 'checkpoint.resume = "auto"')
  call check(.not. config%resuming, 'only read_config looks for the checkpoint file')
  call reject(valid//'[checkpoint]'//nl//'resume = "auto"', 'requires checkpoint.file')
  call reject(valid//'[checkpoint]'//nl//'restart = "old.bin"'//nl//'resume = "auto"', 'requires checkpoint.file')
  call reject(valid//'[checkpoint]'//nl//'file = "state.bin"'//nl//'resume = "required"', 'checkpoint.resume')
  call reject(valid//'[checkpoint]'//nl//'file = "state.bin"'//nl//'resume = true', 'checkpoint.resume')

  call wheel_settings()
  call long_arrays_are_digested()

  call read_config('examples/free_fall.toml', config, error)
  call success()
  call check(config%particles_file == 'examples/particles.csv', 'paths relative to input file')
  call read_config('test/does-not-exist.toml', config, error)
  call check(allocated(error), 'missing input returns diagnostic')
  print '(a)', 'PASS: TOML schema, defaults, types, sizes, finite values and paths'

contains

  subroutine wheel_settings()
    character(len=*), parameter :: box = '[domain]'//nl//'lengths = [0.01,0.001,0]'//nl &
      //'periodic_axes = ["x","y"]'//nl//'floor_offset = 0'//nl
    character(len=*), parameter :: bed = dem//box
    character(len=*), parameter :: wheel = '[wheel]'//nl//'radius = 0.003'//nl &
      //'center = [0.005, 0.0005, 0.004]'//nl//'speed = 0.05'//nl//'slip = 0.2'//nl
    character(len=*), parameter :: rolling = bed//wheel
    character(len=*), parameter :: generated = run//'[particles]'//nl//'radius = 35e-6'//nl//'density = 3000'//nl &
      //'count = 10'//nl//'[contact]'//nl//'normal = "hertz"'//nl//'restitution = 0.9'//nl//'friction = 0.5'//nl &
      //'[material]'//nl//'young_modulus = 1e8'//nl//box//'[deposition]'//nl//'mode = "settle"'//nl

    call parse_config(bed, config, error)
    call success()
    bed_signature = config%signature
    call check(.not. config%domain%wheel%enabled, 'no wheel without [wheel]')
    call parse_config(rolling//'[output]'//nl//'wheel_file = "wheel.csv"'//nl, config, error)
    call success()
    associate (w => config%domain%wheel)
      call check(w%enabled, '[wheel] enables the wheel')
      call close_to(w%radius, 0.003_dp, 0.0_dp, 'wheel radius')
      call close_to(w%width, 0.0_dp, 0.0_dp, 'spanning width by default')
      call close_to(w%initial_center(3), 0.004_dp, 0.0_dp, 'wheel center')
      call close_to(w%target_spin, 0.05_dp/(0.003_dp*0.8_dp), 1e-12_dp, 'slip gives omega = v/(R(1-s))')
      call check(.not. w%load_mode, 'fixed height by default')
      call check(w%grousers == 0, 'no grousers by default')
    end associate
    call close_to(config%contact%wheel_friction, 0.5_dp, 0.0_dp, 'wheel friction defaults to contact.friction')
    call check(config%contact%wheel_adhesion, 'wheel adhesion defaults to true')
    call check(config%wheel_file == 'wheel.csv' .and. config%wheel_interval == 1000, 'wheel output defaults')
    call check(config%signature == bed_signature, 'a wheel does not change the bed signature')
    call check(len(config%wheel_signature) > 0, 'wheel settings have their own signature')

    call parse_config(bed//'[adhesion]'//nl//'pull_off_force = 1e-7'//nl//replace(wheel, 'slip = 0.2', &
      'angular_velocity = -2'//nl//'width = 0.0005'//nl//'vertical = "load"'//nl//'load = 1e-5'//nl &
      //'mass = 1e-5'//nl//'friction = 0.8'//nl//'adhesion = false'//nl//'grousers = 12'//nl &
      //'grouser_height = 2e-4'//nl//'grouser_thickness = 1e-4'//nl//'initial_angle = 0.5'//nl &
      //'start_time = 0.01'//nl//'ramp_time = 0.02')//'[output]'//nl//'wheel_file = "wheel.csv"'//nl &
      //'wheel_interval = 10'//nl, config, error)
    call success()
    associate (w => config%domain%wheel)
      call close_to(w%target_spin, -2.0_dp, 0.0_dp, 'angular_velocity sets the spin')
      call check(w%load_mode, 'vertical = "load"')
      call close_to(w%load, 1e-5_dp, 0.0_dp, 'wheel load')
      call check(w%grousers == 12, 'grouser count')
      call close_to(w%grouser_height, 2e-4_dp, 0.0_dp, 'grouser height')
      call close_to(w%initial_angle, 0.5_dp, 0.0_dp, 'initial angle')
      call close_to(w%ramp_time, 0.02_dp, 0.0_dp, 'ramp time')
    end associate
    call close_to(config%contact%wheel_friction, 0.8_dp, 0.0_dp, 'wheel friction')
    call check(.not. config%contact%wheel_adhesion, 'wheel adhesion off')
    call check(config%wheel_interval == 10, 'wheel interval')

    call reject(replace(rolling, 'slip = 0.2', 'slip = 0.2'//nl//'angular_velocity = 1'), 'exactly one')
    call reject(replace(rolling, 'slip = 0.2', ''), 'exactly one')
    call reject(replace(rolling, 'slip = 0.2', 'slip = 1'), 'wheel.slip')
    call reject(replace(rolling, 'slip = 0.2', 'slip = -0.1'), 'wheel.slip')
    call reject(replace(rolling, 'radius = 0.003', 'radius = 0'), 'wheel.radius')
    call reject(replace(rolling, 'radius = 0.003', 'radius = "big"'), 'wheel.radius')
    call reject(replace(rolling, 'speed = 0.05', 'speed = -0.05'), 'wheel.speed')
    call reject(replace(rolling, 'speed = 0.05', 'speed = nan'), 'wheel.speed')
    call reject(replace(rolling, 'center = [0.005, 0.0005, 0.004]', 'center = [0.005, 0.004]'), 'wheel.center')
    call reject(rolling//'width = -1', 'wheel.width')
    call reject(rolling//'start_time = -1', 'wheel.start_time')
    call reject(rolling//'ramp_time = -1', 'wheel.ramp_time')
    call reject(rolling//'vertical = "free"', 'wheel.vertical')
    call reject(rolling//'vertical = "load"'//nl//'mass = 1e-5', 'wheel.load')
    call reject(rolling//'vertical = "load"'//nl//'load = 1e-5', 'wheel.mass')
    call reject(rolling//'vertical = "load"'//nl//'load = 1e-5'//nl//'mass = 0', 'positive')
    call reject(rolling//'load = 1e-5', 'vertical = "load"')
    call reject(rolling//'friction = -1', 'wheel.friction')
    call reject(rolling//'levelset_search_margin = 0.05', 'requires level-set')
    call reject(rolling//'adhesion = false', 'requires an [adhesion]')
    call reject(bed//'[adhesion]'//nl//'pull_off_force = 1e-7'//nl//wheel//'adhesion = 1', 'boolean')
    call reject(rolling//'grousers = 4', 'wheel.grouser_height')
    call reject(rolling//'grousers = -1', 'grousers')
    call reject(rolling//'grousers = 400', 'grousers')
    call reject(rolling//'grouser_height = 1e-4', 'require grousers')
    call reject(rolling//'grousers = 4'//nl//'grouser_height = 1e-4'//nl//'grouser_thickness = 0', 'positive')
    call reject(rolling//'grousers = 4'//nl//'grouser_height = 1e-4'//nl//'grouser_thickness = 0.003', 'smaller')
    call reject(rolling//'tread = 1', 'wheel.tread')
    call reject(replace(rolling, 'periodic_axes = ["x","y"]', 'periodic_axes = ["x"]'), 'periodic y')
    call reject(replace(rolling, 'lengths = [0.01,0.001,0]', 'lengths = [0.0061,0.001,0]'), 'unique wheel image')
    call parse_config(replace(rolling, 'lengths = [0.01,0.001,0]', 'lengths = [0.0064,0.001,0]'), config, error)
    call success()
    call reject(replace(rolling, 'lengths = [0.01,0.001,0]', 'lengths = [0.0064,0.001,0]')//'grousers = 4'//nl &
      //'grouser_height = 2e-4'//nl//'grouser_thickness = 1e-4', 'unique wheel image')
    call reject(rolling//'width = 0.0009', 'domain.lengths y')
    ! A finite-width wheel needs no y period.
    call parse_config(replace(rolling, 'periodic_axes = ["x","y"]', 'periodic_axes = ["x"]')//'width = 0.0004', &
      config, error)
    call success()
    call close_to(config%domain%wheel%width, 0.0004_dp, 0.0_dp, 'finite width without a y period')
    call reject(replace(rolling, 'center = [0.005, 0.0005, 0.004]', 'center = [0.005, 0.0005, 0.003]'), &
      'overlaps the floor')
    call reject(replace(rolling, 'center = [0.005, 0.0005, 0.004]', 'center = [0.005, 0.0005, 0.0031]')//'grousers = 4' &
      //nl//'grouser_height = 2e-4'//nl//'grouser_thickness = 1e-4'//nl//'initial_angle = 1.5707963267948966', &
      'overlaps the floor')
    call reject(valid//box//wheel, 'domain.floor_offset')
    call reject(valid//'[domain]'//nl//'lengths = [0.01,0.001,0]'//nl//'periodic_axes = ["x","y"]'//nl//wheel, &
      'contact.normal')
    ! Both rigid formats take a wheel. The simulator reads the shape header.
    call parse_config(replace(rolling, 'positions = [[0, 0, 0.0005], [0.0001, 0, 0.0007]]', &
      'positions = [[0, 0, 0.0005], [0.0001, 0, 0.0007]]'//nl//'shape_file = "rock.clump"'), config, error)
    call success()
    call check(config%domain%wheel%enabled .and. len(config%shape_file) > 0, 'wheel with a clump shape file')
    call reject(generated//wheel, '[deposition]')
    call reject(rolling//'[vibration]'//nl//'amplitude = [0,0,1e-6]'//nl//'frequency_hz = 100', '[vibration]')
    call reject(rolling//'[tribocharging]'//nl//'model = "donor_acceptor"'//nl//'site_length = 1e-9'//nl &
      //'donor_fraction = 0.2'//nl//'acceptor_fraction = 0.6'//nl//'transfer_probability = 0.1', '[tribocharging]')
    call reject(bed//'[output]'//nl//'wheel_file = "wheel.csv"', 'requires [wheel]')
    call reject(rolling//'[output]'//nl//'wheel_interval = 10', 'requires output.wheel_file')
    call reject(rolling//'[output]'//nl//'wheel_file = "wheel.csv"'//nl//'wheel_interval = 0', 'wheel_interval')
    call reject(rolling//'[output]'//nl//'wheel_file = "particles.csv"', 'must differ')
    call reject(rolling//'[output]'//nl//'wheel_file = "w.csv"'//nl//'[checkpoint]'//nl//'file = "w.csv"', &
      'checkpoint.file')
  end subroutine wheel_settings

  ! Explicit arrays over 2000 rows enter the restart signature as a digest.
  subroutine long_arrays_are_digested()
    character(len=:), allocatable :: long, short, changed, signature

    long = explicit(2001, 0)
    call parse_config(long, config, error)
    call success()
    call check(size(config%positions, 2) == 2001, 'all long positions are read')
    call check(index(config%signature, 'digest:6003:') > 0, 'long positions are digested')
    call check(index(config%signature, '2001e-6') == 0, 'long positions are not serialized')
    signature = config%signature
    call parse_config(long, config, error)
    call check(config%signature == signature, 'digest is reproducible')
    changed = explicit(2001, 1000)
    call parse_config(changed, config, error)
    call success()
    call check(config%signature /= signature, 'one changed position changes the digest')
    short = explicit(2000, 0)
    call parse_config(short, config, error)
    call success()
    call check(index(config%signature, 'digest') == 0 .and. index(config%signature, 'positions = [') > 0, &
      'short arrays keep their text')
  end subroutine long_arrays_are_digested

  function explicit(n, moved) result(source)
    integer, intent(in) :: n, moved
    character(len=:), allocatable :: source
    character(len=48) :: item
    integer :: i

    source = run//'[particles]'//nl//'radius = 1e-7'//nl//'density = 3000'//nl//'positions = ['
    do i = 1, n
      if (i == moved) then
        write(item, '("[",i0,"e-6, 1e-9, 0.001],")') i
      else
        write(item, '("[",i0,"e-6, 0, 0.001],")') i
      end if
      source = source//trim(item)
    end do
    source = source//']'//nl
  end function explicit

  subroutine success()
    if (allocated(error)) print '(a)', error
    call check(.not. allocated(error), 'expected valid input')
  end subroutine success

  subroutine reject(source, expected)
    character(len=*), intent(in) :: source, expected
    call parse_config(source, config, error)
    call check(allocated(error), 'must reject input: '//source)
    call check(index(error, expected) /= 0, 'diagnostic must mention '//expected//': '//error)
  end subroutine reject

  function replace(source, old, new) result(changed)
    character(len=*), intent(in) :: source, old, new
    character(len=:), allocatable :: changed
    integer :: at
    at = index(source, old)
    call check(at > 0, 'test replacement exists')
    changed = source(:at - 1)//new//source(at + len(old):)
  end function replace
end program test_config
