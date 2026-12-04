module eos_se_test_module

  ! Tests for eos_se module (supercritical pure water equation of
  ! state)

#include <petsc/finclude/petsc.h>

  use petsc
  use kinds_module
  use zofu
  use fluid_module
  use rock_module
  use relative_permeability_module
  use capillary_pressure_module
  use IAPWS_module
  use fson
  use fson_mpi_module
  use eos_se_module
  use unit_test_utils_module, only: transition_compare, &
       fluid_compare, single_phase_fluid_compare

  implicit none
  private

  public :: setup, teardown, setup_test
  public :: test_eos_se_fluid_properties, test_eos_se_transition, &
       test_eos_se_errors, test_eos_se_conductivity, &
       test_eos_se_phase_saturations, test_eos_se_check_primary_variables, &
       test_eos_se_convert_fluid, test_eos_se_fluid_continuity

contains

!------------------------------------------------------------------------

  subroutine setup()

    use profiling_module, only: init_profiling

    ! Locals:
    PetscErrorCode :: ierr

    call PetscInitialize(PETSC_NULL_CHARACTER, ierr); CHKERRQ(ierr)
    call init_profiling()

  end subroutine setup

!------------------------------------------------------------------------

  subroutine teardown()

    PetscErrorCode :: ierr

    call PetscFinalize(ierr); CHKERRQ(ierr)

  end subroutine teardown

!------------------------------------------------------------------------

  subroutine setup_test(test)

    class(unit_test_type), intent(in out) :: test

    test%tolerance = 1.e-9

  end subroutine setup_test

!------------------------------------------------------------------------

  subroutine test_eos_se_fluid_properties(test)

    ! eos_se fluid_properties() test

    class(unit_test_type), intent(in out) :: test
    ! Locals:
    type(fluid_type) :: fluid
    type(rock_type) :: rock
    PetscInt,  parameter :: offset = 1, region = 3, phase_composition = int(b'100')
    PetscReal, pointer, contiguous :: fluid_data(:)
    PetscReal, allocatable:: primary(:), primary2(:)
    type(eos_se_type) :: eos
    type(IAPWS_type) :: thermo
    class(relative_permeability_type), allocatable :: rp
    class(capillary_pressure_type), allocatable :: cp
    type(fson_value), pointer :: json
    character(240) :: json_str = &
         '{"rock": {"relative_permeability": {"type": "linear", "liquid": [0.2, 0.8], "vapour": [0.2, 0.8]}}, "eos": {"type": "se", "relative_permeability_modifier": {"type": "none"}}}'
    PetscErrorCode :: err
    PetscReal, parameter :: zero_phase(8) = 0._dp
    PetscMPIInt :: rank
    PetscInt :: ierr

    call MPI_COMM_RANK(PETSC_COMM_WORLD, rank, ierr)

    json => fson_parse_mpi(str = json_str)
    call thermo%init()
    call eos%init(json, thermo)
    call setup_relative_permeabilities(json, rp)
    call setup_capillary_pressures(json, cp)

    call fluid%init(eos%num_components, eos%num_phases)
    call rock%init()
    allocate(primary(eos%num_primary_variables), primary2(eos%num_primary_variables))
    allocate(fluid_data(fluid%dof))
    fluid_data = 0._dp
    call fluid%assign(fluid_data, offset)

    call rock%assign_relative_permeability(rp)
    call rock%assign_capillary_pressure(cp)

    call properties_case([400._dp, 500._dp], 3, 0, &
         68.98524210481558e6_dp, 500._dp, int(b'100'), &
         zero_phase, zero_phase, &
         [400._dp, 5.293000292993047e-5_dp, 1._dp, 1._dp, 0._dp, &
         2474.9012953721726e3_dp, 2302.4381901101337e3_dp, 1._dp], 'case 1')

    call properties_case([22.0238e6_dp, 1.e-6_dp], 4, 0, &
         22.0238e6_dp, 373.79577673768074_dp, int(b'011'), &
         [355.80571268328060_dp, 4.247613738907617e-05_dp, 1._dp - 1.e-6_dp, 1._dp, 0._dp, &
         2033.7076693254362e3_dp, 1971.80928148363e3_dp, 1._dp], &
         [287.48968435146560_dp, 3.6291847165268826e-05_dp, 1.e-6_dp, 0._dp, 0._dp, &
         2149.0093965774586e3_dp, 2072.402126129886e3_dp, 1._dp], &
         zero_phase, 'case 2')

    call properties_case([150._dp, 380._dp], 3, 0, &
         21.515022479035553e6_dp, 380._dp, int(b'010'), zero_phase, &
         [150._dp, 2.717844217436605e-5_dp, 1._dp, 1._dp, 0._dp, &
         2550.286918615332e3_dp, 2406.8534354217616e3_dp, 1._dp], &
         zero_phase, 'case 3')

    call properties_case([470._dp, 370._dp], 3, 0, &
         21.348358089334372e6_dp, 370._dp, int(b'001'), &
         [470._dp, 5.409468698928427e-5_dp, 1._dp, 1._dp, 0._dp, &
         1869.1405399146092e3_dp, 1823.7185014266638e3_dp, 1._dp], &
         zero_phase, zero_phase, 'case 4')

    call properties_case([36.85e6_dp, 470._dp], 2, 0, &
         36.85e6_dp, 470._dp, int(b'100'), &
         zero_phase, zero_phase, &
         [187.41219462500467_dp, 3.448876799376717e-05_dp, 1._dp, 1._dp, 0._dp, &
         2779.57079988821e3_dp, 2582.945387791982e3_dp, 1._dp], &
         'case 5')

    call properties_case([15.e6_dp, 1500._dp], 5, 0, &
         15.e6_dp, 1500._dp, int(b'010'), &
         zero_phase, &
         [18.251615135369136_dp, 6.5196304149259642e-5_dp, 1._dp, 1._dp, 0._dp, &
         5938.9644418365005e3_dp, 5117.1193673733613e3_dp, 1._dp], &
         zero_phase, 'case 6')

    call properties_case([40.e6_dp, 1800._dp], 5, 0, &
         40.e6_dp, 1800._dp, int(b'100'), &
         zero_phase, zero_phase, &
         [41.1059667898_dp, 7.47361303430445e-5_dp, 1._dp, 1._dp, 0._dp, &
         6778.692374e3_dp, 5805.597635e3_dp, 1._dp], &
         'case 7')

    call properties_case([1100._dp, 200._dp], 0, 0, &
         705.4398983797181e6_dp, 200._dp, int(b'001'), &
         [1100._dp, 26.327459229124077e-5_dp, 1._dp, 1._dp, 0._dp, &
         1316.3235489053382e3_dp, 675.0145503783217e3_dp, 1._dp], &
         zero_phase, zero_phase, 'case 8')

    call properties_case([750._dp, 700._dp], 0, 0, &
         499.1631891111185e6_dp, 700._dp, int(b'100'), &
         zero_phase, zero_phase, &
         [750._dp, 10.00106970654385e-5_dp, 1._dp, 1._dp, 0._dp, &
         3036.494209999675e3_dp, 2370.94329118485e3_dp, 1._dp], &
         'case 9')

    call properties_case([300._dp, 950._dp], 0, 0, &
         166.01957224317457e6_dp, 950._dp, int(b'100'), &
         zero_phase, zero_phase, &
         [300._dp, 5.906938097580561e-5_dp, 1._dp, 1._dp, 0._dp, &
         4079.034132083807e3_dp, 3525.635557939892e3_dp, 1._dp], &
         'case 10')

    call fluid%destroy()
    call rock%destroy()
    deallocate(primary, primary2, fluid_data)
    call eos%destroy()
    call thermo%destroy()
    call fson_destroy_mpi(json)
    deallocate(rp)
    deallocate(cp)

  contains

    subroutine properties_case(primary, region, expected_err, expected_pressure, &
         expected_temperature, expected_composition, expected_phase1, &
         expected_phase2, expected_phase3, name)

      PetscReal, intent(in) :: primary(eos%num_primary_variables)
      PetscInt, intent(in) :: region
      PetscErrorCode, intent(in) :: expected_err
      PetscReal, intent(in) :: expected_pressure, expected_temperature
      PetscInt, intent(in) :: expected_composition
      PetscReal, dimension(8), intent(in) :: expected_phase1, &
           expected_phase2, expected_phase3
      character(*), intent(in) :: name

      fluid%region = dble(region)
      fluid%permeability_factor = 1._dp
      call eos%fluid_properties(primary, rock, fluid, err)
      call eos%primary_variables(fluid, primary2)

      if (rank == 0) then
         call test%assert(expected_err, err, trim(name) // " error code")
         if (err == 0) then

            call test%assert(expected_pressure, fluid%pressure, &
                 trim(name) // " pressure")
            call test%assert(expected_temperature, fluid%temperature, &
                 trim(name) // " temperature")
            call test%assert(expected_composition, &
                 nint(fluid%phase_composition), trim(name) // " phase composition")

            call test%assert(expected_phase1, fluid%phase(1)%data, trim(name) // " phase 1")
            call test%assert(expected_phase2, fluid%phase(2)%data, trim(name) // " phase 2")
            call test%assert(expected_phase3, fluid%phase(3)%data, trim(name) // " phase 3")

            call test%assert(primary, primary2, trim(name) // " primary")

         end if
      end if

    end subroutine properties_case

  end subroutine test_eos_se_fluid_properties

!------------------------------------------------------------------------

  subroutine test_eos_se_transition(test)

    ! eos_se_transition() test

    class(unit_test_type), intent(in out) :: test
    ! Locals:
    type(fluid_type) :: old_fluid, fluid
    PetscInt,  parameter :: offset = 1, num_primary_variables = 2
    PetscReal, pointer, contiguous :: old_fluid_data(:), fluid_data(:)
    PetscReal :: old_primary(num_primary_variables), primary(num_primary_variables)
    PetscReal :: expected_primary(num_primary_variables), temperature
    PetscInt :: expected_region, expected_err
    PetscBool :: transition, expected_transition
    type(eos_se_type) :: eos
    type(IAPWS_type) :: thermo
    type(fson_value), pointer :: json
    character(2) :: json_str = '{}'
    character(60) :: title
    PetscErrorCode :: err
    PetscMPIInt :: rank
    PetscInt :: ierr
    PetscReal :: d(2)
    PetscReal, parameter :: small = 1.e-6_dp

    call MPI_COMM_RANK(PETSC_COMM_WORLD, rank, ierr)

    json => fson_parse_mpi(str = json_str)
    call thermo%init()
    call eos%init(json, thermo)
    call old_fluid%init(eos%num_components, eos%num_phases)
    call fluid%init(eos%num_components, eos%num_phases)
    allocate(old_fluid_data(old_fluid%dof), fluid_data(fluid%dof))
    old_fluid_data = 0._dp
    fluid_data = 0._dp
    call old_fluid%assign(old_fluid_data, offset)
    call fluid%assign(fluid_data, offset)

    if (rank == 0) then

       title = "Region 1 null transition"
       old_fluid%region = dble(1)
       fluid%region = old_fluid%region
       expected_region = 1
       expected_primary = [1.e5_dp, 20._dp]
       expected_transition = PETSC_FALSE
       expected_err = 0
       old_primary = expected_primary
       primary = expected_primary
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 1 to 4"
       old_fluid%region = dble(1)
       fluid%region = old_fluid%region
       expected_region = 4
       expected_primary = [16.647121334271149e5_dp, small]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [20.e5_dp, 210._dp]
       primary = [15.e5_dp, 200._dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 2 null transition"
       old_fluid%region = dble(2)
       fluid%region = old_fluid%region
       expected_region = 2
       expected_primary = [1.e5_dp, 120._dp]
       old_primary = expected_primary
       primary = expected_primary
       expected_transition = PETSC_FALSE
       expected_err = 0
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 2 to 4"
       old_fluid%region = dble(2)
       fluid%region = old_fluid%region
       expected_region = 4
       expected_primary = [85.621455812056474e5_dp, 1._dp - small]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [84.0e5_dp, 302._dp]
       primary = [86.e5_dp, 299.27215502281706_dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 2 to 3 subcritical"
       old_fluid%region = dble(2)
       fluid%region = old_fluid%region
       expected_region = 3
       expected_primary = [123.304756880772_dp, 360._dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [12.e6_dp, 360._dp]
       primary = [18.e6_dp, 360._dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 2 to 4, T > 350"
       old_fluid%region = dble(2)
       fluid%region = old_fluid%region
       expected_region = 4
       expected_primary = [18.666403421371095e6_dp, 1._dp - small]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [12.e6_dp, 360._dp]
       primary = [19.e6_dp, 360._dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 2 to 3 supercritical"
       old_fluid%region = dble(2)
       fluid%region = old_fluid%region
       expected_region = 3
       expected_primary = [215.1893440445802_dp, 390._dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [12.e6_dp, 360._dp]
       primary = [25.e6_dp, 390._dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 2 to 3 Widom delta"
       old_fluid%region = dble(2)
       fluid%region = old_fluid%region
       expected_region = 3
       expected_primary = [343.02415514272616_dp, 450._dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [30.e6_dp, 470._dp]
       primary = [45.e6_dp, 450._dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 2 WD to 3 WD"
       old_fluid%region = dble(2)
       fluid%region = old_fluid%region
       expected_region = 3
       expected_primary = [205.65308064353988_dp, 425._dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [29.e6_dp, 425._dp]
       primary = [31.e6_dp, 425._dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 2 to 3 near critical point"
       old_fluid%region = dble(2)
       fluid%region = old_fluid%region
       expected_region = 3
       expected_primary = [387.0953658924684_dp, 373.956_dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [18.e6_dp, 380._dp]
       primary = [22.1e6_dp, thermo%critical%temperature + 1.e-2_dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 2 to 5"
       old_fluid%region = dble(2)
       fluid%region = old_fluid%region
       expected_region = 5
       expected_primary = [10.e6_dp, 820._dp]
       old_primary = [9.e6_dp, 790._dp]
       primary = expected_primary
       expected_transition = PETSC_TRUE
       expected_err = 0
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 4 null transition"
       old_fluid%region = dble(4)
       fluid%region = old_fluid%region
       expected_region = 4
       expected_primary = [1.e5_dp, 0.5_dp]
       old_primary = expected_primary
       primary = expected_primary
       expected_transition = PETSC_FALSE
       expected_err = 0
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 4 to 1"
       temperature = 299.27215502281706_dp
       old_fluid%region = dble(4)
       old_fluid%temperature = temperature
       fluid%region = old_fluid%region
       expected_region = 1
       expected_primary = [85.90917681818182e5_dp, 300.02645326107097_dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [85.e5_dp, 0.1_dp]
       primary = [86.e5_dp, -0.01_dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 4 to 2"
       temperature = 212.38453531849041_dp
       old_fluid%region = dble(4)
       old_fluid%temperature = temperature
       fluid%region = old_fluid%region
       expected_region = 2
       expected_primary = [20.08331325e5_dp, 212.59487472987195_dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [20.e5_dp, 0.9_dp]
       primary = [20.1e5_dp, 1.02_dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 4 to supercritical"
       old_fluid%region = dble(4)
       old_fluid%temperature = 370._dp
       fluid%region = old_fluid%region
       expected_region = 3
       expected_primary = [220.23600782546993_dp, 375.32149429845668_dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [21.043367318975246e6_dp, 0.6_dp]
       primary = [22.2e6_dp, 0.8_dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 4 to supercritical region 2"
       old_fluid%region = dble(4)
       old_fluid%temperature = 370._dp
       fluid%region = old_fluid%region
       expected_region = 2
       expected_primary = [24.5e6_dp, 402.70985569261154_dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [21.043367318975246e6_dp, 0.6_dp]
       primary = [24.5e6_dp, 1.0_dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 4 to region 3 liquid, T > 350"
       old_fluid%region = dble(4)
       old_fluid%temperature = 356.99181334434775_dp
       fluid%region = old_fluid%region
       expected_region = 3
       expected_primary = [510.39402907654625_dp, 362.91787808947413_dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [18.e6_dp, 0.2_dp]
       primary = [20.e6_dp, -0.1_dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 4 to region 3 vapour, T > 350"
       old_fluid%region = dble(4)
       old_fluid%temperature = 373.93854042827775_dp
       fluid%region = old_fluid%region
       expected_region = 3
       expected_primary = [312.74816150605153_dp, 373.94040546390397_dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [22.062e6_dp, 0.99_dp]
       primary = [22.063e6_dp, 1.01_dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 4 to near-critical region 3 vapour"
       old_fluid%region = dble(4)
       old_fluid%temperature = 373.945_dp
       fluid%region = old_fluid%region
       expected_region = 3
       expected_primary = [314.69704712591363_dp, 373.94531352826823_dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [22.063731864615474e6_dp, 0.95_dp]
       primary = [22.0639e6_dp, 1.05_dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 4 to near-critical region 3 liquid"
       old_fluid%region = dble(4)
       old_fluid%temperature = 373.945_dp
       fluid%region = old_fluid%region
       expected_region = 3
       expected_primary = [329.70896096413639_dp, 373.94409015750455_dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [22.063731864615474e6_dp, 0.02_dp]
       primary = [22.063e6_dp, -0.04_dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 4 to region 2, T > 350"
       old_fluid%region = dble(4)
       old_fluid%temperature = 350.00000000000387_dp
       old_fluid%phase(1)%density = 575._dp
       old_fluid%phase(1)%saturation = 0.01_dp
       old_fluid%phase(1)%mass_fraction = 1._dp
       old_fluid%phase(2)%density = 120._dp
       old_fluid%phase(2)%saturation = 0.99_dp
       old_fluid%phase(2)%mass_fraction = 1._dp
       fluid%region = old_fluid%region
       expected_region = 2
       expected_primary = [16.529147723441228e6_dp, 350.00000000000387_dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [16.529164252605481e6_dp, 0.99_dp]
       primary = [16.529164252605481e6_dp, 1.01_dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 3 null transition"
       old_fluid%region = dble(3)
       fluid%region = old_fluid%region
       expected_region = 3
       expected_primary = [450._dp, 390._dp]
       expected_transition = PETSC_FALSE
       expected_err = 0
       old_primary = expected_primary
       primary = expected_primary
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 3 to 1"
       old_fluid%region = dble(3)
       fluid%region = old_fluid%region
       expected_region = 1
       expected_primary = [23.43972168985525e6_dp, 340._dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [670._dp, 360._dp]
       primary = [650._dp, 340._dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 3 to 2, T < 350"
       old_fluid%region = dble(3)
       old_fluid%pressure = 17.856503054949517e6_dp
       fluid%region = old_fluid%region
       expected_region = 2
       expected_primary = [14.500492505102368e6_dp, 340._dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [120._dp, 360._dp]
       primary = [91._dp, 340._dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 3 liquid to 4, T < 350"
       old_fluid%region = dble(3)
       fluid%region = old_fluid%region
       expected_region = 4
       expected_primary = [15.540148054706076e6_dp, 0.29233698197382446_dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [600._dp, 360._dp]
       primary = [450._dp, 345._dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 3 vapour to 4, T < 350"
       old_fluid%region = dble(3)
       fluid%region = old_fluid%region
       expected_region = 4
       expected_primary = [14.600181056805235e6_dp, 0.9473529053320567_dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [150._dp, 380._dp]
       primary = [120._dp, 340._dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 3 to 2, T > 350"
       old_fluid%region = dble(3)
       old_fluid%pressure = 20.18070653002556e6_dp
       fluid%region = old_fluid%region
       expected_region = 2
       expected_primary = [17.403804418775717e6_dp, 380._dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [150._dp, 370._dp]
       primary = [90._dp, 380._dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 1 to 3"
       old_fluid%region = dble(1)
       fluid%region = old_fluid%region
       expected_region = 3
       expected_primary = [633.2633405333486_dp, 360._dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [40.e6_dp, 340._dp]
       primary = [35.e6_dp, 360._dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 1 to subcritical region 3, T < Tc, P < Pc"
       old_fluid%region = dble(1)
       fluid%region = old_fluid%region
       expected_region = 3
       expected_primary = [563.75348104046191_dp, 360._dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [40.e6_dp, 340._dp]
       primary = [21.5e6_dp, 360._dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 1 to subcritical region 3, T > Tc, P < Pc"
       old_fluid%region = dble(1)
       fluid%region = old_fluid%region
       expected_region = 3
       expected_primary = [471.20844415025863_dp, 373.946_dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [30.e6_dp, 340._dp]
       primary = [21.8e6_dp, 380._dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 1 to supercritical region 3"
       old_fluid%region = dble(1)
       fluid%region = old_fluid%region
       expected_region = 3
       expected_primary = [569.8416683921789_dp, 380._dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [40.e6_dp, 340._dp]
       primary = [35.e6_dp, 380._dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 1 to 3 Widom delta"
       old_fluid%region = dble(1)
       fluid%region = old_fluid%region
       expected_region = 3
       expected_primary = [434.4842520915164_dp, 465._dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [70.e6_dp, 340._dp]
       primary = [60.e6_dp, 465._dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 1 to 4 T > 350"
       old_fluid%region = dble(1)
       fluid%region = old_fluid%region
       expected_region = 4
       expected_primary = [19.888468913341358e6_dp, small]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [30.e6_dp, 340._dp]
       primary = [18.e6_dp, 370._dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 1 to region 3 through critical point"
       old_fluid%region = dble(1)
       fluid%region = old_fluid%region
       old_primary = [20.e6_dp, 345._dp]
       d = [thermo%critical%pressure, thermo%critical%temperature] - old_primary
       primary = old_primary + 1.2 * d
       expected_region = 3
       expected_primary = [182.22481495020713_dp, 379.7352_dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 5 to 2"
       old_fluid%region = dble(5)
       fluid%region = old_fluid%region
       expected_region = 2
       expected_primary = [9.e6_dp, 790._dp]
       old_primary = [10.e6_dp, 820._dp]
       primary = expected_primary
       expected_transition = PETSC_TRUE
       expected_err = 0
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 1 to 0"
       old_fluid%region = dble(1)
       old_fluid%phase(1)%density = 883.6_dp
       fluid%region = old_fluid%region
       expected_region = 0
       expected_primary = [926.166054848291_dp, 200._dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [95.e6_dp, 240._dp]
       primary = [105.e6_dp, 200._dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 0 to 1"
       old_fluid%region = dble(0)
       fluid%region = old_fluid%region
       expected_region = 1
       expected_primary = [91.992e6_dp, 330._dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [1100._dp, 360._dp]
       primary = [780._dp, 330._dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 2 to 0, 560 deg C"
       old_fluid%region = dble(2)
       old_fluid%phase(2)%density = 410.8_dp
       fluid%region = old_fluid%region
       expected_region = 0
       expected_primary = [461.10721312443064_dp, 550._dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [95.e6_dp, 560._dp]
       primary = [105.e6_dp, 550._dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 2 to 0, 700 deg C"
       old_fluid%region = dble(2)
       old_fluid%phase(2)%density = 279.4_dp
       fluid%region = old_fluid%region
       expected_region = 0
       expected_primary = [284.9681368052739_dp, 700._dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [98.e6_dp, 695._dp]
       primary = [101.e6_dp, 700._dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 2 to 0, 820 deg C"
       old_fluid%region = dble(2)
       old_fluid%phase(2)%density = 150.87_dp
       fluid%region = old_fluid%region
       expected_region = 0
       expected_primary = [153.53804022029152_dp, 820._dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [65.e6_dp, 780._dp]
       primary = [70.e6_dp, 820._dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 0 to 2, 560 deg C"
       old_fluid%region = dble(0)
       fluid%region = old_fluid%region
       expected_region = 2
       expected_primary = [80.069574777e6_dp, 560._dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [450._dp, 550._dp]
       primary = [347._dp, 560._dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 0 to 2, 750 deg C"
       old_fluid%region = dble(0)
       fluid%region = old_fluid%region
       expected_region = 2
       expected_primary = [95.0811754256e6_dp, 750._dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [270._dp, 760._dp]
       primary = [240._dp, 750._dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 0 to 2, from 820 deg C"
       old_fluid%region = dble(0)
       fluid%region = old_fluid%region
       expected_region = 2
       expected_primary = [71.424931308e6_dp, 770._dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [188.52_dp, 820._dp]
       primary = [170._dp, 770._dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 5 to 0"
       old_fluid%region = dble(5)
       old_fluid%phase(2)%density = 87.05_dp
       fluid%region = old_fluid%region
       expected_region = 0
       expected_primary = [102.00657834029073_dp, 910._dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [45.e6_dp, 900._dp]
       primary = [53.e6_dp, 910._dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 0 to 5"
       old_fluid%region = dble(0)
       fluid%region = old_fluid%region
       expected_region = 5
       expected_primary = [49.485509729e6_dp, 910._dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [99._dp, 900._dp]
       primary = [95._dp, 910._dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 3 to 0"
       old_fluid%region = dble(3)
       fluid%region = old_fluid%region
       expected_region = 0
       expected_primary = [530._dp, 500._dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [525._dp, 480._dp]
       primary = [530._dp, 500._dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

       title = "Region 0 to 3"
       old_fluid%region = dble(0)
       fluid%region = old_fluid%region
       expected_region = 3
       expected_primary = [525._dp, 480._dp]
       expected_transition = PETSC_TRUE
       expected_err = 0
       old_primary = [530._dp, 500._dp]
       primary = [525._dp, 480._dp]
       call eos%transition(old_primary, primary, old_fluid, fluid, transition, err)
       call transition_compare(test, expected_primary, expected_region, &
            expected_transition, expected_err, primary, fluid, transition, err, title)

    end if

    call old_fluid%destroy()
    call fluid%destroy()
    deallocate(old_fluid_data, fluid_data)
    call eos%destroy()
    call thermo%destroy()
    call fson_destroy_mpi(json)

  end subroutine test_eos_se_transition

!------------------------------------------------------------------------

  subroutine test_eos_se_errors(test)

    ! eos_se error handling

    class(unit_test_type), intent(in out) :: test
    ! Locals:
    PetscInt, parameter :: n = 4
    type(fluid_type) :: fluid
    type(rock_type) :: rock
    PetscInt, parameter :: num_components = 1
    PetscInt,  parameter :: offset = 1
    PetscReal, pointer, contiguous :: fluid_data(:)
    PetscReal, parameter :: data(n, num_components + 1) = reshape([ &
           20.e6_dp, 101.e6_dp, 55.e6_dp, 1400._dp, &
           360._dp, 20._dp, 1400._dp, 400._dp], [n, num_components + 1])
    PetscInt, parameter :: region(n) = [1, 2, 5, 0]
    PetscReal :: primary(num_components + 1)
    type(eos_se_type) :: eos
    type(IAPWS_type) :: thermo
    class(relative_permeability_type), allocatable :: rp
    class(capillary_pressure_type), allocatable :: cp
    type(fson_value), pointer :: json
    character(120) :: json_str = &
         '{"rock": {"relative_permeability": {"type": "linear", "liquid": [0.2, 0.8], "vapour": [0.2, 0.8]}}}'
    PetscInt :: i
    PetscErrorCode :: err
    PetscMPIInt :: rank
    PetscInt :: ierr

    call MPI_COMM_RANK(PETSC_COMM_WORLD, rank, ierr)

    json => fson_parse_mpi(str = json_str)
    call thermo%init()
    call eos%init(json, thermo)
    call setup_relative_permeabilities(json, rp)
    call setup_capillary_pressures(json, cp)

    call fluid%init(num_components, eos%num_phases)
    call rock%init()
    allocate(fluid_data(fluid%dof))
    fluid_data = 0._dp
    call fluid%assign(fluid_data, offset)

    call rock%assign_relative_permeability(rp)
    call rock%assign_capillary_pressure(cp)

    do i = 1, n
       primary = data(i, :)
       fluid%region = dble(region(i))
       call eos%fluid_properties(primary, rock, fluid, err)
       if (rank == 0) then
          call test%assert(1, err, "error code")
       end if
    end do

    call fluid%destroy()
    call rock%destroy()
    deallocate(fluid_data)
    call eos%destroy()
    call thermo%destroy()
    call fson_destroy_mpi(json)
    deallocate(rp)
    deallocate(cp)

  end subroutine test_eos_se_errors

!------------------------------------------------------------------------

  subroutine test_eos_se_conductivity(test)

    ! Test eos_se heat conductivity

    class(unit_test_type), intent(in out) :: test
    ! Locals:
    type(fson_value), pointer :: json
    type(IAPWS_type) :: thermo
    type(eos_se_type) :: eos
    PetscReal, pointer, contiguous :: fluid_data(:), rock_data(:)
    type(fluid_type) :: fluid
    type(rock_type) :: rock
    PetscInt :: offset = 1
    PetscReal :: cond, expected_cond
    PetscReal, parameter :: tol = 1.e-7_dp
    PetscMPIInt :: rank
    PetscInt :: ierr

    call MPI_COMM_RANK(PETSC_COMM_WORLD, rank, ierr)

    json => fson_parse_mpi(str = '{}')
    call thermo%init()
    call eos%init(json, thermo)
    call fluid%init(eos%num_components, eos%num_phases)
    call rock%init()
    allocate(fluid_data(fluid%dof), rock_data(rock%dof))

    fluid_data = 0._dp
    rock_data = 0._dp
    rock_data(4:5) = [1.5_dp, 1.0_dp]

    call fluid%assign(fluid_data, offset)
    call rock%assign(rock_data, offset)

    if (rank == 0) then

       associate(sl => fluid_data(12))

         sl = 0.0_dp
         expected_cond = 1.0_dp
         cond = eos%conductivity(rock, fluid)
         call test%assert(expected_cond, cond, "sl = 0.0", tol)

         sl = 0.25_dp
         expected_cond = 1.25_dp
         cond = eos%conductivity(rock, fluid)
         call test%assert(expected_cond, cond, "sl = 0.25", tol)

         sl = 0.5_dp
         expected_cond = 1.3535534_dp
         cond = eos%conductivity(rock, fluid)
         call test%assert(expected_cond, cond, "sl = 0.5", tol)

         sl = 0.75_dp
         expected_cond = 1.4330127_dp
         cond = eos%conductivity(rock, fluid)
         call test%assert(expected_cond, cond, "sl = 0.75", tol)

         sl = 1.0_dp
         expected_cond = 1.5_dp
         cond = eos%conductivity(rock, fluid)
         call test%assert(expected_cond, cond, "sl = 1.0", tol)

       end associate

    end if

    call rock%destroy()
    call fluid%destroy()
    call eos%destroy()
    call thermo%destroy()
    call fson_destroy_mpi(json)
    deallocate(fluid_data, rock_data)

  end subroutine test_eos_se_conductivity

!------------------------------------------------------------------------

  subroutine test_eos_se_phase_saturations(test)
    ! Test eos_se phase saturations in regions 0, 3 and 5

    class(unit_test_type), intent(in out) :: test
    ! Locals:
    type(fson_value), pointer :: json
    type(IAPWS_type) :: thermo
    type(eos_se_type) :: eos
    PetscReal, pointer, contiguous :: fluid_data(:)
    type(fluid_type) :: fluid
    PetscInt :: offset = 1
    PetscMPIInt :: rank
    PetscInt :: ierr

    call MPI_COMM_RANK(PETSC_COMM_WORLD, rank, ierr)

    json => fson_parse_mpi(str = '{}')
    call thermo%init()
    call eos%init(json, thermo)
    call fluid%init(eos%num_components, eos%num_phases)
    allocate(fluid_data(fluid%dof))
    fluid_data = 0._dp
    call fluid%assign(fluid_data, offset)

    if (rank == 0) then

       call saturations_test([700._dp, 360._dp], 3, [1._dp, 0._dp, 0._dp], "case 1")
       call saturations_test([550._dp, 370._dp], 3, [1._dp, 0._dp, 0._dp], "case 2")
       call saturations_test([150._dp, 370._dp], 3, [0._dp, 1._dp, 0._dp], "case 3")
       call saturations_test([150._dp, 380._dp], 3, [0._dp, 1._dp, 0._dp], "case 4")
       call saturations_test([400._dp, 500._dp], 3, [0._dp, 0._dp, 1._dp], "case 5")
       call saturations_test([600._dp, 450._dp], 3, [0._dp, 0._dp, 1._dp], "case 6")

       call saturations_test([20.e6_dp, 1200._dp], 5, [0._dp, 1._dp, 0._dp], "case 7")
       call saturations_test([30.e6_dp, 1200._dp], 5, [0._dp, 0._dp, 1._dp], "case 8")

       call saturations_test([900._dp, 360._dp], 0, [1._dp, 0._dp, 0._dp], "case 9")
       call saturations_test([750._dp, 600._dp], 0, [0._dp, 0._dp, 1._dp], "case 10")
       call saturations_test([120._dp, 950._dp], 0, [0._dp, 0._dp, 1._dp], "case 11")

    end if

    call fluid%destroy()
    call eos%destroy()
    call thermo%destroy()
    call fson_destroy_mpi(json)
    deallocate(fluid_data)

  contains

    subroutine saturations_test(primary, region, expected_saturations, name)

      PetscReal, intent(in) :: primary(eos%num_primary_variables)
      PetscInt, intent(in) :: region
      PetscReal, intent(in) :: expected_saturations(eos%num_phases)
      character(*), intent(in) :: name
      ! Locals:
      PetscReal :: saturations(eos%num_phases), props(2)
      PetscInt :: i
      PetscErrorCode :: err

      select case (region)
      case (0, 3)
         call thermo%region(region)%ptr%properties(primary, props, err)
         fluid%pressure = props(1)
      case default
         fluid%pressure = primary(1)
      end select
      fluid%temperature = primary(2)
      fluid%region = region
      call fluid%update_phase_composition(thermo)
      call eos%phase_saturations(primary, fluid)

      do i = 1, eos%num_phases
         saturations(i) = fluid%phase(i)%saturation
      end do
      call test%assert(expected_saturations, saturations, name)

    end subroutine saturations_test

  end subroutine test_eos_se_phase_saturations

! ------------------------------------------------------------------------

  subroutine test_eos_se_check_primary_variables(test)
    ! Test eos_se check_primary_variables in regions 0, 3 and 5

    class(unit_test_type), intent(in out) :: test
    ! Locals:
    type(fson_value), pointer :: json
    type(IAPWS_type) :: thermo
    type(eos_se_type) :: eos
    PetscReal, pointer, contiguous :: fluid_data(:)
    type(fluid_type) :: fluid
    PetscInt :: offset = 1
    PetscMPIInt :: rank
    PetscReal, allocatable :: primary(:)
    PetscInt :: ierr

    call MPI_COMM_RANK(PETSC_COMM_WORLD, rank, ierr)

    json => fson_parse_mpi(str = '{}')
    call thermo%init()
    call eos%init(json, thermo)
    call fluid%init(eos%num_components, eos%num_phases)
    allocate(fluid_data(fluid%dof))
    fluid_data = 0._dp
    call fluid%assign(fluid_data, offset)
    allocate(primary(eos%num_primary_variables))

    if (rank == 0) then

       primary = [550._dp, 360._dp]
       call check_primary_test(primary, 3, 0, "case 1")
       primary = [400._dp, 500._dp]
       call check_primary_test(primary, 3, 0, "case 2")
       primary = [1000._dp, 360._dp]
       call check_primary_test(primary, 3, 1, "case 3")
       primary = [200._dp, 810._dp]
       call check_primary_test(primary, 3, 1, "case 4")

       primary = [20.e6_dp, 1000._dp]
       call check_primary_test(primary, 5, 0, "case 5")
       primary = [51.e6_dp, 1200._dp]
       call check_primary_test(primary, 5, 1, "case 6")
       primary = [40.e6_dp, 2001._dp]
       call check_primary_test(primary, 5, 1, "case 7")

       primary = [1100._dp, 300._dp]
       call check_primary_test(primary, 0, 0, "case 8")
       primary = [900._dp, 500._dp]
       call check_primary_test(primary, 0, 0, "case 9")
       primary = [110._dp, 900._dp]
       call check_primary_test(primary, 0, 0, "case 10")
       primary = [750._dp, 900._dp]
       call check_primary_test(primary, 0, 0, "case 11")

    end if

    call fluid%destroy()
    call eos%destroy()
    call thermo%destroy()
    call fson_destroy_mpi(json)
    deallocate(fluid_data, primary)

  contains

    subroutine check_primary_test(primary, region, expected_err, name)

      PetscReal, intent(in out) :: primary(eos%num_primary_variables)
      PetscInt, intent(in) :: region
      PetscErrorCode, intent(in) :: expected_err
      character(*), intent(in) :: name
      ! Locals:
      PetscErrorCode :: err
      PetscBool :: changed

      fluid%region = dble(region)
      call eos%check_primary_variables(fluid, primary, changed, err)
      call test%assert(expected_err, err, name)

    end subroutine check_primary_test

  end subroutine test_eos_se_check_primary_variables

!------------------------------------------------------------------------

  subroutine test_eos_se_convert_fluid(test)
    ! Test eos_se convert_fluid ()

    class(unit_test_type), intent(in out) :: test
    ! Locals:
    type(fson_value), pointer :: json
    type(IAPWS_type) :: thermo
    type(eos_se_type) :: eos
    PetscReal, pointer, contiguous :: fluid_data(:), rock_data(:)
    type(fluid_type) :: fluid(2)
    type(rock_type) :: rock
    class(relative_permeability_type), allocatable :: rp
    class(capillary_pressure_type), allocatable :: cp
    PetscInt :: offset(2), rock_offset = 1
    PetscMPIInt :: rank
    PetscInt :: ierr, i, dof
    PetscErrorCode :: err

    call MPI_COMM_RANK(PETSC_COMM_WORLD, rank, ierr)

    json => fson_parse_mpi(str = '{}')
    call thermo%init()
    call eos%init(json, thermo)
    call setup_relative_permeabilities(json, rp)
    call setup_capillary_pressures(json, cp)

    do i = 1, 2
       call fluid(i)%init(eos%num_components, eos%num_phases)
    end do
    dof = fluid(1)%dof
    allocate(fluid_data(2 * dof))
    fluid_data = 0._dp
    offset = [1, 1 + dof]
    do i = 1, 2
       call fluid(i)%assign(fluid_data, offset(i))
    end do

    call rock%init()
    allocate(rock_data(rock%dof))
    call rock%assign(rock_data, rock_offset)
    call rock%assign_relative_permeability(rp)
    call rock%assign_capillary_pressure(cp)

    if (rank == 0) then

       call convert_fluid_test( &
            [1.e5_dp, 20._dp], 1, 1, [1._dp, 0._dp, 0._dp], "L")

       call convert_fluid_test( &
            [1.e5_dp, 120._dp], 2, 2, [0._dp, 1._dp, 0._dp], "V")

       call convert_fluid_test( &
            [1.e5_dp, 0.3_dp], 4, 3, [0.7_dp, 0.3_dp, 0._dp], "2P")

       call convert_fluid_test( &
            [600._dp, 390._dp], 3, 1, [1._dp, 0._dp, 0._dp], "SL")

       call convert_fluid_test( &
            [163._dp, 385._dp], 3, 2, [0._dp, 1._dp, 0._dp], "SV")

       call convert_fluid_test( &
            [291._dp, 400._dp], 3, 3, [0.50009577917747694_dp, &
            0.499904220823_dp, 0._dp], "SW")

       call convert_fluid_test( &
            [650._dp, 360._dp], 3, 1, [1._dp, 0._dp, 0._dp], "3L")

       call convert_fluid_test( &
            [150._dp, 370._dp], 3, 2, [0._dp, 1._dp, 0._dp], "3V")

       call convert_fluid_test( &
            [10.e6_dp, 1200._dp], 5, 2, [0._dp, 1._dp, 0._dp], "HV")

       call convert_fluid_test( &
            [30.e6_dp, 1200._dp], 5, 2, [0._dp, 1._dp, 0._dp], "HVS")

       call convert_fluid_test( &
            [900._dp, 360._dp], 0, 1, [1._dp, 0._dp, 0._dp], "0L")

    end if

    do i = 1, 2
       call fluid(i)%destroy()
    end do
    call rock%destroy()
    deallocate(rp)
    deallocate(cp)
    call eos%destroy()
    call thermo%destroy()
    call fson_destroy_mpi(json)
    deallocate(fluid_data, rock_data)

  contains

    subroutine convert_fluid_test(primary, region, &
         expected_phase_composition, expected_saturations, name)

      PetscReal, intent(in) :: primary(eos%num_primary_variables)
      PetscInt, intent(in) :: region
      PetscInt, intent(in) :: expected_phase_composition
      PetscReal, intent(in) :: expected_saturations(eos%num_mobile_phases)
      character(*), intent(in) :: name
      ! Locals:
      PetscReal :: sat(eos%num_mobile_phases)

      fluid(1)%region = dble(region)
      call eos%fluid_properties(primary, rock, fluid(1), err)
      fluid_data(offset(2): offset(2) + dof - 1) = &
           fluid_data(offset(1): offset(1) + dof - 1)
      call eos%convert_fluid(fluid(1), fluid(2))

      call test%assert(expected_phase_composition, &
           nint(fluid(2)%phase_composition), name // ' phases')
      sat = [fluid(2)%phase(1)%saturation, fluid(2)%phase(2)%saturation, &
           fluid(2)%phase(3)%saturation]
      call test%assert(expected_saturations, sat, name // ' saturations')

    end subroutine convert_fluid_test

  end subroutine test_eos_se_convert_fluid

!------------------------------------------------------------------------

  subroutine test_eos_se_fluid_continuity(test)

    ! Test eos_se fluid continuity

    class(unit_test_type), intent(in out) :: test
    ! Locals:
    type(fson_value), pointer :: json
    type(IAPWS_type) :: thermo
    type(eos_se_type) :: eos
    PetscReal, pointer, contiguous :: fluid_data(:), rock_data(:)
    type(fluid_type) :: fluid1, fluid2
    type(rock_type) :: rock
    class(relative_permeability_type), allocatable :: rp
    class(capillary_pressure_type), allocatable :: cp
    PetscMPIInt :: rank
    PetscInt :: ierr
    PetscReal, allocatable :: primary1(:), primary2(:)
    PetscReal :: props(2), t, d, P

    PetscErrorCode :: err

    call MPI_COMM_RANK(PETSC_COMM_WORLD, rank, ierr)

    json => fson_parse_mpi(str = '{}')
    call thermo%init()
    call eos%init(json, thermo)
    allocate(primary1(eos%num_primary_variables))
    allocate(primary2(eos%num_primary_variables))
    call fluid1%init(eos%num_components, eos%num_phases)
    call fluid2%init(eos%num_components, eos%num_phases)
    call rock%init()
    allocate(fluid_data(fluid1%dof + fluid2%dof))
    allocate(rock_data(rock%dof))
    call setup_relative_permeabilities(json, rp)
    call setup_capillary_pressures(json, cp)

    fluid_data = 0._dp
    rock_data = 0._dp

    call fluid1%assign(fluid_data, 1)
    call fluid2%assign(fluid_data, fluid1%dof + 1)
    call rock%assign(rock_data, 1)
    call rock%assign_relative_permeability(rp)
    call rock%assign_capillary_pressure(cp)

    if (rank == 0) then

       ! region 1 / 3
       associate (P1 => primary1(1), T1 => primary1(2), &
            d2 => primary2(1), T2 => primary2(2), &
            density => props(1))
         P1 = 40.e6_dp
         T1 = thermo%temperature_bdy_1_3
         call thermo%water%properties(primary1, props, err)
         d2 = density
         T2 = T1
       end associate
       fluid1%region = dble(1)
       fluid2%region = dble(3)
       call eos%fluid_properties(primary1, rock, fluid1, err)
       call eos%fluid_properties(primary2, rock, fluid2, err)
       call fluid_compare(test, fluid1, fluid2, "region 1/3")

       ! region 2 / 3
       associate (P1 => primary1(1), T1 => primary1(2), &
            d2 => primary2(1), T2 => primary2(2), &
            density => props(1))
         T1 = 400._dp
         call thermo%boundary23%pressure(T1, P1)
         call thermo%steam%properties(primary1, props, err)
         d2 = density
         T2 = T1
       end associate
       fluid1%region = dble(2)
       fluid2%region = dble(3)
       call eos%fluid_properties(primary1, rock, fluid1, err)
       call eos%fluid_properties(primary2, rock, fluid2, err)
       call fluid_compare(test, fluid1, fluid2, "region 2/3")

       ! region 4 at 350 deg C
       associate (P1 => primary1(1), Sv1 => primary1(2), &
            P2 => primary2(1), Sv2 => primary2(2))
         P1 = thermo%saturation_pressure_bdy_1_3
         Sv1 = 0.5_dp
         P2 = P1 + 1.e-9_dp
         Sv2 = Sv1
       end associate
       fluid1%region = dble(4)
       fluid2%region = dble(4)
       call eos%fluid_properties(primary1, rock, fluid1, err)
       call eos%fluid_properties(primary2, rock, fluid2, err)
       call fluid_compare(test, fluid1, fluid2, "region 4 350 C")

       ! region 4 at 350 deg C case 2
       associate (P1 => primary1(1), Sv1 => primary1(2), &
            P2 => primary2(1), Sv2 => primary2(2))
         P1 = thermo%saturation_pressure_bdy_1_3 - 1.e-6_dp
         Sv1 = 0.5_dp
         P2 = thermo%saturation_pressure_bdy_1_3 + 1.e-6_dp
         Sv2 = Sv1
       end associate
       fluid1%region = dble(4)
       fluid2%region = dble(4)
       call eos%fluid_properties(primary1, rock, fluid1, err)
       call eos%fluid_properties(primary2, rock, fluid2, err)
       call fluid_compare(test, fluid1, fluid2, "region 4 350 C case 2")

       ! region 4 / 3 liquid
       associate (P1 => primary1(1), Sv1 => primary1(2), &
            d2 => primary2(1), T2 => primary2(2))
         P1 = 18.e6_dp
         Sv1 = 0._dp
         call thermo%saturation%temperature(P1, t, err)
         select type (region => thermo%supercritical)
         type is (IAPWS_region3_type)
            call region%saturation_density([P1, t], &
                 PETSC_TRUE, d, err, PETSC_TRUE)
         end select
         d2 = d + 1.e-9_dp
         T2 = t
       end associate
       fluid1%region = dble(4)
       fluid2%region = dble(3)
       call eos%fluid_properties(primary1, rock, fluid1, err)
       call eos%fluid_properties(primary2, rock, fluid2, err)
       call fluid_compare(test, fluid1, fluid2, "region 4/3 L")

       ! region 4 / 3 liquid, near-critical
       associate (P1 => primary1(1), Sv1 => primary1(2), &
            d2 => primary2(1), T2 => primary2(2))
         P1 = 21.99e6_dp
         Sv1 = 0._dp
         call thermo%saturation%temperature(P1, t, err)
         select type (region => thermo%supercritical)
         type is (IAPWS_region3_type)
            call region%saturation_density([P1, t], &
                 PETSC_TRUE, d, err, PETSC_TRUE)
         end select
         d2 = d
         T2 = t + 1e-9_dp
       end associate
       fluid1%region = dble(4)
       fluid2%region = dble(3)
       call eos%fluid_properties(primary1, rock, fluid1, err)
       call eos%fluid_properties(primary2, rock, fluid2, err)
       call fluid_compare(test, fluid1, fluid2, "region 4/3 near-critical L")

       ! region 4 / 3 vapour
       associate (P1 => primary1(1), Sv1 => primary1(2), &
            d2 => primary2(1), T2 => primary2(2))
         P1 = 18.e6_dp
         Sv1 = 1._dp
         call thermo%saturation%temperature(P1, t, err)
         select type (region => thermo%supercritical)
         type is (IAPWS_region3_type)
            call region%saturation_density([P1, t], &
                 PETSC_FALSE, d, err, PETSC_TRUE)
         end select
         d2 = d - 1.e-9_dp
         T2 = t
       end associate
       fluid1%region = dble(4)
       fluid2%region = dble(3)
       call eos%fluid_properties(primary1, rock, fluid1, err)
       call eos%fluid_properties(primary2, rock, fluid2, err)
       call fluid_compare(test, fluid1, fluid2, "region 4/3 V")

       ! region 4 / 3 vapour, near-critical
       associate (P1 => primary1(1), Sv1 => primary1(2), &
            d2 => primary2(1), T2 => primary2(2))
         P1 = 21.99e6_dp
         Sv1 = 1._dp
         call thermo%saturation%temperature(P1, t, err)
         select type (region => thermo%supercritical)
         type is (IAPWS_region3_type)
            call region%saturation_density([P1, t], &
                 PETSC_FALSE, d, err, PETSC_TRUE)
         end select
         d2 = d
         T2 = t + 1.e-9_dp
       end associate
       fluid1%region = dble(4)
       fluid2%region = dble(3)
       call eos%fluid_properties(primary1, rock, fluid1, err)
       call eos%fluid_properties(primary2, rock, fluid2, err)
       call fluid_compare(test, fluid1, fluid2, "region 4/3 near-critical V")

       ! region 4 liquid / vapour at critical point
       associate (P1 => primary1(1), Sv1 => primary1(2), &
            P2 => primary2(1), Sv2 => primary2(2))
         P1 = thermo%critical%pressure - 1.e-9_dp
         Sv1 = 0._dp
         P2 = P1
         Sv2 = 1._dp
       end associate
       fluid1%region = dble(4)
       fluid2%region = dble(4)
       call eos%fluid_properties(primary1, rock, fluid1, err)
       call eos%fluid_properties(primary2, rock, fluid2, err)
       fluid2%liquidlike_fraction = fluid1%liquidlike_fraction ! don't test
       call single_phase_fluid_compare(test, fluid1, fluid2, 1, 2, "region 4 L/V CP")

       ! region 3 critical point density
       associate (d1 => primary1(1), T1 => primary1(2), &
            d2 => primary2(1), T2 => primary2(2))
         d1 = thermo%critical%density - 1.e-8_dp
         T1 = thermo%critical%temperature
         d1 = thermo%critical%density + 1.e-8_dp
         T2 = T1
       end associate
       fluid1%region = dble(3)
       fluid2%region = dble(3)
       call eos%fluid_properties(primary1, rock, fluid1, err)
       call eos%fluid_properties(primary2, rock, fluid2, err)
       call single_phase_fluid_compare(test, fluid1, fluid2, 2, 3, &
            "region 3 CP rho")

       ! region 3 critical point temperature
       associate (d1 => primary1(1), T1 => primary1(2), &
            d2 => primary2(1), T2 => primary2(2))
         d1 = thermo%critical%density
         T1 = thermo%critical%temperature
         d2 = d1
         T2 = T1 + 1.e-8_dp
       end associate
       fluid1%region = dble(3)
       fluid2%region = dble(3)
       call eos%fluid_properties(primary1, rock, fluid1, err)
       call eos%fluid_properties(primary2, rock, fluid2, err)
       fluid2%liquidlike_fraction = fluid1%liquidlike_fraction ! don't test
       call fluid_compare(test, fluid1, fluid2, "region 3 CP T", tol = 1.e-9_dp)

       ! region 2 / 5 subcritical
       associate (P1 => primary1(1), T1 => primary1(2), &
            P2 => primary2(1), T2 => primary2(2))
         P1 = 20.e6_dp
         T1 = 800._dp
         P2 = P1
         T2 = T1
       end associate
       fluid1%region = dble(2)
       fluid2%region = dble(5)
       call eos%fluid_properties(primary1, rock, fluid1, err)
       call eos%fluid_properties(primary2, rock, fluid2, err)
       call fluid_compare(test, fluid1, fluid2, "region 2/5")

       ! region 2 / 5 supercritical
       associate (P1 => primary1(1), T1 => primary1(2), &
            P2 => primary2(1), T2 => primary2(2))
         P1 = 30.e6_dp
         T1 = 800._dp
         P2 = P1
         T2 = T1
       end associate
       fluid1%region = dble(2)
       fluid2%region = dble(5)
       call eos%fluid_properties(primary1, rock, fluid1, err)
       call eos%fluid_properties(primary2, rock, fluid2, err)
       call fluid_compare(test, fluid1, fluid2, "region 2/5 SC")

       ! region 3 sub/supercritical liquid
       associate (d1 => primary1(1), T1 => primary1(2), &
            d2 => primary2(1), T2 => primary2(2))
         d1 = 350._dp
         T1 = thermo%critical%temperature - 1.e-9_dp
         d2 = d1
         T2 = thermo%critical%temperature + 1.e-9_dp
       end associate
       fluid1%region = dble(3)
       fluid2%region = dble(3)
       call eos%fluid_properties(primary1, rock, fluid1, err)
       call eos%fluid_properties(primary2, rock, fluid2, err)
       call single_phase_fluid_compare(test, fluid1, fluid2, &
            1, 3, "region 3 sub/super L")

       ! region 3 sub/supercritical vapour
       associate (d1 => primary1(1), T1 => primary1(2), &
            d2 => primary2(1), T2 => primary2(2))
         T1 = 380._dp
         T2 = T1
         select type (region3 => thermo%region(3)%ptr)
         type is (IAPWS_region3_type)
            P = region3%computed_critical_pressure - 1.e-6_dp
            call region3%density([P, T1], d1, &
                 err, polish = PETSC_TRUE)
            P = region3%computed_critical_pressure + 1.e-6_dp
            call region3%density([P, T2], d2, &
                 err, polish = PETSC_TRUE)
         end select
       end associate
       fluid1%region = dble(3)
       fluid2%region = dble(3)
       call eos%fluid_properties(primary1, rock, fluid1, err)
       call eos%fluid_properties(primary2, rock, fluid2, err)
       call single_phase_fluid_compare(test, fluid1, fluid2, &
            2, 3, "region 3 sub/super V")

       ! region 3 near-critical
       associate (d1 => primary1(1), T1 => primary1(2), &
            d2 => primary2(1), T2 => primary2(2))
         d1 = 328._dp
         T1 = 374._dp
         d2 = d1
         T2 = T1 + 1.e-9_dp
       end associate
       fluid1%region = dble(3)
       fluid2%region = dble(3)
       call eos%fluid_properties(primary1, rock, fluid1, err)
       call eos%fluid_properties(primary2, rock, fluid2, err)
       call single_phase_fluid_compare(test, fluid1, fluid2, &
            3, 3, "region 3 near-critical")

     end if

    call fluid1%destroy()
    call fluid2%destroy()
    call rock%destroy()
    call eos%destroy()
    call thermo%destroy()
    call fson_destroy_mpi(json)
    deallocate(fluid_data, primary1, primary2)
    call rp%destroy()
    deallocate(rp)
    call cp%destroy()
    deallocate(cp)

  end subroutine test_eos_se_fluid_continuity

!------------------------------------------------------------------------

end module eos_se_test_module
