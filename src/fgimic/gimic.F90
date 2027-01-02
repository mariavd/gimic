!
! GIMIC - a pretty advanced 'Hello World!' program.
!

#include "config.h"

program gimic
    use globals_module
    use getkw_class
    use settings_module
    use teletype_module
    use basis_class
    use timer_module
    use magnet_module
    use cao2sao_class
    use grid_class
    use basis_class
    use dens_class
    use overlap_module
    use jtensor_class
    use jtensor_offload
    use jfield_class
    use divj_class
    use edens_class
    use velocity_class
    use vortex_module
    use streamfunction_module
    use stagnation_module
    use lorentzcp_module
    use caos_module
    use gaussint_module
    ! acid and jav stuff
    use acid_module
    !$ use omp_lib
    implicit none

    type(molecule_t) :: mol
    type(getkw_t) :: input
    type(grid_t) :: grid
    type(jfield_t) :: jf
    type(dens_t) :: xdens
    real(DP), dimension(3) :: magnet

    integer(I4) :: nthreads

    ! Advanced.testing: the switches that give results for tests of the code
    ! only run when the input names them (testing_check)
    integer(I4), parameter :: N_TESTING = 4
    character(13), dimension(N_TESTING), parameter :: testing_names = &
        (/ 'diamag       ', 'paramag      ', 'giao         ', 'common_origin' /)
    logical, dimension(N_TESTING) :: testing_allowed = .false.
    logical, dimension(N_TESTING) :: testing_used = .false.

    call start_klocka()
    call new_getkw(input)
    call set_debug_level(3)

    call program_header
    ! the team size actually obtained, not the requested maximum
    nthreads=1
    !$omp parallel
    !$omp master
    !$ nthreads=omp_get_num_threads()
    !$omp end master
    !$omp end parallel
    !$ write(str_g, '(a,i0)') 'OpenMP threads: ', nthreads
    !$ call msg_out(str_g)
    call initialize()
    call driver()
    call finalize()

    call stockas_klocka()
    call msg_out('Hello World! (tm)')
    call nl
    call msg_out('done.')
    call nl

    if (your_results_are_questionable) then
        call msg_error('Your results are questionable.')
        call nl
    end if

contains
    subroutine initialize()
        integer(I4) :: i
        character(BUFLEN) :: fdate
        integer(I4), dimension(:), pointer :: iptr
        real(DP), dimension(:), pointer :: dptr


        call getkw(input, 'debug', debug_level)
        call set_debug_level(debug_level)

        call getkw(input, 'title', settings%title)
        call getkw(input, 'basis', settings%basis)
        call getkw(input, 'xdens', settings%xdens)
        call getkw(input, 'density', settings%density)
        call getkw(input, 'nucleus', settings%nucleus)
        call getkw(input, 'xdens_nuc', settings%xdens_nuc)
        call getkw(input, 'xdens_nuc_spin', settings%xdens_nuc_spin)
        call getkw(input, 'magnet_axis', settings%magnet_axis)
        call getkw(input, 'magnet', settings%magnet)
        settings%magnet_given=keyword_is_set(input, 'magnet')
        call getkw(input, 'openshell', settings%is_uhf)
        call getkw(input, 'dryrun', settings%dryrun)
        call getkw(input, 'calc', settings%calc)
        call getkw(input, 'xdens', settings%xdens)
        call getkw(input, 'density', settings%density)
        call getkw(input, 'mofile', settings%mofile)
        call getkw(input, 'mos', settings%morange)

        settings%use_spherical=.false.
        settings%screen_thrs = SCREEN_THRS
        call getkw(input, 'Advanced.spherical', settings%use_spherical)
        call getkw(input, 'Advanced.GIAO', settings%use_giao)
        if (settings%nucleus /= 0) then
            ! the vector potential of a nuclear moment has no gauge origin
            ! to choose, so there are no GIAO terms
            settings%use_giao=.false.
            if (settings%is_uhf) then
                call msg_error('nucleus: implemented for closed-shell &
                    &molecules only')
                stop 1
            end if
        end if
        call getkw(input, 'Advanced.diamag', settings%use_diamag)
        call getkw(input, 'Advanced.paramag',settings%use_paramag)
        call getkw(input, 'xdens4c', settings%xdens4c)
        settings%four_c = (len_trim(settings%xdens4c) > 0)
        call getkw(input, 'xdens4c_part', settings%xdens4c_part)
        call getkw(input, 'xdens2c', settings%xdens2c)
        call getkw(input, 'xdens2c_current', settings%xdens2c_current)
        call getkw(input, 'xdens2c_part', settings%xdens2c_part)
        settings%two_c = (len_trim(settings%xdens2c) > 0)
        ! a selection for the other kind of file would be ignored and the
        ! total current calculated without a word
        if (keyword_is_set(input, 'xdens4c_part') .and. &
            .not.settings%four_c) then
            call msg_error('xdens4c_part selects a part of the current of &
                &xdens4c, which is not given (for xdens2c: xdens2c_part &
                &and xdens2c_current)')
            stop 1
        end if
        if ((keyword_is_set(input, 'xdens2c_current') .or. &
            keyword_is_set(input, 'xdens2c_part')) .and. &
            .not.settings%two_c) then
            call msg_error('xdens2c_current and xdens2c_part select a part &
                &of the current of xdens2c, which is not given (for &
                &xdens4c: xdens4c_part)')
            stop 1
        end if
        call getkw(input, 'xdensff', settings%xdensff)
        call getkw(input, 'xdensff_current', settings%xdensff_current)
        settings%finite_field = (len_trim(settings%xdensff) > 0)
        call getkw(input, 'Advanced.screening', settings%use_screening)
        call getkw(input, 'Advanced.screening_thrs', settings%screen_thrs)
        call getkw(input, 'Advanced.divj_step', settings%divj_step)
        call getkw(input, 'Advanced.velocity_cutoff', settings%velocity_cutoff)
        call getkw(input, 'Advanced.check_electrons', settings%check_electrons)
        call getkw(input, 'Advanced.allow_common_origin', &
            settings%allow_common_origin)
        call read_testing()
        settings%vti_ascii = read_format('vti_format')
        settings%vtu_ascii = read_format('vtu_format')

        call getkw(input, 'Essential.acid', settings%acid)
        call getkw(input, 'Essential.lorentz', settings%lorentz)
        call getkw(input, 'Essential.trace', settings%trace)
        call getkw(input, 'Essential.jmod', settings%jmod)
        call getkw(input, 'Essential.prop', settings%prop)
        call getkw(input, 'Properties.shielding', settings%shielding)
        call getkw(input, 'Properties.magnetizability', settings%magnetizability)
        call getkw(input, 'Properties.anapole', settings%anapole)
        settings%anapole_origin_set = &
            keyword_is_set(input, 'Properties.anapole_origin')
        if (settings%anapole_origin_set) then
            call getkw(input, 'Properties.anapole_origin', &
                settings%anapole_origin)
        end if
        if (keyword_is_set(input, 'Properties.nuclei')) then
            nullify(iptr)
            call getkw_ptr(input, 'Properties.nuclei', iptr)
            if (associated(iptr)) then
                allocate(settings%nuclei(size(iptr)))
                settings%nuclei = iptr
            end if
        end if
        call getkw(input, 'Properties.rotational_g', settings%rotational_g)
        call getkw(input, 'Properties.spin_rotation', settings%spin_rotation)
        call getkw(input, 'Properties.hyperfine', settings%hyperfine)
        call getkw(input, 'Properties.gtensor', settings%gtensor)
        call getkw(input, 'Properties.so_effective_charges', &
            settings%so_effective_charges)
        if (keyword_is_set(input, 'Properties.so_charges')) then
            nullify(dptr)
            call getkw_ptr(input, 'Properties.so_charges', dptr)
            if (associated(dptr)) then
                allocate(settings%so_charges(size(dptr)))
                settings%so_charges = dptr
            end if
        end if
        call getkw(input, 'Properties.temperature', settings%temperature)
        settings%rotational_density_electronic = read_rotational_density()
        if (keyword_is_set(input, 'Properties.isotope_masses')) then
            nullify(dptr)
            call getkw_ptr(input, 'Properties.isotope_masses', dptr)
            if (associated(dptr)) then
                allocate(settings%isotope_masses(size(dptr)))
                settings%isotope_masses = dptr
            end if
        end if
        if (keyword_is_set(input, 'Properties.nuclear_g')) then
            nullify(dptr)
            call getkw_ptr(input, 'Properties.nuclear_g', dptr)
            if (associated(dptr)) then
                allocate(settings%nuclear_g(size(dptr)))
                settings%nuclear_g = dptr
            end if
        end if
        if (settings%prop .and. .not.settings%shielding .and. &
            .not.settings%magnetizability .and. .not.settings%anapole .and. &
            .not.settings%rotational_g .and. .not.settings%spin_rotation &
            .and. .not.settings%hyperfine .and. .not.settings%gtensor) then
            call msg_error('prop=on with shielding=off, magnetizability=off &
                &and anapole=off: nothing to compute')
            stop 1
        end if
        ! (a finite-field density refuses both with its own message)
        if (settings%prop .and. settings%gtensor .and. &
            .not.settings%finite_field) then
            if (.not.settings%is_uhf) then
                call msg_error('Properties.gtensor needs an open-shell &
                    &density (openshell=true)')
                stop 1
            end if
            if (settings%nucleus /= 0) then
                call msg_error('Properties.gtensor does not go with nucleus')
                stop 1
            end if
        end if
        if (settings%prop .and. settings%hyperfine .and. &
            .not.settings%finite_field) then
            if (.not.settings%is_uhf) then
                call msg_error('Properties.hyperfine needs an open-shell &
                    &density (openshell=true)')
                stop 1
            end if
            if (settings%nucleus /= 0) then
                call msg_error('Properties.hyperfine does not go with nucleus')
                stop 1
            end if
            if (settings%temperature <= 0.d0) then
                call msg_error('Properties.temperature must be positive')
                stop 1
            end if
        end if
        if (settings%prop .and. settings%is_uhf .and. &
            (settings%rotational_g .or. settings%spin_rotation)) then
            call msg_error('Properties.rotational_g and spin_rotation are &
                &implemented for closed-shell molecules only')
            stop 1
        end if
        if (settings%four_c) call check_four_c()
        if (settings%two_c) call check_two_c()
        if (settings%finite_field) call check_finite_field()
        call getkw(input, 'Essential.tropicity', settings%tropicity)
        call getkw(input, 'Essential.vorticity', settings%vorticity)
        if (settings%vorticity .and. settings%calc(1:4) /= 'divj') then
            call msg_warn('vorticity=on needs calc=divj, ignored')
            settings%vorticity=.false.
        end if
        if (settings%lorentz .and. settings%calc(1:5) /= 'cdens' .and. &
            settings%calc(1:4) /= 'divj') then
            call msg_warn('lorentz=on needs calc=cdens or calc=divj, ignored')
            settings%lorentz=.false.
        end if
        if (settings%trace .and. settings%calc(1:5) /= 'cdens') then
            call msg_warn('trace=on needs calc=cdens, ignored')
            settings%trace=.false.
        end if
        if ((settings%lorentz .or. settings%trace) .and. &
            settings%nucleus /= 0) then
            call msg_warn('lorentz=on and trace=on are for the current &
                &induced by a magnetic field, ignored with nucleus')
            settings%lorentz=.false.
            settings%trace=.false.
        end if
        call getkw(input, 'Essential.velocity', settings%velocity)
        if (settings%velocity .and. settings%calc(1:5) /= 'cdens') then
            call msg_warn('velocity=on needs calc=cdens, ignored')
            settings%velocity=.false.
        end if
        if (settings%velocity .and. settings%four_c) then
            call four_c_error('Essential.velocity')
        end if
        if (settings%velocity .and. settings%two_c) then
            ! not tested with the two-component current
            call two_c_error('Essential.velocity')
        end if
        if (settings%velocity .and. settings%finite_field) then
            call finite_field_error('Essential.velocity=on (the velocity is &
                &defined per unit field)')
        end if
        call getkw(input, 'Tropicity.max_step', settings%trop_step)
        call getkw(input, 'Tropicity.accuracy', settings%trop_accuracy)
        call getkw(input, 'Tropicity.tolerance', settings%trop_tol)
        call getkw(input, 'Tropicity.max_length', settings%trop_length)
        call getkw(input, 'Tropicity.capture', settings%trop_capture)
        if (settings%tropicity .and. settings%is_uhf) then
            call msg_warn('The tropicity is not available for open-shell &
                &systems, skipped')
            settings%tropicity=.false.
        end if


        call msg_out(fdate())

        call msg_out(' TITLE: '// trim(settings%title))
        call nl

        if (.not.settings%use_giao .and. .not.settings%four_c .and. &
            .not.settings%two_c .and. .not.settings%finite_field) then
            call msg_info('GIAOs not used!')
            call nl
        end if

        ! GIAO=off given in the input for an ordinary XDENS: GIMIC cannot
        ! tell how the density was made (with nucleus the GIAO terms do not
        ! exist, and xdens4c, xdens2c and xdensff say it themselves)
        if (.not.settings%use_giao .and. settings%nucleus == 0 .and. &
            .not.settings%four_c .and. .not.settings%two_c .and. &
            .not.settings%finite_field .and. &
            keyword_is_set(input, 'Advanced.GIAO')) then
            call testing_check('giao', 'GIAO=off', &
                'GIAO=off leaves out the terms of the field-dependent basis &
                &functions. With', &
                'densities from a GIAO calculation, which all interfaces &
                &write, the current is wrong.')
        end if
        if (settings%use_diamag .neqv. settings%use_paramag) then
            if (.not.settings%use_diamag) then
                call testing_check('diamag', 'diamag=off', &
                    'The split into diamagnetic and paramagnetic terms depends &
                    &on where the molecule', &
                    'lies in the coordinate system: one term alone is not a &
                    &physical quantity.')
            else
                call testing_check('paramag', 'paramag=off', &
                    'The split into diamagnetic and paramagnetic terms depends &
                    &on where the molecule', &
                    'lies in the coordinate system: one term alone is not a &
                    &physical quantity.')
            end if
        end if

        if (.not.settings%use_diamag) then
            call msg_info( 'Diamagnetic contributions not calculated!')
            call nl
        end if
        if (.not.settings%use_paramag) then
            call msg_info( 'Paramagnetic contributions not calculated!')
            call nl
        end if
        if ((.not.settings%use_diamag).and.(.not.settings%use_paramag)) then
            call msg_out( '    ...this does not make sense...')
            call nl
            call msg_critical( '    PLEASE SEEK PROFESSIONAL HELP, ASAP!  ')
            call nl
            stop
        end if
    end subroutine

    ! xdens4c: the current density tensor from four-component first-order
    ! densities (experimental). The matrices are in the Cartesian basis, the
    ! file itself says if it is for London orbitals or a common gauge
    ! origin, and it does not give the electron density, so what depends on GIAOs, spherical functions,
    ! the electron density or open shells is refused or switched off.
    subroutine check_four_c()
        if (settings%is_uhf) call four_c_error('openshell=on')
        if (settings%nucleus /= 0 .and. &
            keyword_is_set(input, 'xdens_nuc_spin')) then
            ! the four-component current holds the spin terms already
            call four_c_error('xdens_nuc_spin')
        end if
        if (settings%calc(1:5) == 'edens') call four_c_error('calc=edens')
        if (settings%prop .and. &
            (settings%rotational_g .or. settings%spin_rotation)) then
            ! these use the non-relativistic electron density relations
            call four_c_error('Properties.rotational_g and spin_rotation')
        end if
        if (.not.settings%use_diamag .or. .not.settings%use_paramag) then
            ! the four-component current has no such split
            call four_c_error('diamag=off or paramag=off')
        end if
        if (keyword_is_set(input, 'Advanced.GIAO') .and. settings%use_giao) then
            call four_c_error('GIAO=on (the XDENS4C file says if it is for &
                &London orbitals)')
        end if
        if (keyword_is_set(input, 'Advanced.spherical') .and. &
            settings%use_spherical) then
            call four_c_error('spherical=on (XDENS4C matrices are in the &
                &Cartesian basis of MOL)')
        end if
        settings%use_giao=.false.
        settings%use_spherical=.false.
        call msg_note('EXPERIMENTAL: four-component current density from ' &
            // trim(settings%xdens4c))
        call nl
        call msg_note('  Cartesian basis; the tensor is contracted with +B &
            &as usual')
        call nl
    end subroutine

    ! the model of the XDENS4C file
    subroutine print_four_c_model()
        character(3) :: balance

        balance='RKB'
        if (xdens%rmb4c) balance='RMB'
        if (xdens%four_c_v3) then
            write(str_g, '(a,f4.1,a,3f11.7)') 'xdens4c: open shell, S =', &
                xdens%spin4c, ', g (diagonal)', xdens%g4c(1,1), &
                xdens%g4c(2,2), xdens%g4c(3,3)
            call msg_info(str_g)
            select case (settings%xdens4c_part)
                case ('orbital')
                    call msg_info('xdens4c: only the orbital part of the &
                        &current (independent of the temperature)')
                case ('curie')
                    write(str_g, '(a,f10.3,a)') 'xdens4c: only the Curie &
                        &part of the current, at', settings%temperature, ' K'
                    call msg_info(str_g)
                case default
                    write(str_g, '(a,f10.3,a)') 'xdens4c: thermal average &
                        &of the current at', settings%temperature, ' K'
                    call msg_info(str_g)
            end select
        end if
        if (xdens%nuc4c) then
            call msg_info('xdens4c: ' // balance // ', response to the &
                &magnetic moment of a nucleus')
        else if (xdens%london4c) then
            call msg_info('xdens4c: ' // balance // ', London orbitals')
        else if (xdens%four_c_v2 .or. xdens%four_c_v3) then
            write(str_g, '(3a,3f12.6)') 'xdens4c: ', balance, &
                ', common gauge origin (bohr)', xdens%gauge4c
            call msg_info(str_g)
        else
            call msg_info('xdens4c: ' // balance // ', common gauge origin; &
                &the current depends on the origin')
        end if
    end subroutine

    subroutine four_c_error(what)
        character(*), intent(in) :: what

        call msg_error('xdens4c cannot be used with ' // what)
        stop 1
    end subroutine

    ! xdens2c: the Pauli current from two-component (spin-orbit) densities
    ! (experimental). The matrices are in the Cartesian basis and the file
    ! says if it is for London orbitals or a common gauge origin.
    subroutine check_two_c()
        if (settings%four_c) call two_c_error('xdens4c')
        if (settings%is_uhf) call two_c_error('openshell=on')
        ! the field of a nuclear moment needs the transformed operator
        if (settings%nucleus /= 0) call two_c_error('nucleus')
        if (settings%calc(1:5) == 'edens') call two_c_error('calc=edens')
        if (settings%prop .and. &
            (settings%rotational_g .or. settings%spin_rotation)) then
            ! these use the non-relativistic electron density relations
            call two_c_error('Properties.rotational_g and spin_rotation')
        end if
        if (.not.settings%use_diamag .or. .not.settings%use_paramag) then
            call two_c_error('diamag=off or paramag=off')
        end if
        if (keyword_is_set(input, 'Advanced.GIAO') .and. settings%use_giao) then
            call two_c_error('GIAO=on (the XDENS_2C file says if it is for &
                &London orbitals)')
        end if
        if (keyword_is_set(input, 'Advanced.spherical') .and. &
            settings%use_spherical) then
            call two_c_error('spherical=on (XDENS_2C matrices are in the &
                &Cartesian basis of MOL)')
        end if
        select case (settings%xdens2c_current)
        case ('total', 'orbital', 'spin')
        case default
            call msg_error('xdens2c_current must be total, orbital or spin, &
                &not ' // trim(settings%xdens2c_current))
            stop 1
        end select
        settings%use_giao=.false.
        settings%use_spherical=.false.
        call msg_note('EXPERIMENTAL: two-component current density from ' &
            // trim(settings%xdens2c))
        call nl
        call msg_note('  non-relativistic current operator with electron &
            &spin (Pauli): no picture-change')
        call nl
        call msg_note('  correction, do not trust it close to heavy nuclei')
        call nl
        if (settings%xdens2c_current /= 'total') then
            call msg_note('  only the ' // trim(settings%xdens2c_current) &
                // ' part of the current is computed')
            call nl
        end if
    end subroutine

    subroutine print_two_c_model()
        if (xdens%two_c_v2) then
            write(str_g, '(a,f4.1,a,3f11.7)') 'xdens2c: open shell, S =', &
                xdens%spin2c, ', g (diagonal)', xdens%g2c(1,1), &
                xdens%g2c(2,2), xdens%g2c(3,3)
            call msg_info(str_g)
            select case (settings%xdens2c_part)
                case ('orbital')
                    call msg_info('xdens2c: only the orbital part of the &
                        &current (independent of the temperature)')
                case ('curie')
                    write(str_g, '(a,f10.3,a)') 'xdens2c: only the Curie &
                        &part of the current, at', settings%temperature, ' K'
                    call msg_info(str_g)
                case default
                    write(str_g, '(a,f10.3,a)') 'xdens2c: thermal average &
                        &of the current at', settings%temperature, ' K'
                    call msg_info(str_g)
            end select
        end if
        if (xdens%london2c) then
            call msg_info('xdens2c: London orbitals')
        else
            write(str_g, '(a,3f12.6)') 'xdens2c: common gauge origin (bohr)', &
                settings%gauge_origin
            call msg_info(str_g)
        end if
    end subroutine

    ! xdensff: the current in a finite field from the density matrix of a
    ! calculation in that field (experimental). There is one field, so no
    ! tensor: whatever needs the response to three field directions, or is
    ! defined as a derivative with respect to the field, is refused.
    subroutine check_finite_field()
        if (settings%four_c) call finite_field_error('xdens4c')
        if (settings%two_c) call finite_field_error('xdens2c')
        if (settings%is_uhf) then
            call finite_field_error('openshell=on (the spin is in the &
                &matrices P^x, P^y, P^z of XDENS_FF)')
        end if
        if (settings%nucleus /= 0) call finite_field_error('nucleus')
        if (settings%calc(1:5) == 'edens') call finite_field_error('calc=edens')
        ! prop=on: the field of the current at the nuclei and its magnetic
        ! moment (finite_field_property); the other properties are
        ! derivatives with respect to the field or need three directions
        if (settings%prop) then
            if (settings%calc(1:5) /= 'cdens') then
                call finite_field_error('Essential.prop=on with another &
                    &calc than cdens')
            end if
            if (settings%anapole) call finite_field_error('Properties.anapole')
            if (settings%rotational_g .or. settings%spin_rotation) then
                call finite_field_error('Properties.rotational_g or &
                    &spin_rotation')
            end if
            if (settings%hyperfine) then
                call finite_field_error('Properties.hyperfine (the field of &
                    &the spin current at the nuclei is printed with &
                    &shielding=on)')
            end if
            if (settings%gtensor) call finite_field_error('Properties.gtensor')
        end if
        if (settings%acid) then
            call finite_field_error('Essential.acid=on (needs the tensor for &
                &three field directions)')
        end if
        if (settings%lorentz .or. settings%trace) then
            call finite_field_error('Essential.lorentz=on or trace=on &
                &(need the tensor for three field directions)')
        end if
        if (.not.settings%use_diamag .or. .not.settings%use_paramag) then
            call finite_field_error('diamag=off or paramag=off')
        end if
        if (keyword_is_set(input, 'Advanced.GIAO') .and. settings%use_giao) then
            call finite_field_error('GIAO=on (the XDENS_FF file says if it &
                &is for London orbitals)')
        end if
        if (keyword_is_set(input, 'Advanced.spherical') .and. &
            settings%use_spherical) then
            call finite_field_error('spherical=on (XDENS_FF matrices are in &
                &the Cartesian basis of MOL)')
        end if
        if (trim(settings%magnet_axis) == 'X') then
            call finite_field_error('magnet_axis=X (the field is that of &
                &the density file)')
        end if
        ! a zero vector is otherwise taken as "no magnet keyword"
        if (keyword_is_set(input, 'magnet') .and. &
            .not.sum(settings%magnet**2) > 0.d0) then
            call finite_field_error('magnet=[0,0,0] (leave magnet out, the &
                &field is that of the density file)')
        end if
        select case (settings%xdensff_current)
        case ('total', 'orbital', 'spin')
        case default
            call msg_error('xdensff_current must be total, orbital or spin, &
                &not ' // trim(settings%xdensff_current))
            stop 1
        end select
        settings%use_giao=.false.
        settings%use_spherical=.false.
        call msg_note('EXPERIMENTAL: current density in a finite magnetic &
            &field from ' // trim(settings%xdensff))
        call nl
        if (settings%xdensff_current /= 'total') then
            call msg_note('  only the ' // trim(settings%xdensff_current) &
                // ' part of the current is computed')
            call nl
        end if
    end subroutine

    ! A density for a common gauge origin gives a current that depends on
    ! the origin and, in an ordinary basis set, is far from divergence free:
    ! integrated currents depend on the plane (for HOF in a small basis set
    ! half planes that start at the same nucleus give 6 and -82 nA/T). The
    ! numbers and pictures look like any others, so the run stops unless the
    ! input asks for it.
    subroutine common_origin_stop(key)
        character(*), intent(in) :: key

        testing_used(4)=.true.
        if (settings%allow_common_origin .or. testing_allowed(4)) then
            call msg_warn(key // ': common gauge origin, allowed by &
                &Advanced.testing. The current')
            call msg_warn('depends on the origin and is not divergence free: &
                &do not interpret current strengths')
            call nl
            return
        end if
        call msg_error(key // ': the density is for a common gauge origin. &
            &Its current depends on')
        call msg_error('the origin and is not divergence free, so current &
            &strengths and maps of it can be')
        call msg_error('completely wrong. Compute the density with London &
            &orbitals (GIAOs).')
        call msg_error('For tests of the code, testing=common_origin in the &
            &Advanced section runs it all the same.')
        stop 1
    end subroutine

    ! Advanced.testing: the names of the testing-only switches this input
    ! means to use, separated by commas or blanks: diamag, paramag, giao,
    ! common_origin
    subroutine read_testing()
        character(256) :: list
        character(32) :: word
        integer(I4) :: i, j, k

        list=''
        call getkw(input, 'Advanced.testing', list)
        do i=1, len(list)
            if (list(i:i) == ',' .or. list(i:i) == '+' .or. &
                list(i:i) == ';') list(i:i)=' '
        end do
        i=1
        do while (i <= len_trim(list))
            if (list(i:i) == ' ') then
                i=i+1
                cycle
            end if
            j=index(list(i:), ' ')
            if (j == 0) then
                j=len_trim(list)+1
            else
                j=i+j-1
            end if
            word=list(i:j-1)
            do k=1, len_trim(word)
                if (word(k:k) >= 'A' .and. word(k:k) <= 'Z') &
                    word(k:k)=achar(iachar(word(k:k))+32)
            end do
            k=findloc(testing_names == word(1:13) .and. &
                len_trim(word) <= 13, .true., 1)
            if (k == 0) then
                call msg_error('Advanced.testing: unknown name ' // &
                    trim(word) // ' (diamag, paramag, giao, common_origin)')
                stop 1
            end if
            testing_allowed(k)=.true.
            i=j
        end do
    end subroutine

    ! A switch that is for tests of the code: stop unless Advanced.testing
    ! names it.
    subroutine testing_check(name, what, why1, why2)
        character(*), intent(in) :: name, what, why1, why2
        integer(I4) :: k

        k=findloc(testing_names == name, .true., 1)
        testing_used(k)=.true.
        if (testing_allowed(k)) then
            call msg_warn(what // ', allowed by Advanced.testing: for tests &
                &of the code, do not interpret the results')
            call nl
            return
        end if
        call msg_error(what // ' is for tests of the code only.')
        call msg_error(why1)
        call msg_error(why2)
        call msg_error('If this is a test, add testing=' // name // &
            ' to the Advanced section.')
        stop 1
    end subroutine

    ! A name in Advanced.testing that this run did not need: stop, so that a
    ! permission does not stay in an input it was not meant for.
    subroutine testing_unused()
        integer(I4) :: k

        do k=1, N_TESTING
            if (testing_allowed(k) .and. .not.testing_used(k)) then
                call msg_error('Advanced.testing names ' // &
                    trim(testing_names(k)) // ', but this run does not use it.')
                call msg_error('Remove it from the input.')
                stop 1
            end if
        end do
    end subroutine

    subroutine print_finite_field_model()
        real(DP) :: b

        b=norm2(xdens%ff_field)
        write(str_g, '(a,3es16.8)') 'xdensff: field (au)   ', xdens%ff_field
        call msg_info(str_g)
        write(str_g, '(a,es16.8,a,es16.8,a)') 'xdensff: |B| =', b, ' au =', &
            b*AU2TESLA, ' T'
        call msg_info(str_g)
        if (xdens%londonff) then
            call msg_info('xdensff: London orbitals')
        else
            write(str_g, '(a,3f12.6)') 'xdensff: common gauge origin (bohr)', &
                xdens%ff_gauge
            call msg_info(str_g)
            call msg_info('xdensff: the current depends on the gauge origin')
        end if
        if (xdens%nff == 4) then
            call msg_info('xdensff: with spin matrices, the spin current is &
                &1/2 curl s')
        else
            call msg_info('xdensff: no spin matrices, orbital current only')
            if (settings%xdensff_current == 'spin') then
                call msg_error('xdensff_current=spin, but ' // &
                    trim(settings%xdensff) // ' has no spin matrices')
                stop 1
            end if
        end if
        call msg_info('xdensff: all currents are j/|B|, the current in this &
            &field per unit field;')
        call msg_info('  they are not derivatives and change with the field &
            &strength')
    end subroutine

    subroutine finite_field_error(what)
        character(*), intent(in) :: what

        call msg_error('xdensff cannot be used with ' // what)
        stop 1
    end subroutine

    subroutine two_c_error(what)
        character(*), intent(in) :: what

        call msg_error('xdens2c cannot be used with ' // what)
        stop 1
    end subroutine

    ! Properties.rotational_density: true for electronic, false for tensor
    ! (the default); not case sensitive
    function read_rotational_density() result(electronic)
        logical :: electronic

        character(BUFLEN) :: mode
        integer(I4) :: i

        mode = 'tensor'
        call getkw(input, 'Properties.rotational_density', mode)
        do i=1,len_trim(mode)
            if (mode(i:i) >= 'A' .and. mode(i:i) <= 'Z') then
                mode(i:i) = achar(iachar(mode(i:i)) + 32)
            end if
        end do
        select case (trim(adjustl(mode)))
        case ('tensor')
            electronic = .false.
        case ('electronic')
            electronic = .true.
        case default
            call msg_error('Properties.rotational_density must be tensor or &
                &electronic, not ' // trim(mode))
            stop 1
        end select
    end function

    ! Advanced.vti_format or Advanced.vtu_format: true for ascii, false for
    ! binary (the default); not case sensitive
    function read_format(key) result(ascii)
        character(*), intent(in) :: key
        logical :: ascii

        character(BUFLEN) :: fmt
        integer(I4) :: i

        fmt = 'binary'
        call getkw(input, 'Advanced.' // key, fmt)
        do i=1,len_trim(fmt)
            if (fmt(i:i) >= 'A' .and. fmt(i:i) <= 'Z') then
                fmt(i:i) = achar(iachar(fmt(i:i)) + 32)
            end if
        end do
        select case (trim(adjustl(fmt)))
        case ('binary')
            ascii = .false.
        case ('ascii')
            ascii = .true.
        case default
            call msg_error(key // ' must be binary or ascii, not ' // trim(fmt))
            stop 1
        end select
    end function

    subroutine finalize()
        call del_basis(mol)
        call del_getkw(input)
    end subroutine

    ! position of the nucleus whose magnetic moment induces the current,
    ! and the unit of the printed currents
    subroutine set_nucleus()
        type(atom_t), pointer :: atom
        character(2) :: sym

        if (settings%nucleus < 1 .or. settings%nucleus > get_natoms(mol)) then
            write(str_g, '(a,i0,a,i0,a)') 'nucleus=', settings%nucleus, &
                ': the molecule has ', get_natoms(mol), ' atoms'
            call msg_error(str_g)
            stop 1
        end if
        call get_atom(mol, settings%nucleus, atom)
        call get_coord(atom, settings%nucleus_pos)
        call get_symbol(atom, sym)
        call use_nuclear_moment_units()
        write(str_g, '(a,i0,3a)') 'Current induced by the magnetic moment &
            &of nucleus ', settings%nucleus, ' (', trim(sym), ')'
        call msg_info(str_g)
        write(str_g, '(a,3f12.6)') '  at (bohr)', settings%nucleus_pos
        call msg_info(str_g)
        call msg_info('  "magnet" is the direction of the moment; au values &
            &are per unit')
        call msg_info('  of alpha^2 m, the other unit is ' // &
            trim(current_unit))
        call nl
    end subroutine

    ! the file with the densities of this run
    function run_dens_file() result(fname)
        character(128) :: fname

        if (settings%four_c) then
            fname=settings%xdens4c
        else if (settings%two_c) then
            fname=settings%xdens2c
        else if (settings%finite_field) then
            fname=settings%xdensff
        else if (settings%nucleus /= 0) then
            fname=settings%xdens_nuc
        else
            fname=settings%xdens
        end if
    end function

    subroutine read_run_dens()
        if (settings%four_c .and. settings%nucleus /= 0) then
            ! the response to the moment of a nucleus, format version 4
            call set_nucleus()
            call read_dens4c(xdens, settings%xdens4c, settings%xdens4c_part, &
                settings%temperature, settings%nucleus, settings%nucleus_pos)
        else if (settings%four_c) then
            call read_dens4c(xdens, settings%xdens4c, settings%xdens4c_part, &
                settings%temperature)
        else if (settings%two_c) then
            call read_dens2c(xdens, settings%xdens2c, settings%xdens2c_part, &
                settings%temperature)
        else if (settings%finite_field) then
            call read_densff(xdens, settings%xdensff)
        else if (settings%nucleus /= 0) then
            call set_nucleus()
            call read_dens(xdens, settings%xdens_nuc, settings%nucleus)
        else
            call read_dens(xdens, settings%xdens)
        end if
    end subroutine

    subroutine driver
        type(cao2sao_t) :: c2s

        if (settings%use_screening) then
            call new_basis(mol, settings%basis, settings%screen_thrs)
        else
            call new_basis(mol, settings%basis, -1.d0)
        end if

        if (.not. settings%dryrun) then
            if (settings%use_spherical) then
                call new_c2sop(c2s,mol)
                call set_c2sop(mol, c2s)
            end if

            call new_dens(xdens, mol)
            call read_run_dens()
            ! a MOL file that does not match the density gives wrong
            ! results without any other sign
            if (settings%four_c) then
                call print_four_c_model()
                if (.not.xdens%nuc4c .and. .not.xdens%london4c) then
                    call common_origin_stop('xdens4c')
                end if
                ! no electron density to count, and the offload
                ! kernels do not know the four-component contraction
                call msg_info('xdens4c: electron count not checked, &
                    &current computed on the CPU')
                call nl
            else if (settings%two_c) then
                call print_two_c_model()
                if (.not.xdens%london2c) call common_origin_stop('xdens2c')
                call check_electron_count(mol, xdens, settings%check_electrons)
                ! the offload kernels do not know the spin current
                call msg_info('xdens2c: current computed on the CPU')
                call nl
            else if (settings%finite_field) then
                call print_finite_field_model()
                if (.not.xdens%londonff) call common_origin_stop('xdensff')
                if (xdens%londonff) then
                    ! tr(P S) needs the overlap of the London orbitals
                    call msg_info('xdensff: electron count not checked &
                        &(London orbitals)')
                else
                    call check_electron_count(mol, xdens, settings%check_electrons)
                end if
                call msg_info('xdensff: current computed on the CPU')
                call nl
            else
                call check_electron_count(mol, xdens, settings%check_electrons)
                call offload_init(mol, xdens)
            end if
            call testing_unused()
        end if

        ! the vortex origin search, the stream function and the stagnation
        ! graph need no grid
        if (settings%calc(1:6) == 'vortex' .or. &
            trim(settings%calc) == 'streamfunction' .or. &
            settings%calc(1:10) == 'stagnation' .or. &
            trim(settings%calc) == 'lorentz') then
            if (settings%calc(1:6) == 'vortex') then
                call run_vortex(mol, xdens)
            else if (trim(settings%calc) == 'streamfunction') then
                call run_streamfunction(mol, xdens)
            else if (trim(settings%calc) == 'lorentz') then
                call run_lorentz(mol, xdens)
            else
                call run_stagnation(mol, xdens)
            end if
            if (.not. settings%dryrun) then
                if (settings%use_spherical) then
                    call del_c2sop(c2s)
                end if
                call offload_finalize()
                call del_dens(xdens)
            end if
            return
        end if

        call new_grid(grid, input, mol)
        call plot_grid_xyz(grid, 'grid.xyz', mol)

        ! before the current density is computed, and in a dry run
        if (settings%prop .and. settings%calc(1:5) == 'cdens') then
            call check_property_files(grid, mol)
        end if

        ! xdensff in a dry run: the density was not read, the direction of
        ! the field is still that of its file
        if (settings%dryrun .and. settings%finite_field) then
            call read_densff_field(settings%xdensff, get_ncgto(mol))
        end if

        ! the electron density needs no magnetic field
        if (settings%calc(1:5) /= 'edens') then
            call get_magnet(grid, magnet)
        else
            magnet=0.d0
        end if

        if (settings%is_uhf) then
            call msg_info('Open-shell calculation')
        else if (settings%finite_field) then
            call msg_info('Finite-field calculation')
        else
            call msg_info('Closed-shell calculation')
        end if
        call nl

        if (settings%dryrun) then
            call msg_note('Dry run, not calculating ...')
            call nl
        end if

        if (settings%calc(1:5) == 'cdens') then
            call run_cdens(jf,mol,xdens)
        else if (settings%calc(1:8) == 'integral') then
            call run_integral()
        else if (settings%calc(1:4) == 'divj') then
            call run_divj(mol,xdens)
        else if (settings%calc(1:5) == 'edens') then
            call run_edens(mol,xdens)
        else
            call msg_error('gimic(): Unknown operation!')
        end if

        if (.not. settings%dryrun) then
            if (settings%use_spherical) then
                call del_c2sop(c2s)
            end if
            call offload_finalize()
            call del_dens(xdens)
        end if
        call del_grid(grid)
    end subroutine

    subroutine run_cdens(jf,mol,xdens)
        type(jfield_t) :: jf
        type(dens_t) :: xdens
        type(molecule_t) :: mol
        type(cao2sao_t) :: c2s
        type(velocity_t) :: vel
        logical :: have_dens
        call msg_out('Calculating current density')
        call msg_out('*****************************************')
        call new_jfield(jf, grid, magnet)

        if (settings%dryrun) then
            ! estimate the run time when the density is there to be read
            inquire(file=run_dens_file(), exist=have_dens)
            if (have_dens) then
                if (settings%use_spherical) then
                    call new_c2sop(c2s,mol)
                    call set_c2sop(mol, c2s)
                end if
                call new_dens(xdens, mol)
                call read_run_dens()
                ! an open-shell run computes four fields: total, alpha,
                ! beta and the spin density
                if (settings%is_uhf) then
                    call jfield_eta(jf, mol, xdens, 4.d0)
                else
                    call jfield_eta(jf, mol, xdens)
                end if
                call del_dens(xdens)
                if (settings%use_spherical) call del_c2sop(c2s)
            end if
            call del_jfield(jf)
            return
        end if

        call calc_jvectors(jf, mol, xdens)
        call jvector_plots(jf)
        if (settings%prop .and. settings%nucleus /= 0 .and. &
            .not.settings%four_c) then
            ! the four-component current holds the spin terms already
            call nuclear_spin_property(jf, mol, xdens)
        end if
        if (settings%tropicity) call tropicity_plots(jf, mol, xdens)
        if (settings%velocity) then
            call new_velocity(vel, grid, magnet)
            call calc_velocity(vel, mol, xdens)
            call velocity_plots(vel)
            call del_velocity(vel)
        end if

        if (settings%is_uhf) then
            call calc_jvectors(jf, mol, xdens, 'alpha')
            call jvector_plots(jf, 'alpha')

            call calc_jvectors(jf, mol, xdens, 'beta')
            call jvector_plots(jf, 'beta')

            call calc_jvectors(jf, mol, xdens, 'spindens')
            call jvector_plots(jf, 'spindens')
            if (settings%prop .and. settings%gtensor) then
                call gtensor_property(jf, mol, xdens)
            end if
            if (settings%prop .and. settings%hyperfine) then
                call hyperfine_property(jf, mol, xdens)
            end if
        endif
        ! last: it may overwrite the tensor with another part of the current
        if (settings%prop .and. settings%finite_field) then
            call finite_field_property(jf, mol, xdens)
        end if
        call del_jfield(jf)
    end subroutine

    subroutine run_divj(mol,xdens)
        type(dens_t) :: xdens
        type(molecule_t) :: mol
        type(divj_t) :: dj

        call msg_out('Calculating divergence of the current density')
        call msg_out('*****************************************')
        call new_divj(dj, grid, magnet)

        if (.not. settings%dryrun) then
            call calc_divj(dj, mol, xdens)
            call divj_plots(dj)
            call vorticity_plots(dj)
            call dial_plots(dj)

            if (settings%is_uhf) then
                call calc_divj(dj, mol, xdens, 'alpha')
                call divj_plots(dj, 'alpha')
                call vorticity_plots(dj, 'alpha')

                call calc_divj(dj, mol, xdens, 'beta')
                call divj_plots(dj, 'beta')
                call vorticity_plots(dj, 'beta')

                call calc_divj(dj, mol, xdens, 'spindens')
                call divj_plots(dj, 'spindens')
                call vorticity_plots(dj, 'spindens')
            end if
        end if
        call del_divj(dj)
    end subroutine

    subroutine run_vortex(mol,xdens)
        type(dens_t) :: xdens
        type(molecule_t) :: mol

        if (settings%nucleus /= 0) then
            call msg_error('calc=vortex: not with nucleus (the current of a &
                &nuclear moment has no ring-current strength)')
            stop 1
        end if
        ! xdensff in a dry run: the field is still that of its file
        if (settings%dryrun .and. settings%finite_field) then
            call read_densff_field(settings%xdensff, get_ncgto(mol))
        end if
        if (settings%is_uhf) then
            call msg_info('Open-shell calculation: the total current is searched')
        end if
        call vortex_search(input, mol, xdens)
    end subroutine

    subroutine run_streamfunction(mol,xdens)
        type(dens_t) :: xdens
        type(molecule_t) :: mol

        if (settings%nucleus /= 0) then
            call msg_error('calc=streamfunction: not with nucleus (the field &
                &of a nuclear moment has no single direction)')
            stop 1
        end if
        ! xdensff in a dry run: the field is still that of its file
        if (settings%dryrun .and. settings%finite_field) then
            call read_densff_field(settings%xdensff, get_ncgto(mol))
        end if
        call stream_function(input, mol, xdens)
        if (settings%is_uhf .and. .not.settings%dryrun) then
            call stream_function(input, mol, xdens, 'alpha')
            call stream_function(input, mol, xdens, 'beta')
            call stream_function(input, mol, xdens, 'spindens')
        end if
    end subroutine

    subroutine run_stagnation(mol,xdens)
        type(dens_t) :: xdens
        type(molecule_t) :: mol

        if (settings%nucleus /= 0) then
            call msg_error('calc=stagnation: not with nucleus (the field of a &
                &nuclear moment has no single direction)')
            stop 1
        end if
        ! xdensff in a dry run: the field is still that of its file
        if (settings%dryrun .and. settings%finite_field) then
            call read_densff_field(settings%xdensff, get_ncgto(mol))
        end if
        if (settings%is_uhf) then
            call msg_info('Open-shell calculation: the total current is traced')
        end if
        call stagnation_graph(input, mol, xdens)
    end subroutine

    subroutine run_lorentz(mol,xdens)
        type(dens_t) :: xdens
        type(molecule_t) :: mol

        if (settings%nucleus /= 0) then
            call msg_error('calc=lorentz: not with nucleus (the Lorentz &
                &force density is for a uniform magnetic field)')
            stop 1
        end if
        if (settings%finite_field) then
            call finite_field_error('calc=lorentz (needs the tensor for &
                &three field directions)')
        end if
        if (settings%is_uhf) then
            call msg_info('Open-shell calculation: the total current is used')
        end if
        call lorentz_critical_points(input, mol, xdens)
    end subroutine

    subroutine run_edens(mol,xdens)
        type(dens_t) :: xdens
        type(molecule_t) :: mol
        type(edens_t) :: ed

        call msg_out('Calculating the electron density')
        call msg_out('*****************************************')
        call nl
        if (settings%dryrun) return

        call new_edens(ed, grid)
        call calc_edens(ed, mol, xdens)
        call edens_plots(ed)
        call del_edens(ed)
    end subroutine

    subroutine run_integral()
        use integral_class
        type(integral_t) :: it
        type(cao2sao_t) :: c2s
        logical :: have_dens

        call msg_out('Integrating current density')
        call msg_out('*****************************************')
        call new_integral(it, grid)

        if (settings%dryrun) then
            ! estimate the run time when the density is there to be read
            inquire(file=run_dens_file(), exist=have_dens)
            if (have_dens) then
                if (settings%use_spherical) then
                    call new_c2sop(c2s,mol)
                    call set_c2sop(mol, c2s)
                end if
                call new_dens(xdens, mol)
                call read_run_dens()
                call integral_eta(grid, mol, xdens)
                call del_dens(xdens)
                if (settings%use_spherical) call del_c2sop(c2s)
            end if
            return
        end if

        call integral_eta(grid, mol, xdens)

        if (settings%jmod) then
          call msg_note('Integrating |J|')
          call integrate_modulus(it, mol, xdens)
          if (settings%is_uhf) then
              call integrate_modulus(it, mol, xdens, 'alpha')
              call integrate_modulus(it, mol, xdens, 'beta')
              call integrate_modulus(it, mol, xdens, 'spindens')
          end if
          call nl
        else
          write(*,*) "Jmod integration skipped."
        end if

        call msg_note('Integrating current')
        call integrate_current(it, mol, xdens)
        if (settings%is_uhf) then
            call integrate_current(it, mol, xdens, 'alpha')
            call integrate_current(it, mol, xdens, 'beta')
            call integrate_current(it, mol, xdens, 'spindens')
        end if
        call nl
        if (settings%acid) then
        ! add here ACID integration !
           call msg_note('Integrating ACID density')
           call integrate_acid(it, mol, xdens)
           call nl
        end if

        call del_integral(it)
    end subroutine

    subroutine program_header
call nl
call msg_out('****************************************************************')
call msg_out('***                                                          ***')
call msg_out('***           GIMIC '// PROJECT_VERSION // &
                       ' (' // GIT_HASH // ')                          ***')
call msg_out('***           Written by Jonas Juselius and co-authors       ***')
call msg_out('***                                                          ***')
call msg_out('***  This software is copyright (c) 2003-2023 by             ***')
call msg_out('***  GIMIC authors.                                          ***')
call msg_out('***                                                          ***')
call msg_out('***  You are free to distribute this software under the      ***')
call msg_out('***  terms of the GNU General Public License                 ***')
call msg_out('****************************************************************')
call nl
    end subroutine

end program

! vim:et:sw=4:ts=4
