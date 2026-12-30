module magnet_module
    use kinds_module
    use globals_module
    use settings_module
    use grid_class
    implicit none

    public get_magnet
    private
contains
    subroutine get_magnet(g, mag)
        type(grid_t) :: g
        real(DP), dimension(:), intent(out) :: mag

        character(2) :: axis
        real(DP), dimension(3) :: i, j, k, v
        real(DP) :: dir
        logical :: ortho

        ortho=.false.
        dir=1.d0
        mag=0.d0
        axis = settings%magnet_axis
        if (settings%finite_field .and. settings%ff_field_known) then
            call get_field_of_file(g, mag)
            return
        end if
        if (trim(axis) /= '') then
            if (axis(1:1) == '-') then
                dir=-1.d0
                axis(1:1)=axis(2:2)
            end if

            call get_basvec(g, i, j, k)
            select case(axis(1:1))
                case('i')
                    mag=i*dir
                case('j')
                    mag=j*dir
                case('k')
                    mag=k*dir
                case('x')
                    mag=(/D1, D0, D0/)*dir
                case('y')
                    mag=(/D0, D1, D0/)*dir
                case('z')
                    mag=(/D0, D0, D1/)*dir
                case('X')
                    ortho=.true.
                    call get_ortho(g, mag)
                    mag=mag*dir
                case default
                    call msg_error('Invalid axis specifier: ' // axis)
                    stop 1
            end select
        else
            mag = settings%magnet
        end if

        if (vcmp(mag, NILL_VECTOR)) then
            call msg_critical('Magnetic field is zero, not wasting more CPU.')
            stop 1
        end if

        ! the currents are linear in B and reported per tesla, so the field
        ! must be a unit vector: magnet=[1,1,0] would otherwise scale every
        ! current by sqrt(2)
        if (abs(norm2(mag) - D1) > 1.d-8) then
            write(str_g, '(a,f10.5,a)') 'Magnetic field vector has length', &
                norm2(mag), ', normalised to unit length'
            call msg_info(str_g)
            mag = mag / norm2(mag)
        end if

        if (.not.ortho) then
            call get_basvec(g, 3, v)
            call check_field(v, mag)
        end if

    end subroutine

    ! xdensff: the field is that of the calculation behind the density. It
    ! cannot be turned or reversed here, so a magnet or magnet_axis in the
    ! input must agree with it
    subroutine get_field_of_file(g, mag)
        type(grid_t) :: g
        real(DP), dimension(:), intent(out) :: mag

        character(2) :: axis
        real(DP), dimension(3) :: i, j, k, want
        real(DP) :: dir
        logical :: given

        mag=settings%ff_field/norm2(settings%ff_field)
        want=settings%magnet
        given=settings%magnet_given
        axis=settings%magnet_axis
        if (trim(axis) /= '') then
            given=.true.
            dir=1.d0
            if (axis(1:1) == '-') then
                dir=-1.d0
                axis(1:1)=axis(2:2)
            end if
            call get_basvec(g, i, j, k)
            select case(axis(1:1))
                case('i')
                    want=i*dir
                case('j')
                    want=j*dir
                case('k')
                    want=k*dir
                case('x')
                    want=(/D1, D0, D0/)*dir
                case('y')
                    want=(/D0, D1, D0/)*dir
                case('z')
                    want=(/D0, D0, D1/)*dir
                case default
                    call msg_error('xdensff: magnet_axis=' // axis // &
                        ' cannot be used; leave magnet and magnet_axis out, &
                        &the field is that of the density file')
                    stop 1
            end select
        end if
        if (given) then
            want=want/norm2(want)
            if (norm2(want-mag) > 1.d-6) then
                write(str_g, '(a,3f10.5)') 'xdensff: the density is for a &
                    &field along', mag
                call msg_error(str_g)
                write(str_g, '(a,3f10.5)') 'but the input asks for a field &
                    &along               ', want
                call msg_error(str_g)
                call msg_error('Leave magnet and magnet_axis out, or make &
                    &them agree (the field is never reversed here).')
                stop 1
            end if
        end if
        write(str_g, '(a,3f10.5)') '   Magnetic field <x,y,z> =', mag
        call msg_out(str_g)
        call msg_out('   (direction of the field of the density file)')
        call get_basvec(g, 3, k)
        if (dot_product(k, mag) > 1.d-12) then
            call msg_info('xdensff: the field has a positive component &
                &along the third basis vector of')
            call msg_info('  the grid. A linear-response run reverses &
                &such a field, this run does not:')
            call msg_info('  the field conventions differ. Compare &
                &integrated currents for the same')
            call msg_info('  field and the same oriented normal.')
        end if
        call nl
    end subroutine

    subroutine check_field(dir,mag)
        real(DP), dimension(3), intent(in) :: dir
        real(DP), dimension(3), intent(inout) :: mag

        real(DP) :: x

        x=dot_product(dir, mag)
        ! a component along the normal that is zero to rounding (1e-14
        ! from an input of sines and cosines) must not decide the sign
        if (x > 1.d-10*sqrt(dot_product(dir, dir)*dot_product(mag, mag))) then
            mag=-mag
            call msg_info('Left handed coordinate system,&
                & reversing magnetic field')
        end if
        if (abs(x)-1.d0 > 1.d-12 .and. abs(x) > 1.d-12) then
            call msg_warn('Magnetic field not orthogonal to grid')
        end if
        write(str_g, '(a,3f10.5)') '   Magnetic field <x,y,z> =', mag
        call msg_out(str_g)
        call nl
    end subroutine

    function is_diamagnetic(g)  result(dia)
        type(grid_t) :: g
        logical :: dia

        real(DP), dimension(3) :: magnet,v
        real(DP) :: x

        call get_magnet(g, magnet)
        call get_basvec(g, 3, v)

        stop 'is_diamagnetic(): not implemented yet'
        dia=.true.
        x=dot_product(v, magnet)
        if (x < 0.d0) then
            dia=.false.
        end if

    end function

end module

! vim:et:sw=4:ts=4
