
module dens_class
    use globals_module
    use settings_module
    use basis_class
    use reorder_class
    use textread_module
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none

    public new_dens, read_dens, set_dens, set_pdens
    public get_dens, get_pdens, del_dens, dens_t
    public read_modens, read_dens4c, read_dens2c, read_densff, read_densff_field

    type dens_t
        type(molecule_t), pointer :: mol
        real(DP), dimension(:,:,:), pointer :: da => null(), db => null()
        logical :: pdens_p=.true.
        integer(I4) :: spin
        ! xdens4c (experimental): s4c(:,:,q,b) for the field component b
        ! holds A^b (q=0) and B^{b,x}, B^{b,y}, B^{b,z} (q=1,2,3) of
        ! doc/four-component-density-format.md; da is then zero
        logical :: four_c=.false.
        real(DP), dimension(:,:,:,:), pointer :: s4c => null()
        ! format version 2: s4c0(:,:,q) holds N (q=0) and S^x, S^y, S^z
        ! (q=1,2,3) of the unperturbed density; with London orbitals
        ! (lambda=1) and restricted magnetic balance (mu=1). The common
        ! gauge origin is used without London orbitals only
        logical :: four_c_v2=.false.
        logical :: london4c=.false., rmb4c=.false.
        real(DP), dimension(3) :: gauge4c=D0
        real(DP), dimension(:,:,:), pointer :: s4c0 => null()
        ! xdens2c (experimental, doc/two-component-density-format.md): the
        ! spin-free matrices are in da as for a closed-shell XDENS file.
        ! s2c(:,:,k,b) = Re dP^k/dB_b and, for London orbitals only,
        ! s2c0(:,:,k) = Im P^k, for the spin components k = x, y, z
        logical :: two_c=.false., london2c=.false.
        real(DP), dimension(:,:,:,:), pointer :: s2c => null()
        real(DP), dimension(:,:,:), pointer :: s2c0 => null()
        ! xdensff (experimental, doc/finite-field-density-format.md): the
        ! density of a calculation in the field ff_field (atomic units).
        ! ffre(:,:,q) and ffim(:,:,q) are the real and the imaginary part
        ! of P^0 (q=0) and, if nff = 4, P^x, P^y, P^z (q=1,2,3). da(:,:,0)
        ! holds Re P^0 as well
        logical :: ff=.false., londonff=.false.
        integer(I4) :: nff=0
        real(DP), dimension(3) :: ff_field=D0, ff_gauge=D0
        real(DP), dimension(:,:,:), pointer :: ffre => null(), ffim => null()
    end type

    private

    ! allowed deviation from the symmetry of the matrices of XDENS_2C,
    ! relative to the largest element of the block (at least 1)
    real(DP), parameter :: SYM_TOL_2C=1.d-6
    ! the same for XDENS_FF. An anti-Hermitian part d of P^0 adds d/2 grad n
    ! to the current, which is then divided by the field strength, so this
    ! is close to the precision of the files and not a current accuracy
    real(DP), parameter :: SYM_TOL_FF=1.d-10

contains
    subroutine new_dens(this, mol, modens_p)
        type(dens_t) :: this
        type(molecule_t), target :: mol
        logical, optional :: modens_p

        integer(I4) :: ncgto

        this%mol=>mol
        ncgto=get_ncgto(mol)

        if (present(modens_p)) then
            if (modens_p) then
                this%pdens_p=.false.
            end if
        end if

        if (settings%is_uhf) then
            this%spin=2
        else
            this%spin=1
        end if

        if (this%pdens_p) then
            allocate(this%da(ncgto,ncgto,0:3))
            if (settings%is_uhf) allocate(this%db(ncgto,ncgto,0:3))
        else
            allocate(this%da(ncgto,ncgto,0:0))
            if (settings%is_uhf) allocate(this%db(ncgto,ncgto,0:0))
        end if

    end subroutine

    ! nucleus: read the densities of that nucleus from a file written by
    ! pyscf2gimic --nuclei: the number of nuclei, their numbers, the density
    ! matrix, then three perturbed densities (m_x, m_y, m_z) per nucleus
    subroutine read_dens(this, xdens_file, nucleus)
        type(dens_t), intent(inout) :: this
        character(*), intent(in) :: xdens_file
        integer(I4), intent(in), optional :: nucleus
        ! the density matrices of one spin
        real(DP), dimension(:,:,:), pointer :: dens

        integer(I4) :: b, ispin, s, nnuc, pos, i
        integer(I4), allocatable :: nuclei(:)
        type(reorder_t) :: order
        real(DP), dimension(:,:), allocatable :: array
        logical :: fast, more
        integer(I4) :: ios
        real(DP) :: extra

        if ( .not.associated(this%da) ) then
            call msg_error('read_dens(): dens not allocated!')
            call exit(1)
        end if
        if ( settings%is_uhf.and..not.associated(this%db) ) then
            call msg_error('read_dens(): beta dens not allocated!')
            call exit(1)
        end if

        open(XDFD, file=xdens_file, status='old', err=42)

        ! XDENS_NUC starts with a header: it is read by the Fortran library
        fast=.false.
        more=.false.
        if (.not.present(nucleus)) then
            call read_dens_fast(this, xdens_file, fast, more)
        end if
        if (.not.fast) then
            ! not one number per line: leave it to the Fortran library
            dens=>this%da
            s=size(this%da(:,1,1))
            allocate(array(s,s))

            if (present(nucleus)) then
                read(XDFD, *, err=43, end=43) nnuc
                if (nnuc < 1) goto 43
                allocate(nuclei(nnuc))
                read(XDFD, *, err=43, end=43) nuclei
                pos=0
                do i=1,nnuc
                    if (nuclei(i) == nucleus) pos=i
                end do
                if (pos == 0) then
                    write(str_g, '(3a,i0,a,*(i0,1x))') 'read_dens(): ', &
                        trim(xdens_file), ' has no densities for nucleus ', &
                        nucleus, '; it has those of ', nuclei
                    call msg_error(str_g)
                    stop 1
                end if
                call read_array(XDFD,s*s,array)
                dens(:,:,0)=array
                do i=1,3*(pos-1)
                    call read_array(XDFD,s*s,array)
                end do
                do b=1,3
                    call read_array(XDFD,s*s,array)
                    dens(:,:,b)=array
                end do
            else
                do ispin=1,this%spin
                    if (ispin == 2) dens=>this%db
                    if (this%pdens_p) then
                        do b=0,3
                            call read_array(XDFD,s*s,array)
                            dens(:,:,b)=array
                        end do
                    else
                        call read_array(XDFD,s*s,array)
                        dens(:,:,0)=array
                    end if
                end do
                if (this%pdens_p) then
                    read(XDFD, *, iostat=ios) extra
                    more=(ios == 0)
                end if
            end if

            deallocate(array)
        end if

        ! a file that is longer than what was read is not the file the
        ! input describes: the results would be wrong without any sign
        if (more) then
            if (settings%is_uhf) then
                call msg_error('read_dens(): ' // trim(xdens_file) // &
                    ' holds more than the alpha and beta densities &
                    &of this basis set.')
            else
                call msg_error('read_dens(): ' // trim(xdens_file) // &
                    ' holds more than the four density matrices of a &
                    &closed-shell molecule.')
                call nl
                call msg_out('If it is an open-shell density (alpha, then &
                    &beta), set openshell=true.')
            end if
            call nl
            call msg_critical('Stopping: the density file does not match &
                &the input.')
            stop 1
        end if

        if (settings%is_uhf) then
            call  msg_info('scaling perturbed densities by 0.d5')
            this%da(:,:,1:3)= this%da(:,:,1:3)/2.d0
            this%db(:,:,1:3)= this%db(:,:,1:3)/2.d0
        end if

        if (is_turbomole) then
            call new_reorder(order, this%mol)
            call msg_info('Reordering densities [TURBOMOLE]')
            call turbo_reorder(order)
            call reorder_dens(order, this)
            call del_reorder(order)
        end if

        close(XDFD)
        return

43      call msg_error('read_dens(): ' // trim(xdens_file) // ' does not &
            &start with the number of nuclei and their numbers')
        stop 1

42      your_results_are_questionable = .true.
        call get_debug_level(b)
        if (debug_level < 10) then
            call msg_critical('Density file not found!')
            stop 1
        end if

        call msg_error('Density file not found, all densities set to 1')
        call nl
        dens=>this%da
        do ispin=1,this%spin
            if (ispin == 2) dens=>this%db
            do b=0,3
                dens(:,:,b)=1.d0
            end do
        end do
    end subroutine

    ! read the densities with all threads; ok=.false. if the file is not in
    ! the usual layout of one number per line
    subroutine read_dens_fast(this, xdens_file, ok, more)
        type(dens_t), intent(inout) :: this
        character(*), intent(in) :: xdens_file
        logical, intent(out) :: ok
        ! more: the file goes on after the last matrix
        logical, intent(out) :: more
        ! the density matrices of one spin
        real(DP), dimension(:,:,:), pointer :: dens

        type(textread_t) :: file
        integer(int64) :: n
        integer(I4) :: ispin, b

        more=.false.
        call textread_open(file, xdens_file, ok)
        if (.not.ok) return
        dens=>this%da
        n=size(dens(:,:,0), kind=int64)
        do ispin=1,this%spin
            if (ispin == 2) dens=>this%db
            do b=0,ubound(dens,3)
                call textread_next(file, n, dens(:,:,b), ok)
                if (.not.ok) exit
            end do
            if (.not.ok) exit
        end do
        if (ok .and. this%pdens_p) more=textread_more(file)
        call textread_close(file)
    end subroutine

    ! Read an XDENS4C file (doc/four-component-density-format.md): the line
    ! 'GIMIC-XDENS4C 1', the number of Cartesian basis functions, then the
    ! twelve n x n matrices A^b, B^{b,x}, B^{b,y}, B^{b,z} for b = x, y, z,
    ! each in column order. Version 2 has two more header lines, lambda mu
    ! (London orbitals, magnetic balance; 0 or 1) and the gauge origin, and
    ! the matrices N, S^x, S^y, S^z before the twelve. The matrices are not
    ! symmetric; with a TURBOMOLE MOL file both indices are reordered as for
    ! XDENS.
    subroutine read_dens4c(this, fname)
        type(dens_t), intent(inout) :: this
        character(*), intent(in) :: fname

        character(64) :: tag
        integer(I4) :: version, n, ncgto, b, q, ios, lambda, mu, nmat, imat
        real(DP) :: extra
        type(reorder_t) :: order

        ncgto=get_ncgto(this%mol)
        open(XDFD, file=fname, status='old', iostat=ios)
        if (ios /= 0) then
            call msg_critical('xdens4c: cannot open ' // trim(fname))
            stop 1
        end if
        ! list-directed input leaves an item unchanged when the line ends
        ! with a slash: start from values that are refused
        tag=''
        version=-1
        n=-1
        read(XDFD, *, iostat=ios) tag, version
        if (ios /= 0 .or. trim(tag) /= 'GIMIC-XDENS4C') then
            call msg_error('xdens4c: ' // trim(fname) // ' does not start &
                &with GIMIC-XDENS4C')
            stop 1
        end if
        if (version /= 1 .and. version /= 2) then
            write(str_g, '(a,i0,a)') 'xdens4c: format version ', version, &
                ' is not supported (only 1 and 2)'
            call msg_error(str_g)
            stop 1
        end if
        read(XDFD, *, iostat=ios) n
        if (ios /= 0 .or. n /= ncgto) then
            write(str_g, '(a,i0,a,i0,a)') 'xdens4c: the file is for ', n, &
                ' basis functions, MOL has ', ncgto, ' Cartesian ones'
            call msg_error(str_g)
            stop 1
        end if

        this%four_c_v2=(version == 2)
        this%london4c=.false.
        this%rmb4c=.false.
        this%gauge4c=D0
        if (this%four_c_v2) then
            lambda=-1
            mu=-1
            this%gauge4c=huge(D1)
            read(XDFD, *, iostat=ios) lambda, mu
            if (ios == 0) read(XDFD, *, iostat=ios) this%gauge4c
            if (ios == 0) then
                if (.not.all_set(this%gauge4c)) ios=1
            end if
            if (ios /= 0 .or. lambda < 0 .or. lambda > 1 .or. &
                mu < 0 .or. mu > 1) then
                call msg_error('xdens4c: the header of ' // trim(fname) // &
                    ' has no valid lambda, mu (0 or 1) and gauge origin')
                stop 1
            end if
            this%london4c=(lambda == 1)
            this%rmb4c=(mu == 1)
        end if

        if (associated(this%s4c)) deallocate(this%s4c)
        if (associated(this%s4c0)) deallocate(this%s4c0)
        allocate(this%s4c(n,n,0:3,3))
        nmat=12
        imat=0
        if (this%four_c_v2) then
            nmat=16
            allocate(this%s4c0(n,n,0:3))
            do q=0,3
                call read_matrix(this%s4c0(:,:,q))
            end do
        end if
        do b=1,3
            do q=0,3
                call read_matrix(this%s4c(:,:,q,b))
            end do
        end do
        ! more numbers mean another basis set or another format version
        read(XDFD, *, iostat=ios) extra
        if (ios == 0) then
            write(str_g, '(a,i0,a)') 'xdens4c: ' // trim(fname) // &
                ' has more data than the ', nmat, ' matrices of its header'
            call msg_error(str_g)
            stop 1
        end if
        close(XDFD)
        this%four_c=.true.
        this%da=D0
        if (associated(this%db)) this%db=D0

        if (is_turbomole) then
            call new_reorder(order, this%mol)
            call msg_info('Reordering densities [TURBOMOLE]')
            call turbo_reorder(order)
            do q=0,3
                if (this%four_c_v2) call reorder_matrix(order, this%s4c0(:,:,q))
                do b=1,3
                    call reorder_matrix(order, this%s4c(:,:,q,b))
                end do
            end do
            call del_reorder(order)
        end if

    contains
        subroutine read_matrix(m)
            real(DP), dimension(:,:), intent(out) :: m

            imat=imat+1
            call read_checked_matrix('xdens4c', fname, imat, nmat, m)
        end subroutine
    end subroutine

    ! Read an XDENS_2C file (doc/two-component-density-format.md): the line
    ! 'GIMIC-XDENS2C 1', the density type '2c_pauli', the number of
    ! Cartesian basis functions, lambda (1: London orbitals, 0: common gauge
    ! origin), the gauge origin, and 32 n x n matrices in column order: for
    ! zero field and the derivatives with respect to B_x, B_y, B_z, the
    ! matrices P^0, P^x, P^y, P^z, each as real part and imaginary part.
    ! Hermiticity and the time-reversal symmetry of a closed shell leave one
    ! part of each: the other one is checked to be zero and dropped.
    subroutine read_dens2c(this, fname)
        type(dens_t), intent(inout) :: this
        character(*), intent(in) :: fname

        character(64) :: tag, dtype
        integer(I4) :: version, n, ncgto, b, k, ios, lambda
        real(DP) :: extra
        real(DP), dimension(3) :: origin
        real(DP), dimension(:,:,:), allocatable :: re, im
        type(reorder_t) :: order

        ncgto=get_ncgto(this%mol)
        open(XDFD, file=fname, status='old', iostat=ios)
        if (ios /= 0) then
            call msg_critical('xdens2c: cannot open ' // trim(fname))
            stop 1
        end if
        tag=''
        version=-1
        read(XDFD, *, iostat=ios) tag, version
        if (ios /= 0 .or. trim(tag) /= 'GIMIC-XDENS2C') then
            call msg_error('xdens2c: ' // trim(fname) // ' does not start &
                &with GIMIC-XDENS2C')
            stop 1
        end if
        if (version /= 1) then
            write(str_g, '(a,i0,a)') 'xdens2c: format version ', version, &
                ' is not supported (only 1)'
            call msg_error(str_g)
            stop 1
        end if
        dtype=''
        read(XDFD, *, iostat=ios) dtype
        if (ios /= 0 .or. trim(dtype) /= '2c_pauli') then
            call msg_error('xdens2c: density type ' // trim(dtype) // &
                ' is not supported (only 2c_pauli)')
            stop 1
        end if
        n=-1
        read(XDFD, *, iostat=ios) n
        if (ios /= 0 .or. n /= ncgto) then
            write(str_g, '(a,i0,a,i0,a)') 'xdens2c: the file is for ', n, &
                ' basis functions, MOL has ', ncgto, ' Cartesian ones'
            call msg_error(str_g)
            stop 1
        end if
        lambda=-1
        origin=huge(D1)
        read(XDFD, *, iostat=ios) lambda
        if (ios == 0) read(XDFD, *, iostat=ios) origin
        if (ios == 0) then
            if (.not.all_set(origin)) ios=1
        end if
        if (ios /= 0 .or. lambda < 0 .or. lambda > 1) then
            call msg_error('xdens2c: the header of ' // trim(fname) // &
                ' has no valid lambda (0 or 1) and gauge origin')
            stop 1
        end if
        this%london2c=(lambda == 1)

        if (associated(this%s2c)) deallocate(this%s2c)
        if (associated(this%s2c0)) deallocate(this%s2c0)
        allocate(this%s2c(n,n,3,3))
        if (this%london2c) allocate(this%s2c0(n,n,3))
        allocate(re(n,n,0:3), im(n,n,0:3))
        do b=0,3
            do k=0,3
                call read_checked_matrix('xdens2c', fname, 8*b+2*k+1, 32, &
                    re(:,:,k))
                call read_checked_matrix('xdens2c', fname, 8*b+2*k+2, 32, &
                    im(:,:,k))
            end do
            call check_symmetry(b, max(D1, maxval(abs(re)), maxval(abs(im))))
            if (b == 0) then
                this%da(:,:,0)=re(:,:,0)
                if (this%london2c) this%s2c0=im(:,:,1:3)
            else
                ! the convention of XDENS for a perturbed density
                this%da(:,:,b)=-D2*im(:,:,0)
                this%s2c(:,:,:,b)=re(:,:,1:3)
            end if
        end do
        deallocate(re, im)
        read(XDFD, *, iostat=ios) extra
        if (ios == 0) then
            call msg_error('xdens2c: ' // trim(fname) // ' has more data &
                &than the 32 matrices of its header')
            stop 1
        end if
        close(XDFD)

        this%two_c=.true.
        ! the orbital current is that of the code for XDENS
        settings%use_giao=this%london2c
        settings%gauge_origin=D0
        if (.not.this%london2c) settings%gauge_origin=origin

        if (is_turbomole) then
            call new_reorder(order, this%mol)
            call msg_info('Reordering densities [TURBOMOLE]')
            call turbo_reorder(order)
            do b=0,3
                call reorder_matrix(order, this%da(:,:,b))
                do k=1,3
                    if (b > 0) call reorder_matrix(order, this%s2c(:,:,k,b))
                    if (b == 0 .and. this%london2c) then
                        call reorder_matrix(order, this%s2c0(:,:,k))
                    end if
                end do
            end do
            call del_reorder(order)
        end if

    contains
        ! P^0 and P^k are Hermitian. Time reversal makes P^0 real and P^k
        ! imaginary at zero field, and the other way round to first order
        subroutine check_symmetry(b, scal)
            integer(I4), intent(in) :: b
            real(DP), intent(in) :: scal

            integer(I4) :: k
            real(DP) :: herm, zero

            herm=D0
            zero=D0
            do k=0,3
                herm=max(herm, maxval(abs(re(:,:,k)-transpose(re(:,:,k)))), &
                    maxval(abs(im(:,:,k)+transpose(im(:,:,k)))))
                if ((b == 0) .eqv. (k == 0)) then
                    zero=max(zero, maxval(abs(im(:,:,k))))
                else
                    zero=max(zero, maxval(abs(re(:,:,k))))
                end if
            end do
            if (herm > SYM_TOL_2C*scal) then
                write(str_g, '(a,i0,a,es9.2)') 'xdens2c: the matrices of &
                    &block ', b, ' (0: no field) are not Hermitian: ', herm
                call msg_error(str_g)
                stop 1
            end if
            if (zero > SYM_TOL_2C*scal) then
                write(str_g, '(a,i0,a,es9.2)') 'xdens2c: block ', b, &
                    ' (0: no field) lacks the time-reversal symmetry of a &
                    &closed shell: ', zero
                call msg_error(str_g)
                stop 1
            end if
        end subroutine
    end subroutine

    ! xdensff in a dry run: the density is not read, but the direction of
    ! the field is that of the file. Reads and checks the header as a
    ! full run does (ncgto: the Cartesian basis functions of MOL).
    subroutine read_densff_field(fname, ncgto)
        character(*), intent(in) :: fname
        integer(I4), intent(in) :: ncgto

        integer(I4) :: lambda, nmat
        real(DP), dimension(3) :: origin, field

        call read_densff_header(fname, ncgto, lambda, origin, field, nmat)
        close(XDFD)
        settings%ff_field=field
        settings%ff_field_known=.true.
    end subroutine

    ! Open an XDENS_FF file and read its header, for a full run and a dry
    ! run alike. Every record must be complete; the unit XDFD is left open
    ! at the first matrix.
    subroutine read_densff_header(fname, ncgto, lambda, origin, field, nmat)
        character(*), intent(in) :: fname
        integer(I4), intent(in) :: ncgto
        integer(I4), intent(out) :: lambda, nmat
        real(DP), dimension(3), intent(out) :: origin, field

        character(64) :: tag
        integer(I4) :: version, n, ios

        open(XDFD, file=fname, status='old', iostat=ios)
        if (ios /= 0) then
            call msg_critical('xdensff: cannot open ' // trim(fname))
            stop 1
        end if
        tag=''
        version=-1
        read(XDFD, *, iostat=ios) tag, version
        if (ios /= 0 .or. trim(tag) /= 'GIMIC-XDENSFF') then
            call msg_error('xdensff: ' // trim(fname) // ' does not start &
                &with GIMIC-XDENSFF')
            stop 1
        end if
        if (version /= 1) then
            write(str_g, '(a,i0,a)') 'xdensff: format version ', version, &
                ' is not supported (only 1)'
            call msg_error(str_g)
            stop 1
        end if
        n=-1
        read(XDFD, *, iostat=ios) n
        if (ios /= 0 .or. n /= ncgto) then
            write(str_g, '(a,i0,a,i0,a)') 'xdensff: the file is for ', n, &
                ' basis functions, MOL has ', ncgto, ' Cartesian ones'
            call msg_error(str_g)
            stop 1
        end if
        ! a record that ends early (a slash, or too few numbers) must not
        ! leave a value that passes
        lambda=-1
        origin=huge(D1)
        field=huge(D1)
        nmat=-1
        read(XDFD, *, iostat=ios) lambda
        if (ios == 0) read(XDFD, *, iostat=ios) origin
        if (ios == 0) read(XDFD, *, iostat=ios) field
        if (ios == 0) read(XDFD, *, iostat=ios) nmat
        if (ios == 0) then
            if (.not.all_set(origin) .or. .not.all_set(field)) ios=1
        end if
        if (ios /= 0 .or. lambda < 0 .or. lambda > 1) then
            call msg_error('xdensff: the header of ' // trim(fname) // &
                ' has no valid lambda (0 or 1), gauge origin, field and &
                &number of matrices')
            stop 1
        end if
        if (nmat /= 1 .and. nmat /= 4) then
            write(str_g, '(a,i0,a)') 'xdensff: ', nmat, ' matrices in the &
                &header, must be 1 (P^0) or 4 (P^0, P^x, P^y, P^z)'
            call msg_error(str_g)
            stop 1
        end if
        if (.not.sum(field**2) > D0) then
            call msg_error('xdensff: the field of ' // trim(fname) // &
                ' is zero')
            stop 1
        end if
        if (nmat == 1 .and. settings%xdensff_current == 'spin') then
            call msg_error('xdensff_current=spin, but ' // trim(fname) // &
                ' has no spin matrices')
            stop 1
        end if
    end subroutine

    ! Read an XDENS_FF file (doc/finite-field-density-format.md): the line
    ! 'GIMIC-XDENSFF 1', the number of Cartesian basis functions, lambda
    ! (1: London orbitals, 0: common gauge origin), the gauge origin, the
    ! field in atomic units, the number of matrices (1: P^0, 4: P^0, P^x,
    ! P^y, P^z) and each matrix as real part and imaginary part, n x n in
    ! column order. The matrices are Hermitian; nothing else is assumed.
    subroutine read_densff(this, fname)
        type(dens_t), intent(inout) :: this
        character(*), intent(in) :: fname

        integer(I4) :: n, k, ios, lambda, nmat
        real(DP) :: extra, herm, scal
        real(DP), dimension(3) :: origin, field
        type(reorder_t) :: order

        n=get_ncgto(this%mol)
        call read_densff_header(fname, n, lambda, origin, field, nmat)
        this%londonff=(lambda == 1)
        this%ff_field=field
        this%ff_gauge=origin
        this%nff=nmat

        if (associated(this%ffre)) deallocate(this%ffre)
        if (associated(this%ffim)) deallocate(this%ffim)
        allocate(this%ffre(n,n,0:nmat-1), this%ffim(n,n,0:nmat-1))
        do k=0,nmat-1
            call read_checked_matrix('xdensff', fname, 2*k+1, 2*nmat, &
                this%ffre(:,:,k))
            call read_checked_matrix('xdensff', fname, 2*k+2, 2*nmat, &
                this%ffim(:,:,k))
        end do
        read(XDFD, *, iostat=ios) extra
        if (ios == 0) then
            write(str_g, '(a,i0,a)') 'xdensff: ' // trim(fname) // &
                ' has more data than the ', 2*nmat, ' matrices of its header'
            call msg_error(str_g)
            stop 1
        end if
        close(XDFD)

        scal=max(D1, maxval(abs(this%ffre)), maxval(abs(this%ffim)))
        do k=0,nmat-1
            herm=max(maxval(abs(this%ffre(:,:,k)-transpose(this%ffre(:,:,k)))), &
                maxval(abs(this%ffim(:,:,k)+transpose(this%ffim(:,:,k)))))
            if (herm > SYM_TOL_FF*scal) then
                write(str_g, '(a,i0,a,es9.2)') 'xdensff: matrix ', k+1, &
                    ' (real and imaginary part) is not Hermitian: ', herm
                call msg_error(str_g)
                stop 1
            end if
        end do

        this%da=D0
        this%da(:,:,0)=this%ffre(:,:,0)
        this%ff=.true.
        settings%use_giao=.false.
        settings%gauge_origin=origin
        settings%ff_field=field
        settings%ff_field_known=.true.

        if (is_turbomole) then
            call new_reorder(order, this%mol)
            call msg_info('Reordering densities [TURBOMOLE]')
            call turbo_reorder(order)
            call reorder_matrix(order, this%da(:,:,0))
            do k=0,nmat-1
                call reorder_matrix(order, this%ffre(:,:,k))
                call reorder_matrix(order, this%ffim(:,:,k))
            end do
            call del_reorder(order)
        end if
    end subroutine

    ! the next matrix of an XDENS4C, XDENS_2C or XDENS_FF file, number imat
    ! of nmat
    subroutine read_checked_matrix(what, fname, imat, nmat, m)
        character(*), intent(in) :: what, fname
        integer(I4), intent(in) :: imat, nmat
        real(DP), dimension(:,:), intent(out) :: m

        integer(I4) :: ios

        ! an element that the read leaves out (a slash in the file)
        ! must not pass
        m=huge(D1)
        read(XDFD, *, iostat=ios) m
        if (ios == 0) then
            if (.not.all_set(reshape(m, [size(m)]))) then
                write(str_g, '(a,i0,a,i0)') what // ': ' // trim(fname) // &
                    ' has missing or non-finite numbers in matrix ', &
                    imat, ' of ', nmat
                call msg_error(str_g)
                stop 1
            end if
        end if
        if (ios /= 0) then
            write(str_g, '(a,i0,a,i0,a,i0,a)') what // ': ' // &
                trim(fname) // ' ends or is unreadable in matrix ', &
                imat, ' of ', nmat, ' (', ios, ')'
            call msg_error(str_g)
            stop 1
        end if
    end subroutine

    ! finite, and not the value that marks an element as not read. A
    ! NaN is never compared: that would trap in a debug build
    function all_set(x) result(ok)
        real(DP), dimension(:), intent(in) :: x
        logical :: ok

        ok=all(ieee_is_finite(x))
        if (ok) ok=all(abs(x) < huge(D1))
    end function

    subroutine reorder_matrix(order, m)
        type(reorder_t) :: order
        real(DP), dimension(:,:), intent(inout) :: m

        integer(I4) :: i

        call reorder_cols(order, m)
        do i=1,size(m,2)
            call reorder_vec(order, m(:,i))
        end do
    end subroutine

    subroutine read_array(iunit,n,array)
      integer iunit, n, i, ios
      double precision array(n)
      do i = 1, n
        read (iunit,*,iostat=ios) array(i)
        if (ios /= 0) then
            call msg_error('The density file ends too early or holds &
                &something that is not a number.')
            call nl
            if (settings%is_uhf) then
                call msg_out('openshell=true needs the alpha and then the &
                    &beta densities; is this a closed-shell density?')
            else
                call msg_out('Is the MOL file the basis set of this &
                    &density?')
            end if
            call nl
            stop 1
        end if
      enddo
    end subroutine

    subroutine del_dens(this)
        type(dens_t) :: this

        if (associated(this%da)) then
            deallocate(this%da)
        else
            call msg_warn('del_dens(): not allocated!')
        end if

        if (settings%is_uhf.and.associated(this%db)) then
            deallocate(this%db)
        end if
        if (associated(this%s4c)) deallocate(this%s4c)
        if (associated(this%s4c0)) deallocate(this%s4c0)
        this%four_c=.false.
        if (associated(this%s2c)) deallocate(this%s2c)
        if (associated(this%s2c0)) deallocate(this%s2c0)
        this%two_c=.false.
        if (associated(this%ffre)) deallocate(this%ffre)
        if (associated(this%ffim)) deallocate(this%ffim)
        this%ff=.false.

    end subroutine

    subroutine get_dens(this,a, spin)
        type(dens_t) :: this
        real(DP), dimension(:,:), pointer :: a
        integer(I4), optional :: spin

        if (present(spin)) then
            if (spin == spin_b) then
                a=>this%db(:,:,0)
            else
                a=>this%da(:,:,0)
            end if
        else
            a=>this%da(:,:,0)
        end if
    end subroutine

    subroutine set_dens(this,a,spin)
        type(dens_t) :: this
        real(DP), dimension(:,:) :: a
        integer(I4), optional :: spin
        ! the density matrices of one spin
        real(DP), dimension(:,:,:), pointer :: dens

        dens=>this%da
        if (present(spin)) then
            if (spin == spin_b) dens=>this%db
        end if
        dens(:,:,0)=a
    end subroutine

    subroutine  get_pdens(this,b,a,spin)
        type(dens_t) :: this
        integer(I4), intent(in) :: b
        real(DP), dimension(:,:), pointer :: a
        integer(I4), optional :: spin

        if (present(spin)) then
            if (spin == spin_b) then
                a=>this%db(:,:,b)
            else
                a=>this%da(:,:,b)
            end if
        else
            a=>this%da(:,:,b)
        end if
    end subroutine

    subroutine  set_pdens(this,b,a,spin)
        type(dens_t) :: this
        integer(I4), intent(in) :: b
        real(DP), dimension(:,:) :: a
        integer(I4), optional :: spin
        ! the density matrices of one spin
        real(DP), dimension(:,:,:), pointer :: dens

        dens=>this%da
        if (present(spin)) then
            if (spin == spin_b) dens=>this%db
        end if
        dens(:,:,b)=a
    end subroutine

    subroutine reorder_dens(order, this)
        type(reorder_t) :: order
        type(dens_t) :: this
        ! the density matrices of one spin
        real(DP), dimension(:,:,:), pointer :: dens

        integer(I4) :: i,b,p,ncgto,  ispin

        ncgto=get_ncgto(this%mol)
        p=0
        if (this%pdens_p) then
            p=3
        end if

        dens=>this%da
        do ispin=1,this%spin
            if (ispin == 2) dens=>this%db
            do b=0,p
                call reorder_cols(order, dens(:,:,b))
            end do
            do i=1,ncgto
                do b=0,p
                    call reorder_vec(order, dens(:,i,b))
                end do
            end do
        end do
    end subroutine

    subroutine moco(this, mos, morange, spin)
        type(dens_t) :: this
        real(DP), dimension(:,:) :: mos
        integer(I4), dimension(2), optional :: morange
        integer(I4), optional :: spin
        ! the density matrices of one spin
        real(DP), dimension(:,:,:), pointer :: dens

        integer(I4), dimension(2) :: moran
        integer(I4) :: ncgto, i, a, b

        dens=>this%da
        if (present(spin)) then
            if (spin == spin_b) then
                if (.not.settings%is_uhf) then
                    call msg_error('gimic: moco(): &
                    &invalid spin for closed shell')
                    stop 1
                end if
                dens=>this%db
            end if
        end if
        ncgto=get_ncgto(this%mol)
        moran=0
        if (present(morange)) then
            moran = morange
        end if

        if (moran(1) < 1 .or. moran(2) < 1) then
            call msg_error('Invalid MO range!')
            call exit(1)
        end if
        if (moran(1) > moran(2) ) then
            call msg_error('Invalid MO range!')
            call exit(1)
        end if

        call nl
        call msg_note('Constructing closed shell AO density matrix')
        write(str_g, '(a,i4,a,i4)') 'Occupancy is', moran(1), ' -', moran(2)
        call msg_note(str_g)
        call nl
        do a=1,ncgto
            do b=1,ncgto
                do i=moran(1),moran(2)
                    dens(a,b,0)=dens(a,b,0)+mos(a,i)*mos(b,i)
                end do
            end do
        end do
        dens(:,:,0)=dens(:,:,0)*2.d0
    end subroutine

    subroutine read_modens(this, dens_file, mofile, morange)
        type(dens_t) :: this
        character(*), intent(in) :: dens_file
        character(*), intent(in) :: mofile
        integer(I4), dimension(2), optional :: morange
        ! the density matrices of one spin
        real(DP), dimension(:,:,:), pointer :: dens

        integer(4) :: n, i
        real(DP), dimension(:,:), allocatable :: mos
        type(reorder_t) :: order

        if (.not.is_turbomole) then
            call read_dens(this, dens_file)
            return
        end if

        dens=>this%da
        dens(:,:,0)=D0
        if (trim(mofile) == '') then
            call read_dens(this, dens_file)
        end if
        open(XDFD, file=trim(mofile), status='old', err=42)
        read(XDFD, *)
        read(XDFD, *)
        read(XDFD, *)

        n=get_ncgto(this%mol)
        allocate(mos(n,n))

        print *, 'DEBUG in read routine'
        print *, 'ncgto --> n', n
        ! read every second line from mos file !
        ! assume closed shell case and double occupation
        ! for each MO ???
        do i=1,n
            read(XDFD, *)
            !read(XDFD, '(4f20.2)') mos(:,i)
            read(XDFD, '(4d20.14)') mos(1:4,i)
            print *, i
            print *, mos(1:4,i)
        end do
        close(XDFD)

        ! attention the default morange is 0 0
        if (present(morange)) then
            call moco(this, mos, morange)
        else
            call moco(this, mos)
        end if

        call new_reorder(order, this%mol)
        call msg_info('Reordering densities [TURBOMOLE]')
        call turbo_reorder(order)
        call reorder_dens(order, this)
        call del_reorder(order)

        deallocate(mos)
        return

42      your_results_are_questionable = .true.
        if (debug_level < 10) then
            call msg_critical('MO file not found!')
            stop 1
        end if
        call msg_error('MO file not found, densitiy set to 1.d0')
        dens(:,:,0)=1.d0
    end subroutine
end module

! vim:et:sw=4:ts=4
