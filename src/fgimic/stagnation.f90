!
! Stagnation graph of the current density (calc=stagnation).
!
! With b the unit vector of the magnetic field and e1, e2 two unit vectors
! perpendicular to it, the lines traced here are those on which the current
! density has no component perpendicular to the field,
!
!   J.e1 = 0,  J.e2 = 0.
!
! Two equations in three dimensions define lines. On these lines the current
! is parallel to the field (the pseudo-stagnation graph of Monaco and Zanasi).
! The stagnation graph proper, J = 0, is the part of them on which the
! component along the field, J_par = J.b, vanishes as well: whole lines where
! symmetry forces it (in a mirror plane that contains the field the current is
! normal to the plane), isolated points elsewhere. J_par is reported along
! every line and its zeros are searched and classified.
!
! Method:
!
! 1. Seeds. In a set of planes normal to the field, and in three planes that
!    contain the field, the perpendicular current is evaluated on a grid. A
!    cell in which both components change sign starts a Newton search within
!    the plane. The planes that contain the field are needed for lines that
!    run across the field, which a plane normal to it may never cross.
! 2. Tracing. From each seed the line is followed in both directions by a
!    predictor step along the tangent, t ~ grad(J.e1) x grad(J.e2), and a
!    Newton corrector in the plane normal to the tangent. The Jacobian comes
!    from central differences of the analytic current. A line ends where it
!    leaves the region, closes, or runs into a line that is already known.
! 3. Classification. A point of a line is a vortex or a saddle point of the
!    current in the plane normal to the field (sign of the determinant of the
!    2x2 Jacobian there); a vortex is diatropic if its curl is along the
!    field. Where a line runs across the field that plane contains the line
!    and the type is undefined.
! 4. Check. In every plane normal to the field, the number of vortices minus
!    the number of saddle points must equal the winding number of the
!    perpendicular current on the boundary circle (Poincare-Hopf). The zeros
!    are counted from the crossings of the traced lines with the plane, so a
!    mismatch means that lines are missing.
!
! Lengths are in bohr and current densities in the unit of the output
! (nA/T per bohr^2 for a uniform field).
!
module stagnation_module
    use globals_module
    use settings_module
    use basis_class
    use dens_class
    use jtensor_class
    use getkw_class
    use teletype_module
    use vortex_module, only: field_direction
    !$ use omp_lib
    implicit none

    public stagnation_graph
    ! also used by the critical points of the Lorentz force density
    public solve3, eigenvalues3, write_cml
    private

    integer(I4), parameter :: KIND_PARA = 0, KIND_DIA = 1, KIND_SADDLE = 2, &
        KIND_UNDEF = 3
    integer(I4), parameter :: END_LEFT = 1, END_CLOSED = 2, END_JOINED = 3, &
        END_FAILED = 4, END_LONG = 5
    ! step of the central differences (bohr)
    real(DP), parameter :: FD_STEP = 1.d-3
    ! Newton: convergence of the perpendicular current
    real(DP), parameter :: CONV = 1.d-10
    integer(I4), parameter :: MAX_ITER = 20
    ! tracing: first, smallest and largest step (bohr), most steps one way
    real(DP), parameter :: DS0 = 0.05d0, DS_MIN = 0.003d0, DS_MAX = 0.08d0
    integer(I4), parameter :: MAX_STEPS = 4000
    ! a line this close to a known line that runs the same way has joined it
    real(DP), parameter :: NEAR = 0.03d0
    ! spacing of the stored points of the known lines, cells of their index
    real(DP), parameter :: DENSE = 0.01d0, CELL = 0.1d0
    ! two zeros closer than this are the same
    real(DP), parameter :: SAME = 1.d-3
    ! a line with |t.b| below this runs across the field
    real(DP), parameter :: ACROSS = 0.1d0
    ! A line is a true stagnation line if |J_par| stays below this times the
    ! mean norm of the Jacobian along it (times 1 bohr): the current a
    ! displacement of 0.001 bohr would give. In a mirror plane that contains
    ! the field J_par vanishes exactly, but only as far as the density has
    ! the symmetry (a DFT quadrature grid does not have it exactly).
    real(DP), parameter :: TRUE_LINE = 1.d-3
    ! separatrix surfaces: distance of the streamlines along the saddle line,
    ! of their first point from the line, their step, the current density
    ! below which a streamline ends, and the distance between neighbouring
    ! streamlines beyond which the surface is not closed between them
    real(DP), parameter :: SEP_SPACING = 0.15d0, SEP_START = 0.002d0
    ! a saddle: -det > SEP_SADDLE times the squared norm of the Jacobian
    real(DP), parameter :: SEP_SADDLE = 1.d-2
    real(DP), parameter :: SEP_STEP = 0.05d0, SEP_JMIN = 1.d-6
    real(DP), parameter :: SEP_GAP = 0.6d0, SEP_SPLIT = 0.3d0
    ! streamlines are added between diverging neighbours until a saddle
    ! part has this many times the streamlines it started with
    integer(I4), parameter :: SEP_GROW = 6
    ! steps of the streamlines between two rows of points of the surface
    integer(I4), parameter :: SEP_SUB = 2
    ! rank and signature of a zero: eigenvalues of the Jacobian smaller than
    ! this times the largest count as zero
    real(DP), parameter :: RANK_TOL = 1.d-4
    ! points on the boundary circle for the winding number
    integer(I4), parameter :: NCIRCLE = 1440

    type point_t
        real(DP), dimension(3) :: r, f, t
        real(DP), dimension(3,3) :: g
        real(DP) :: rho
    end type

    type zero_t
        real(DP), dimension(3) :: r
        real(DP), dimension(3) :: wr, wi
        real(DP) :: div
        integer(I4) :: rank, signature
        ! for glyphs: the direction of the eigenvector that stands alone (see
        ! add_zero), whether the current leaves (1) or arrives (-1) along it,
        ! and whether the other two eigenvalues are a complex pair
        real(DP), dimension(3) :: axis = 0.d0
        integer(I4) :: flow = 0, focus = 0
    end type

    type line_t
        integer(I4) :: n = 0
        type(point_t), dimension(:), allocatable :: p
        integer(I4), dimension(:), allocatable :: kind
        integer(I4), dimension(2) :: ends
        logical :: vertical = .false., true_line = .false., closed = .false.
        integer(I4) :: nzero = 0
        type(zero_t), dimension(:), allocatable :: zero
        ! current strength: 0 none, 1 through the closed line, 2 through the
        ! surface from an open line outwards; net, positive and negative
        ! part, the same on the opposite side of an open line, the normal of
        ! a loop or the direction of the surface of an open line
        integer(I4) :: strength = 0
        real(DP), dimension(3) :: flux = 0.d0, flux_opposite = 0.d0
        real(DP), dimension(3) :: fdir = 0.d0
    end type

    type plane_t
        real(DP) :: z, winding, step, expected
        integer(I4) :: vortices, saddles, grid_vortices, grid_saddles
        integer(I4) :: in_tail, tail_index, new_lines
        logical :: grid_ok, ok
    end type

    type stag_t
        real(DP), dimension(3) :: centre
        ! rows: e1, e2, b (right-handed)
        real(DP), dimension(3,3) :: e
        real(DP) :: radius, zmax, step, rho_min, rho_trace, unit
        real(DP), dimension(:), allocatable :: planes
        logical :: vertical, strengths, has_direction
        real(DP), dimension(3) :: direction
        integer(I8) :: neval = 0
        ! the lines found so far
        integer(I4) :: nlines = 0
        type(line_t), dimension(:), allocatable :: lines
        ! their points at a spacing of DENSE with the direction of the line,
        ! in linked lists per cell
        integer(I4) :: ndense = 0
        real(DP), dimension(:,:), allocatable :: dr, dt
        integer(I4), dimension(:), allocatable :: dnext
        integer(I4), dimension(:,:,:), allocatable :: dhead
        integer(I4), dimension(3) :: ncell
        ! tensor evaluators for the small batches of the tracing, one per
        ! OpenMP thread (index: thread number)
        type(jtensor_t), dimension(:), allocatable :: jt
        ! wall time of the stages
        real(DP), dimension(7) :: seconds = 0.d0
        ! streamlines around the vortex lines: wanted, distance of their
        ! seeds from the line and along it, their length; how many
        logical :: streamlines = .false.
        real(DP) :: sl_radius = 0.3d0, sl_spacing = 1.d0, sl_length = 12.d0
        integer(I4) :: nstream = 0
        ! domains: wanted, grid spacing, length within which a streamline
        ! has to close; grid points inside the region, with a closed
        ! streamline, and with a line through it
        logical :: domains = .false.
        real(DP) :: dom_spacing = 0.5d0, dom_length = 40.d0
        integer(I4), dimension(3) :: ndomain = 0
        ! separatrix surfaces: wanted, length of their streamlines, and per
        ! saddle part of a line: line, first and last point, streamlines,
        ! triangles; mean and largest |J.n|/|J| on the triangles
        logical :: separatrices = .false.
        real(DP) :: sep_length = 4.d0
        integer(I4) :: nsep = 0
        integer(I4), dimension(:,:), allocatable :: sep
        real(DP), dimension(2) :: sep_quality = 0.d0
    end type

    ! a seed traced both ways, before it is stored as a line
    type traced_t
        type(point_t), dimension(:), allocatable :: fw, bw
        integer(I4) :: nf = 0, nb = 0, e0 = 0, e1 = 0
    end type

contains

    subroutine stagnation_graph(input, mol, xdens)
        type(getkw_t) :: input
        type(molecule_t) :: mol
        type(dens_t) :: xdens

        type(stag_t) :: sg
        type(plane_t), dimension(:), allocatable :: planes
        integer(I4) :: i, l, nt
        integer(I8) :: c0, c1, rate

        call msg_out('Tracing the stagnation graph')
        call msg_out('*****************************************')
        call setup(sg, input, mol)
        if (settings%dryrun) return
        nt=1
        !$ nt=omp_get_max_threads()
        allocate(sg%jt(0:nt-1))
        do i=0,nt-1
            call new_jtensor(sg%jt(i), mol, xdens)
        end do
        call system_clock(c0, rate)

        allocate(planes(size(sg%planes)))
        allocate(sg%lines(64))
        do i=1,size(sg%planes)
            call seed_plane(sg, mol, xdens, sg%planes(i), planes(i))
        end do
        if (sg%vertical) then
            call seed_vertical(sg, mol, xdens, 0.31d0, 0.13d0)
            call seed_vertical(sg, mol, xdens, 1.37d0, -0.21d0)
            call seed_vertical(sg, mol, xdens, 2.43d0, 0.17d0)
        end if
        call nl
        call system_clock(c1)
        sg%seconds(1)=real(c1-c0,DP)/real(rate,DP)
        c0=c1
        ! the lines are independent of each other from here on
        !$omp parallel do default(shared) private(l) schedule(dynamic)
        do l=1,sg%nlines
            call analyse_line(sg, sg%lines(l))
            call true_zeros(sg, mol, xdens, sg%lines(l))
        end do
        !$omp end parallel do
        call system_clock(c1)
        sg%seconds(2)=real(c1-c0,DP)/real(rate,DP)
        c0=c1
        if (sg%strengths) then
            do l=1,sg%nlines
                call line_strength(sg, mol, xdens, sg%lines(l))
            end do
        end if
        call system_clock(c1)
        sg%seconds(3)=real(c1-c0,DP)/real(rate,DP)
        c0=c1
        !$omp parallel do default(shared) private(i) schedule(dynamic)
        do i=1,size(planes)
            call census(sg, mol, xdens, planes(i))
        end do
        !$omp end parallel do
        call system_clock(c1)
        sg%seconds(4)=real(c1-c0,DP)/real(rate,DP)
        c0=c1
        if (sg%separatrices) then
            call separatrix_surfaces(sg, mol, xdens, 'separatrix.vtp')
            call system_clock(c1)
            sg%seconds(5)=real(c1-c0,DP)/real(rate,DP)
            c0=c1
        end if
        if (sg%streamlines) then
            call vortex_streamlines(sg, mol, xdens, 'streamlines.vtp')
            call system_clock(c1)
            sg%seconds(6)=real(c1-c0,DP)/real(rate,DP)
            c0=c1
        end if
        if (sg%domains) then
            call vortex_domains(sg, mol, xdens, 'domains.vti')
            call system_clock(c1)
            sg%seconds(7)=real(c1-c0,DP)/real(rate,DP)
        end if
        call report(sg, planes)
        call write_lines_vtp(sg, 'stagnation.vtp')
        call write_points_vtp(sg, 'stagnation_points.vtp')
        call write_cml(mol, 'mol-bohr.cml')
        do i=0,nt-1
            call del_jtensor(sg%jt(i))
        end do
        deallocate(sg%jt)
        deallocate(planes)
    end subroutine

    ! region, planes and thresholds
    subroutine setup(sg, input, mol)
        type(stag_t) :: sg
        type(getkw_t) :: input
        type(molecule_t) :: mol

        integer(I4), dimension(:), pointer :: iptr
        real(DP), dimension(:), pointer :: dptr
        type(atom_t), pointer :: atom
        real(DP), dimension(3) :: coord, b, t
        character(2) :: symbol
        integer(I4) :: i, n

        if (keyword_is_set(input, 'Stagnation.centre')) then
            nullify(iptr)
            call getkw_ptr(input, 'Stagnation.centre', iptr)
            sg%centre=0.d0
            do i=1,size(iptr)
                if (iptr(i) < 1 .or. iptr(i) > get_natoms(mol)) then
                    call msg_error('Stagnation.centre: atom index out of range')
                    stop 1
                end if
                call get_atom(mol, iptr(i), atom)
                call get_coord(atom, coord)
                sg%centre=sg%centre+coord
            end do
            sg%centre=sg%centre/real(size(iptr),DP)
        else if (keyword_is_set(input, 'Stagnation.centre_coord')) then
            call getkw(input, 'Stagnation.centre_coord', sg%centre)
        else
            ! the centroid of the atoms other than hydrogen
            sg%centre=0.d0
            n=0
            do i=1,get_natoms(mol)
                call get_atom(mol, i, atom)
                call get_symbol(atom, symbol)
                if (trim(adjustl(symbol)) == 'H' .or. &
                    trim(adjustl(symbol)) == 'h') cycle
                call get_coord(atom, coord)
                sg%centre=sg%centre+coord
                n=n+1
            end do
            if (n == 0) then
                do i=1,get_natoms(mol)
                    call get_atom(mol, i, atom)
                    call get_coord(atom, coord)
                    sg%centre=sg%centre+coord
                    n=n+1
                end do
            end if
            sg%centre=sg%centre/real(n,DP)
        end if

        call field_direction('calc=stagnation', b)
        t=0.d0
        t(minloc(abs(b), 1))=1.d0
        sg%e(1,:)=cross(b, t)
        sg%e(1,:)=sg%e(1,:)/norm(sg%e(1,:))
        sg%e(2,:)=cross(b, sg%e(1,:))
        sg%e(3,:)=b

        sg%radius=-1.d0
        sg%zmax=6.d0
        sg%step=0.1d0
        sg%rho_min=1.d-4
        sg%rho_trace=1.d-6
        sg%vertical=.true.
        call getkw(input, 'Stagnation.radius', sg%radius)
        call getkw(input, 'Stagnation.height', sg%zmax)
        call getkw(input, 'Stagnation.step', sg%step)
        call getkw(input, 'Stagnation.rho_min', sg%rho_min)
        call getkw(input, 'Stagnation.across_field', sg%vertical)
        sg%strengths=.true.
        call getkw(input, 'Stagnation.strengths', sg%strengths)
        call getkw(input, 'Stagnation.separatrices', sg%separatrices)
        call getkw(input, 'Stagnation.separatrix_length', sg%sep_length)
        if (sg%sep_length <= 0.d0) then
            call msg_error('Stagnation.separatrix_length must be positive')
            stop 1
        end if
        call getkw(input, 'Stagnation.streamlines', sg%streamlines)
        call getkw(input, 'Stagnation.streamline_radius', sg%sl_radius)
        call getkw(input, 'Stagnation.streamline_spacing', sg%sl_spacing)
        call getkw(input, 'Stagnation.streamline_length', sg%sl_length)
        call getkw(input, 'Stagnation.domains', sg%domains)
        call getkw(input, 'Stagnation.domain_spacing', sg%dom_spacing)
        call getkw(input, 'Stagnation.domain_length', sg%dom_length)
        if (min(sg%sl_radius, sg%sl_spacing, sg%sl_length, sg%dom_spacing, &
            sg%dom_length) <= 0.d0) then
            call msg_error('Stagnation: the streamline and domain lengths &
                &must be positive')
            stop 1
        end if
        sg%has_direction=keyword_is_set(input, 'Stagnation.direction')
        if (sg%has_direction) then
            call getkw(input, 'Stagnation.direction', sg%direction)
            ! the part normal to the field
            sg%direction=sg%direction-dot_product(sg%direction, b)*b
            if (norm(sg%direction) < 1.d-6) then
                call msg_error('Stagnation.direction must not be along the field')
                stop 1
            end if
            sg%direction=sg%direction/norm(sg%direction)
        end if
        if (sg%radius <= 0.d0) then
            ! all atoms, and 3.5 bohr around them
            do i=1,get_natoms(mol)
                call get_atom(mol, i, atom)
                call get_coord(atom, coord)
                sg%radius=max(sg%radius, norm(coord-sg%centre))
            end do
            sg%radius=sg%radius+3.5d0
        end if
        if (sg%zmax <= 0.d0 .or. sg%step <= 0.d0 .or. sg%rho_min <= 0.d0) then
            call msg_error('Stagnation: height, step and rho_min must be positive')
            stop 1
        end if
        sg%rho_trace=min(sg%rho_trace, sg%rho_min)

        if (keyword_is_set(input, 'Stagnation.planes')) then
            nullify(dptr)
            call getkw_ptr(input, 'Stagnation.planes', dptr)
            allocate(sg%planes(size(dptr)))
            sg%planes=dptr
        else
            allocate(sg%planes(9))
            sg%planes=(/0.d0, 0.75d0, -0.75d0, 1.5d0, -1.5d0, 2.5d0, -2.5d0, &
                4.d0, -4.d0/)
        end if
        if (any(abs(sg%planes) > sg%zmax)) then
            call msg_error('Stagnation.planes: a plane lies outside the height')
            stop 1
        end if

        ! index of the known lines: cells of the cylinder's bounding box
        sg%ncell(1:2)=int(2.d0*sg%radius/CELL)+3
        sg%ncell(3)=int(2.d0*sg%zmax/CELL)+3
        if (.not.settings%dryrun) then
            allocate(sg%dhead(sg%ncell(1), sg%ncell(2), sg%ncell(3)))
            sg%dhead=0
            allocate(sg%dr(3,4096), sg%dt(3,4096), sg%dnext(4096))
        end if
        ! the output unit of the current density per atomic unit
        sg%unit=au2si(1.d0)

        write(str_g, '(a,3f12.6)') 'Centre (bohr)            :', sg%centre
        call msg_out(str_g)
        write(str_g, '(a,3f12.6)') 'Field direction          :', sg%e(3,:)
        call msg_out(str_g)
        write(str_g, '(a,f9.3,a,f9.3,a)') 'Region                   : radius', &
            sg%radius, ', height +-', sg%zmax, ' bohr'
        call msg_out(str_g)
        write(str_g, '(a,i0,a,f6.3,a)') 'Seed planes normal to B  : ', &
            size(sg%planes), ', grid step ', sg%step, ' bohr'
        call msg_out(str_g)
        write(str_g, '(a,es9.2,a)') 'Zeros are dropped where the electron &
            &density is below ', sg%rho_min, ' e/bohr^3'
        call msg_out(str_g)
        call nl
    end subroutine

! ---------------------------------------------------------------- the field

    ! Current density at the points r(3,n): f(3,n) holds its components along
    ! e1, e2 and b in the output unit, rho(n) the electron density.
    subroutine jfield(sg, mol, xdens, r, f, rho)
        type(stag_t) :: sg
        type(molecule_t) :: mol
        type(dens_t) :: xdens
        real(DP), dimension(:,:), intent(in) :: r
        real(DP), dimension(:,:), intent(out) :: f
        real(DP), dimension(:), intent(out) :: rho

        integer(I4), parameter :: CHUNK = 256
        integer(I4) :: n, i0, i1, q, me
        real(DP), dimension(:,:), allocatable :: tens
        type(jtensor_t) :: jt

        n=size(r,2)
        !$omp atomic
        sg%neval=sg%neval+n
        if (n <= CHUNK) then
            ! called from a parallel region or outside one: the evaluator of
            ! this thread
            me=0
            !$ me=omp_get_thread_num()
            allocate(tens(9,n))
            call ctensor_batch(sg%jt(me), r, tens, 'total', rho)
            do q=1,n
                f(:,q)=project(sg, tens(:,q))
            end do
            deallocate(tens)
            return
        end if
        !$omp parallel default(none) shared(sg,mol,xdens,r,f,rho,n) &
        !$omp private(jt,tens,i0,i1,q)
        call new_jtensor(jt, mol, xdens)
        allocate(tens(9,CHUNK))
        !$omp do schedule(dynamic)
        do i0=1,n,CHUNK
            i1=min(n, i0+CHUNK-1)
            call ctensor_batch(jt, r(:,i0:i1), tens(:,1:i1-i0+1), 'total', &
                rho(i0:i1))
            do q=i0,i1
                f(:,q)=project(sg, tens(:,q-i0+1))
            end do
        end do
        !$omp end do
        deallocate(tens)
        call del_jtensor(jt)
        !$omp end parallel
    end subroutine

    ! J_a = sum_c T(a,c) b_c with T(a,c) = tens(a+3*(c-1)), in the field frame
    function project(sg, tens) result(f)
        type(stag_t), intent(in) :: sg
        real(DP), dimension(9), intent(in) :: tens
        real(DP), dimension(3) :: f

        real(DP), dimension(3) :: jv

        jv=matmul(reshape(tens, (/3,3/)), sg%e(3,:))
        f=matmul(sg%e, jv)*sg%unit
    end function

    ! The current at r, f, and g(a,c) = d f_a / d x_c with x Cartesian
    subroutine jacobian(sg, mol, xdens, r, f, g, rho)
        type(stag_t) :: sg
        type(molecule_t) :: mol
        type(dens_t) :: xdens
        real(DP), dimension(3), intent(in) :: r
        real(DP), dimension(3), intent(out) :: f
        real(DP), dimension(3,3), intent(out) :: g
        real(DP), intent(out) :: rho

        real(DP), dimension(3,7) :: pts, ff
        real(DP), dimension(7) :: rr
        integer(I4) :: c

        pts=spread(r, 2, 7)
        do c=1,3
            pts(c,2*c)=r(c)+FD_STEP
            pts(c,2*c+1)=r(c)-FD_STEP
        end do
        call jfield(sg, mol, xdens, pts, ff, rr)
        f=ff(:,1)
        rho=rr(1)
        do c=1,3
            g(:,c)=(ff(:,2*c)-ff(:,2*c+1))/(2.d0*FD_STEP)
        end do
    end subroutine

    ! Zero of the perpendicular current in the plane through r with normal n.
    ! On success pt holds the zero with the current and its Jacobian there.
    subroutine newton_plane(sg, mol, xdens, r, n, maxmove, pt, ok)
        type(stag_t) :: sg
        type(molecule_t) :: mol
        type(dens_t) :: xdens
        real(DP), dimension(3), intent(in) :: r, n
        real(DP), intent(in) :: maxmove
        type(point_t), intent(out) :: pt
        logical, intent(out) :: ok

        real(DP), dimension(3,3) :: a
        real(DP), dimension(3) :: step
        integer(I4) :: it
        logical :: regular

        ok=.false.
        pt%r=r
        pt%t=0.d0
        do it=1,MAX_ITER
            call jacobian(sg, mol, xdens, pt%r, pt%f, pt%g, pt%rho)
            if (sqrt(pt%f(1)**2+pt%f(2)**2) < CONV) then
                ok=.true.
                return
            end if
            a(1,:)=pt%g(1,:)
            a(2,:)=pt%g(2,:)
            a(3,:)=n
            call solve3(a, (/pt%f(1), pt%f(2), 0.d0/), step, regular)
            if (.not.regular) return
            pt%r=pt%r-step
            if (norm(pt%r-r) > maxmove) return
        end do
    end subroutine

    ! Type of a zero of the perpendicular current, from the Jacobian in the
    ! plane normal to the field. A current that circulates in the right-handed
    ! sense around the field is diatropic (the convention of the tropicity
    ! module): its curl is along the field.
    function classify(sg, g) result(kind)
        type(stag_t), intent(in) :: sg
        real(DP), dimension(3,3), intent(in) :: g
        integer(I4) :: kind

        real(DP), dimension(2,2) :: m

        m=matmul(g(1:2,:), transpose(sg%e(1:2,:)))
        if (m(1,1)*m(2,2)-m(1,2)*m(2,1) < 0.d0) then
            kind=KIND_SADDLE
        else if (m(2,1)-m(1,2) > 0.d0) then
            kind=KIND_DIA
        else
            kind=KIND_PARA
        end if
    end function

    function inbox(sg, pt) result(ok)
        type(stag_t), intent(in) :: sg
        type(point_t), intent(in) :: pt
        logical :: ok

        real(DP), dimension(3) :: d

        d=matmul(sg%e, pt%r-sg%centre)
        ok=abs(d(3)) <= sg%zmax .and. sqrt(d(1)**2+d(2)**2) <= sg%radius &
            .and. pt%rho > sg%rho_trace
    end function

! -------------------------------------------------------------------- seeds

    ! Zeros of the perpendicular current on a grid in the plane spanned by u
    ! and v through origin; the grid runs over ga along u and gb along v.
    ! A cell in which both components change sign starts a Newton search in
    ! the plane.
    subroutine grid_zeros(sg, mol, xdens, origin, u, v, ga, gb, step, zeros, nz)
        type(stag_t) :: sg
        type(molecule_t) :: mol
        type(dens_t) :: xdens
        real(DP), dimension(3), intent(in) :: origin, u, v
        real(DP), dimension(:), intent(in) :: ga, gb
        real(DP), intent(in) :: step
        type(point_t), dimension(:), allocatable, intent(out) :: zeros
        integer(I4), intent(out) :: nz

        real(DP), dimension(:,:), allocatable :: pts, f
        real(DP), dimension(:), allocatable :: rho
        type(point_t), dimension(:), allocatable :: tmp, cand
        real(DP), dimension(:,:), allocatable :: start
        logical, dimension(:), allocatable :: good
        real(DP), dimension(3) :: n
        real(DP), dimension(4) :: c
        integer(I4) :: na, nb, i, k, q, a, nc, m
        logical :: ok, sign_change

        na=size(ga)
        nb=size(gb)
        allocate(pts(3,na*nb), f(3,na*nb), rho(na*nb))
        do k=1,nb
            do i=1,na
                pts(:,i+(k-1)*na)=origin+ga(i)*u+gb(k)*v
            end do
        end do
        call jfield(sg, mol, xdens, pts, f, rho)
        n=cross(u, v)
        ! the cells with a sign change, in a fixed order
        allocate(start(3,(na-1)*(nb-1)))
        nc=0
        do i=1,na-1
            do k=1,nb-1
                sign_change=.true.
                do a=1,2
                    c=(/f(a,i+(k-1)*na), f(a,i+1+(k-1)*na), f(a,i+k*na), &
                        f(a,i+1+k*na)/)
                    if (minval(c) > 0.d0 .or. maxval(c) < 0.d0) sign_change=.false.
                end do
                if (.not.sign_change) cycle
                nc=nc+1
                start(:,nc)=origin+(ga(i)+0.5d0*step)*u+(gb(k)+0.5d0*step)*v
            end do
        end do
        ! the searches do not depend on each other
        allocate(cand(nc), good(nc))
        !$omp parallel do default(shared) private(m) schedule(dynamic)
        do m=1,nc
            call newton_plane(sg, mol, xdens, start(:,m), n, 1.5d0*step, &
                cand(m), good(m))
        end do
        !$omp end parallel do
        allocate(zeros(64))
        nz=0
        do m=1,nc
            ok=good(m)
            if (.not.ok) cycle
            do q=1,nz
                if (norm(cand(m)%r-zeros(q)%r) < SAME) ok=.false.
            end do
            if (.not.ok) cycle
            if (nz == size(zeros)) then
                allocate(tmp(2*nz))
                tmp(1:nz)=zeros
                call move_alloc(tmp, zeros)
            end if
            nz=nz+1
            zeros(nz)=cand(m)
        end do
        deallocate(pts, f, rho, start, cand, good)
    end subroutine

    ! grid from -extent - 0.37 step, shifted off the symmetry elements
    subroutine make_grid(extent, step, g)
        real(DP), intent(in) :: extent, step
        real(DP), dimension(:), allocatable, intent(out) :: g

        integer(I4) :: i, n

        n=int((2.d0*extent+1.37d0*step)/step)+1
        allocate(g(n))
        do i=1,n
            g(i)=-extent-0.37d0*step+real(i-1,DP)*step
        end do
    end subroutine

    ! Seeds in the plane normal to the field at the height z, and the lines
    ! through them. The grid is refined until the index count closes.
    subroutine seed_plane(sg, mol, xdens, z, info)
        type(stag_t) :: sg
        type(molecule_t) :: mol
        type(dens_t) :: xdens
        real(DP), intent(in) :: z
        type(plane_t), intent(out) :: info

        type(point_t), dimension(:), allocatable :: zeros
        real(DP), dimension(:), allocatable :: g
        real(DP), dimension(:,:), allocatable :: pts, f
        real(DP), dimension(:), allocatable :: rho
        logical, dimension(:), allocatable :: keep
        real(DP), dimension(3) :: origin
        real(DP) :: step, ang, prev, total, d
        integer(I4) :: nz, q, level, kind

        origin=sg%centre+z*sg%e(3,:)
        ! winding number of the perpendicular current on the boundary circle
        allocate(pts(3,NCIRCLE+1), f(3,NCIRCLE+1), rho(NCIRCLE+1))
        do q=1,NCIRCLE+1
            ang=2.d0*PII*real(q-1,DP)/real(NCIRCLE,DP)
            pts(:,q)=origin+sg%radius*(cos(ang)*sg%e(1,:)+sin(ang)*sg%e(2,:))
        end do
        call jfield(sg, mol, xdens, pts, f, rho)
        total=0.d0
        prev=atan2(f(2,1), f(1,1))
        do q=2,NCIRCLE+1
            ang=atan2(f(2,q), f(1,q))
            d=ang-prev
            if (d > PII) d=d-2.d0*PII
            if (d < -PII) d=d+2.d0*PII
            total=total+d
            prev=ang
        end do
        deallocate(pts, f, rho)
        info%z=z
        info%winding=total/(2.d0*PII)

        step=sg%step
        do level=1,3
            if (allocated(zeros)) deallocate(zeros)
            if (allocated(keep)) deallocate(keep)
            call make_grid(sg%radius, step, g)
            call grid_zeros(sg, mol, xdens, origin, sg%e(1,:), sg%e(2,:), g, g, &
                step, zeros, nz)
            deallocate(g)
            allocate(keep(nz))
            info%vortices=0
            info%saddles=0
            info%in_tail=0
            info%tail_index=0
            do q=1,nz
                keep(q)=norm(zeros(q)%r-origin) < sg%radius
                if (.not.keep(q)) cycle
                kind=classify(sg, zeros(q)%g)
                if (kind == KIND_SADDLE) then
                    info%saddles=info%saddles+1
                else
                    info%vortices=info%vortices+1
                end if
                ! zeros in the tail of the density are counted, not traced
                if (zeros(q)%rho <= sg%rho_min) then
                    keep(q)=.false.
                    info%in_tail=info%in_tail+1
                    info%tail_index=info%tail_index+merge(-1, 1, kind == KIND_SADDLE)
                end if
            end do
            info%step=step
            info%grid_ok=abs(real(info%vortices-info%saddles,DP)-info%winding) &
                < 0.01d0
            if (info%grid_ok) exit
            step=0.5d0*step
        end do
        info%grid_vortices=info%vortices
        info%grid_saddles=info%saddles

        call new_lines(sg, mol, xdens, zeros(1:nz), keep, .false., &
            info%new_lines)
        write(str_g, '(a,f6.2,a,i0,a,i0,a,f6.2,a,i0,a)') 'Plane at ', z, ': ', &
            info%grid_vortices, ' vortices, ', info%grid_saddles, &
            ' saddle points (winding number ', info%winding, '), ', &
            info%new_lines, ' new lines'
        call msg_out(str_g)
        deallocate(zeros, keep)
    end subroutine

    ! Seeds in a plane that contains the field: its normal lies at the
    ! azimuth phi, and it passes the centre at the distance offset. Generic
    ! values keep the plane off the symmetry elements of the molecule.
    subroutine seed_vertical(sg, mol, xdens, phi, offset)
        type(stag_t) :: sg
        type(molecule_t) :: mol
        type(dens_t) :: xdens
        real(DP), intent(in) :: phi, offset

        type(point_t), dimension(:), allocatable :: zeros
        real(DP), dimension(:), allocatable :: gu, gz
        real(DP), dimension(3) :: n, a
        logical, dimension(:), allocatable :: keep
        integer(I4) :: nz, q, new

        n=cos(phi)*sg%e(1,:)+sin(phi)*sg%e(2,:)
        a=cross(sg%e(3,:), n)
        call make_grid(sg%radius, sg%step, gu)
        call make_grid(sg%zmax, sg%step, gz)
        call grid_zeros(sg, mol, xdens, sg%centre+offset*n, a, sg%e(3,:), gu, gz, &
            sg%step, zeros, nz)
        allocate(keep(nz))
        do q=1,nz
            keep(q)=inbox(sg, zeros(q)) .and. zeros(q)%rho > sg%rho_min
        end do
        call new_lines(sg, mol, xdens, zeros(1:nz), keep, .true., new)
        deallocate(keep)
        write(str_g, '(a,f6.1,a,i0,a)') 'Plane containing B, normal at ', &
            phi*180.d0/PII, ' degrees: ', new, ' new lines'
        call msg_out(str_g)
        deallocate(zeros, gu, gz)
    end subroutine

! ------------------------------------------------------------------ tracing

    ! unit tangent of the line through a point: grad f1 x grad f2
    function tangent(g, ok) result(t)
        real(DP), dimension(3,3), intent(in) :: g
        logical, intent(out) :: ok
        real(DP), dimension(3) :: t

        real(DP) :: len

        t=cross(g(1,:), g(2,:))
        len=norm(t)
        ok=len > 0.d0
        if (ok) t=t/len
    end function

    ! Follow the line from the seed in the direction dir * tangent. pts(1) is
    ! the seed; n points are returned, and why the line ended.
    subroutine trace(sg, mol, xdens, seed, dir, pts, n, ending)
        type(stag_t) :: sg
        type(molecule_t) :: mol
        type(dens_t) :: xdens
        type(point_t), intent(in) :: seed
        real(DP), intent(in) :: dir
        type(point_t), dimension(:), intent(out) :: pts
        integer(I4), intent(out) :: n, ending

        type(point_t) :: pt
        real(DP), dimension(3) :: t, tq, tknown
        real(DP), dimension(:), allocatable :: arc
        real(DP) :: ds, length, dist
        integer(I4) :: it, k
        logical :: ok

        allocate(arc(size(pts)))
        arc(1)=0.d0
        n=1
        pts(1)=seed
        pts(1)%t=dir*tangent(seed%g, ok)
        ending=END_FAILED
        if (.not.ok) return
        ds=DS0
        length=0.d0
        do it=1,MAX_STEPS
            t=pts(n)%t
            call newton_plane(sg, mol, xdens, pts(n)%r+ds*t, t, 3.d0*ds, pt, ok)
            if (ok) then
                tq=tangent(pt%g, ok)
                if (ok) then
                    if (dot_product(tq, t) < 0.d0) tq=-tq
                    ! a corrector that turned sharply or slid along the line
                    ok=dot_product(tq, t) >= 0.94d0 .and. &
                        abs(norm(pt%r-pts(n)%r)-ds) <= 0.5d0*ds
                end if
            end if
            if (.not.ok) then
                ds=0.5d0*ds
                if (ds < DS_MIN) then
                    ending=END_FAILED
                    return
                end if
                cycle
            end if
            length=length+norm(pt%r-pts(n)%r)
            pt%t=tq
            n=n+1
            pts(n)=pt
            arc(n)=length
            if (.not.inbox(sg, pt)) then
                ending=END_LEFT
                return
            end if
            if (length > 4.d0*DS_MAX .and. norm(pt%r-seed%r) < 0.7d0*ds .and. &
                dot_product(tq, pts(1)%t) > 0.5d0) then
                ending=END_CLOSED
                return
            end if
            ! a circuit that does not pass through the seed
            do k=1,n-1
                if (arc(k) >= length-1.d0) exit
                if (norm(pts(k)%r-pt%r) < NEAR .and. &
                    dot_product(pts(k)%t, tq) > 0.8d0) then
                    ending=END_JOINED
                    return
                end if
            end do
            if (length > 2.d0*NEAR) then
                ! an earlier line that runs the same way; lines that only
                ! cross this one do not end it
                dist=nearest(sg, pt%r, tknown)
                if (dist < NEAR) then
                    if (abs(dot_product(tknown, tq)) > 0.8d0) then
                        ending=END_JOINED
                        return
                    end if
                end if
            end if
            if (dot_product(tq, t) > 0.995d0) ds=min(1.5d0*ds, DS_MAX)
            if (n == size(pts)) exit
        end do
        ending=END_LONG
    end subroutine

    ! Trace the lines through the seeds marked in keep and store them. The
    ! seeds are traced at the same time, each against the lines known when
    ! the batch starts, and then merged in their order: a seed on a line
    ! stored earlier in the batch is dropped and a trace is cut where it
    ! joins such a line, so that the result does not depend on the number
    ! of threads.
    subroutine new_lines(sg, mol, xdens, seeds, keep, vertical, new)
        type(stag_t) :: sg
        type(molecule_t) :: mol
        type(dens_t) :: xdens
        type(point_t), dimension(:), intent(in) :: seeds
        logical, dimension(:), intent(in) :: keep
        logical, intent(in) :: vertical
        integer(I4), intent(out) :: new

        type(traced_t), dimension(:), allocatable :: tr
        logical, dimension(:), allocatable :: go
        integer(I4) :: q, ns
        logical :: was_closed

        ns=size(seeds)
        allocate(tr(ns), go(ns))
        do q=1,ns
            go(q)=keep(q)
            if (go(q)) go(q)=nearest(sg, seeds(q)%r) >= NEAR
        end do
        !$omp parallel do default(shared) private(q) schedule(dynamic)
        do q=1,ns
            if (go(q)) call trace_both(sg, mol, xdens, seeds(q), tr(q))
        end do
        !$omp end parallel do
        new=0
        do q=1,ns
            if (.not.go(q)) cycle
            if (nearest(sg, seeds(q)%r) < NEAR) cycle
            was_closed=tr(q)%e1 == END_CLOSED
            call cut_at_known(sg, tr(q)%fw, tr(q)%nf, tr(q)%e1)
            if (was_closed .and. tr(q)%e1 /= END_CLOSED) then
                ! no longer a closed line: the other half is traced now
                call trace_back(sg, mol, xdens, seeds(q), tr(q))
            else if (.not.was_closed) then
                call cut_at_known(sg, tr(q)%bw, tr(q)%nb, tr(q)%e0)
            end if
            call store_line(sg, tr(q), vertical)
            new=new+1
        end do
        deallocate(tr, go)
    end subroutine

    ! trace the line through a seed both ways
    subroutine trace_both(sg, mol, xdens, seed, tr)
        type(stag_t) :: sg
        type(molecule_t) :: mol
        type(dens_t) :: xdens
        type(point_t), intent(in) :: seed
        type(traced_t), intent(out) :: tr

        type(point_t), dimension(:), allocatable :: work

        allocate(work(MAX_STEPS+1))
        call trace(sg, mol, xdens, seed, 1.d0, work, tr%nf, tr%e1)
        allocate(tr%fw(tr%nf))
        tr%fw=work(1:tr%nf)
        deallocate(work)
        if (tr%e1 == END_CLOSED) then
            tr%nb=1
            tr%e0=END_CLOSED
            allocate(tr%bw(1))
            tr%bw(1)=seed
        else
            call trace_back(sg, mol, xdens, seed, tr)
        end if
    end subroutine

    subroutine trace_back(sg, mol, xdens, seed, tr)
        type(stag_t) :: sg
        type(molecule_t) :: mol
        type(dens_t) :: xdens
        type(point_t), intent(in) :: seed
        type(traced_t), intent(inout) :: tr

        type(point_t), dimension(:), allocatable :: work

        allocate(work(MAX_STEPS+1))
        call trace(sg, mol, xdens, seed, -1.d0, work, tr%nb, tr%e0)
        if (allocated(tr%bw)) deallocate(tr%bw)
        allocate(tr%bw(tr%nb))
        tr%bw=work(1:tr%nb)
        deallocate(work)
    end subroutine

    ! End a trace where it joins a line that became known after the trace
    ! started: the test of trace for a known line, at each of its points.
    subroutine cut_at_known(sg, pts, n, ending)
        type(stag_t), intent(in) :: sg
        type(point_t), dimension(:), intent(in) :: pts
        integer(I4), intent(inout) :: n, ending

        real(DP), dimension(3) :: tknown
        real(DP) :: length
        integer(I4) :: k

        length=0.d0
        do k=2,n
            length=length+norm(pts(k)%r-pts(k-1)%r)
            if (length <= 2.d0*NEAR) cycle
            if (nearest(sg, pts(k)%r, tknown) >= NEAR) cycle
            if (abs(dot_product(tknown, pts(k)%t)) <= 0.8d0) cycle
            ! at its last point a trace that left the region, closed or
            ! joined ended for that reason before this test
            if (k == n .and. ending /= END_FAILED .and. ending /= END_LONG) return
            n=k
            ending=END_JOINED
            return
        end do
    end subroutine

    ! store a traced seed as a line
    subroutine store_line(sg, tr, vertical)
        type(stag_t) :: sg
        type(traced_t), intent(in) :: tr
        logical, intent(in) :: vertical

        type(line_t), dimension(:), allocatable :: tmp
        integer(I4) :: nf, nb, i

        nf=tr%nf
        nb=tr%nb
        if (sg%nlines == size(sg%lines)) then
            allocate(tmp(2*sg%nlines))
            do i=1,sg%nlines
                call move_line(sg%lines(i), tmp(i))
            end do
            call move_alloc(tmp, sg%lines)
        end if
        sg%nlines=sg%nlines+1
        associate (ln => sg%lines(sg%nlines))
            ln%n=nb+nf-1
            allocate(ln%p(ln%n))
            do i=1,nb-1
                ln%p(i)=tr%bw(nb+1-i)
                ! one sense along the whole line
                ln%p(i)%t=-ln%p(i)%t
            end do
            ln%p(nb:ln%n)=tr%fw(1:nf)
            ln%ends=(/tr%e0, tr%e1/)
            ln%closed=tr%e1 == END_CLOSED
            ln%vertical=vertical
            call add_known(sg, ln)
        end associate
    end subroutine

    subroutine move_line(a, b)
        type(line_t), intent(inout) :: a, b

        b%n=a%n
        call move_alloc(a%p, b%p)
        b%ends=a%ends
        b%vertical=a%vertical
        b%closed=a%closed
    end subroutine

    ! cell of a point in the index of the known lines
    function cell_of(sg, r) result(c)
        type(stag_t), intent(in) :: sg
        real(DP), dimension(3), intent(in) :: r
        integer(I4), dimension(3) :: c

        real(DP), dimension(3) :: d

        d=matmul(sg%e, r-sg%centre)
        c(1)=int((d(1)+sg%radius)/CELL)+2
        c(2)=int((d(2)+sg%radius)/CELL)+2
        c(3)=int((d(3)+sg%zmax)/CELL)+2
        c=max(1, min(sg%ncell, c))
    end function

    ! add the points of a line, at a spacing of DENSE, to the known lines
    subroutine add_known(sg, ln)
        type(stag_t) :: sg
        type(line_t), intent(in) :: ln

        real(DP), dimension(:,:), allocatable :: tr
        integer(I4), dimension(:), allocatable :: ti
        real(DP), dimension(3) :: a, b, dir
        integer(I4), dimension(3) :: c
        integer(I4) :: i, k, m, cap

        do i=1,max(1, ln%n-1)
            a=ln%p(i)%r
            if (ln%n > 1) then
                b=ln%p(i+1)%r
            else
                b=a
            end if
            m=max(1, ceiling(norm(b-a)/DENSE))
            dir=b-a
            if (norm(dir) > 0.d0) dir=dir/norm(dir)
            do k=merge(0, 1, i == 1),m
                if (sg%ndense == size(sg%dnext)) then
                    cap=2*sg%ndense
                    allocate(tr(3,cap))
                    tr(:,1:sg%ndense)=sg%dr
                    call move_alloc(tr, sg%dr)
                    allocate(tr(3,cap))
                    tr(:,1:sg%ndense)=sg%dt
                    call move_alloc(tr, sg%dt)
                    allocate(ti(cap))
                    ti(1:sg%ndense)=sg%dnext
                    call move_alloc(ti, sg%dnext)
                end if
                sg%ndense=sg%ndense+1
                sg%dr(:,sg%ndense)=a+(b-a)*real(k,DP)/real(m,DP)
                sg%dt(:,sg%ndense)=dir
                c=cell_of(sg, sg%dr(:,sg%ndense))
                sg%dnext(sg%ndense)=sg%dhead(c(1),c(2),c(3))
                sg%dhead(c(1),c(2),c(3))=sg%ndense
            end do
        end do
    end subroutine

    ! distance from r to the nearest stored point of the known lines, if it
    ! is within one cell, and the direction of the line there
    function nearest(sg, r, t) result(dist)
        type(stag_t), intent(in) :: sg
        real(DP), dimension(3), intent(in) :: r
        real(DP), dimension(3), intent(out), optional :: t
        real(DP) :: dist

        integer(I4), dimension(3) :: c
        integer(I4) :: i, j, k, q
        real(DP) :: d

        dist=huge(1.d0)
        if (present(t)) t=0.d0
        c=cell_of(sg, r)
        do k=max(1, c(3)-1),min(sg%ncell(3), c(3)+1)
            do j=max(1, c(2)-1),min(sg%ncell(2), c(2)+1)
                do i=max(1, c(1)-1),min(sg%ncell(1), c(1)+1)
                    q=sg%dhead(i,j,k)
                    do while (q /= 0)
                        d=norm(sg%dr(:,q)-r)
                        if (d < dist) then
                            dist=d
                            if (present(t)) t=sg%dt(:,q)
                        end if
                        q=sg%dnext(q)
                    end do
                end do
            end do
        end do
    end function

! ----------------------------------------------------------------- analysis

    ! types along a line, and the zeros of the current along the field on it
    subroutine analyse_line(sg, ln)
        type(stag_t) :: sg
        type(line_t) :: ln

        real(DP) :: gnorm
        integer(I4) :: i

        allocate(ln%kind(ln%n))
        do i=1,ln%n
            ln%kind(i)=classify(sg, ln%p(i)%g)
            ! a line across the field has no type in the plane normal to it
            if (abs(dot_product(ln%p(i)%t, sg%e(3,:))) < ACROSS) &
                ln%kind(i)=KIND_UNDEF
        end do
        gnorm=0.d0
        do i=1,ln%n
            gnorm=gnorm+sqrt(sum(ln%p(i)%g**2))
        end do
        ln%true_line=maxval(abs(ln%p(1:ln%n)%f(3))) < TRUE_LINE*gnorm/real(ln%n,DP)
        ln%nzero=0
        allocate(ln%zero(8))
    end subroutine

    ! True stagnation points on the lines that are not true stagnation lines:
    ! where J_par changes sign between two points of a line, its zero is
    ! found by bisection along the line, each midpoint put back on the line
    ! by the corrector. Unlike a Newton search for J = 0, this also works
    ! where lines cross and the Jacobian is singular.
    subroutine true_zeros(sg, mol, xdens, ln)
        type(stag_t) :: sg
        type(molecule_t) :: mol
        type(dens_t) :: xdens
        type(line_t) :: ln

        type(point_t) :: pt
        real(DP), dimension(3) :: a, b, q
        real(DP), dimension(3,3) :: g
        real(DP) :: fa, fb, len
        integer(I4) :: i, j, it, k, last
        logical :: found, ok

        if (ln%true_line) return
        last=ln%n-1
        if (ln%closed) last=ln%n
        do i=1,last
            j=i+1
            if (j > ln%n) j=1
            fa=ln%p(i)%f(3)
            fb=ln%p(j)%f(3)
            if (.not.(fa*fb < 0.d0 .or. abs(fa) < 1.d-9)) cycle
            a=ln%p(i)%r
            b=ln%p(j)%r
            q=a
            g=ln%p(i)%g
            found=abs(fa) < 1.d-9
            do it=1,60
                len=norm(b-a)
                if (found .or. len == 0.d0) exit
                call newton_plane(sg, mol, xdens, 0.5d0*(a+b), (b-a)/len, len, &
                    pt, ok)
                if (.not.ok) then
                    ! at a crossing the corrector fails: the midpoint of the
                    ! chord, which is on the line to second order in len
                    pt%r=0.5d0*(a+b)
                    call jacobian(sg, mol, xdens, pt%r, pt%f, pt%g, pt%rho)
                end if
                q=pt%r
                g=pt%g
                found=abs(pt%f(3)) < CONV .or. len < 1.d-9
                if (pt%f(3)*fa < 0.d0) then
                    b=q
                else
                    a=q
                    fa=pt%f(3)
                end if
            end do
            if (.not.found) cycle
            do k=1,ln%nzero
                if (norm(q-ln%zero(k)%r) < SAME) found=.false.
            end do
            if (found) call add_zero(sg, ln, q, g)
        end do
    end subroutine

    ! store a zero of the current with the eigenvalues of its Jacobian
    subroutine add_zero(sg, ln, q, g)
        type(stag_t), intent(in) :: sg
        type(line_t) :: ln
        real(DP), dimension(3), intent(in) :: q
        real(DP), dimension(3,3), intent(in) :: g

        type(zero_t), dimension(:), allocatable :: tmp
        real(DP), dimension(3,3) :: m
        real(DP), dimension(3) :: v
        real(DP) :: big, best
        integer(I4) :: k, alone

        if (ln%nzero == size(ln%zero)) then
            allocate(tmp(2*ln%nzero))
            tmp(1:ln%nzero)=ln%zero
            call move_alloc(tmp, ln%zero)
        end if
        ln%nzero=ln%nzero+1
        associate (z => ln%zero(ln%nzero))
            z%r=q
            ! Jacobian in the field frame
            m=matmul(g, transpose(sg%e))
            call eigenvalues3(m, z%wr, z%wi)
            big=maxval(sqrt(z%wr**2+z%wi**2))
            z%rank=0
            z%signature=0
            ! an eigenvalue below RANK_TOL times the largest counts as zero
            do k=1,3
                if (sqrt(z%wr(k)**2+z%wi(k)**2) > RANK_TOL*big) then
                    z%rank=z%rank+1
                    ! a purely imaginary pair (a centre) has no sign
                    if (z%wr(k) > RANK_TOL*big) z%signature=z%signature+1
                    if (z%wr(k) < -RANK_TOL*big) z%signature=z%signature-1
                end if
            end do
            z%div=m(1,1)+m(2,2)+m(3,3)
            ! The eigenvalue that stands alone: the real one beside a complex
            ! pair, else the one whose sign differs from the other two, else
            ! the smallest (the direction of the line through a point of
            ! rank 2). Its eigenvector is the cross product of two rows of
            ! m - w, here turned into Cartesian axes.
            alone=0
            do k=1,3
                if (z%wi(k) /= 0.d0) z%focus=1
            end do
            if (z%focus == 1) then
                do k=1,3
                    if (z%wi(k) == 0.d0) alone=k
                end do
            else
                do k=1,3
                    if (z%wr(k)*z%wr(mod(k,3)+1) < 0.d0 .and. &
                        z%wr(k)*z%wr(mod(k+1,3)+1) < 0.d0) alone=k
                end do
                if (alone == 0) alone=minloc(abs(z%wr), 1)
            end if
            do k=1,3
                m(k,k)=m(k,k)-z%wr(alone)
            end do
            best=0.d0
            do k=1,3
                v=cross(m(k,:), m(mod(k,3)+1,:))
                if (norm(v) > best) then
                    best=norm(v)
                    z%axis=matmul(transpose(sg%e), v)/best
                end if
            end do
            if (abs(z%wr(alone)) > RANK_TOL*big) &
                z%flow=merge(1, -1, z%wr(alone) > 0.d0)
        end associate
    end subroutine

    ! Zeros of the perpendicular current in a seed plane from the crossings
    ! of all traced lines with it, which finds the zeros the grid missed.
    subroutine census(sg, mol, xdens, info)
        type(stag_t) :: sg
        type(molecule_t) :: mol
        type(dens_t) :: xdens
        type(plane_t) :: info

        real(DP), dimension(:,:), allocatable :: found
        real(DP), dimension(:,:), allocatable :: tmp
        type(point_t) :: pt
        real(DP), dimension(3) :: q, origin
        real(DP) :: za, zb, w
        integer(I4) :: l, i, j, k, last, nf, kind
        logical :: known, ok

        origin=sg%centre+info%z*sg%e(3,:)
        allocate(found(3,64))
        nf=0
        info%vortices=0
        info%saddles=0
        do l=1,sg%nlines
            associate (ln => sg%lines(l))
                last=ln%n-1
                if (ln%closed) last=ln%n
                do i=1,last
                    j=i+1
                    if (j > ln%n) j=1
                    za=dot_product(ln%p(i)%r-origin, sg%e(3,:))
                    zb=dot_product(ln%p(j)%r-origin, sg%e(3,:))
                    if (.not.(za*zb < 0.d0 .or. za == 0.d0)) cycle
                    ! the zero in the plane, from the point where the chord
                    ! between the two points of the line crosses it
                    w=0.d0
                    if (za /= zb) w=za/(za-zb)
                    q=ln%p(i)%r+(ln%p(j)%r-ln%p(i)%r)*w
                    call newton_plane(sg, mol, xdens, q, sg%e(3,:), 0.2d0, pt, ok)
                    if (.not.ok) cycle
                    q=pt%r
                    if (norm(q-origin) > sg%radius) cycle
                    if (pt%rho < sg%rho_min) cycle
                    known=.false.
                    do k=1,nf
                        if (norm(q-found(:,k)) < SAME) known=.true.
                    end do
                    if (known) cycle
                    if (nf == size(found,2)) then
                        allocate(tmp(3,2*nf))
                        tmp(:,1:nf)=found
                        call move_alloc(tmp, found)
                    end if
                    nf=nf+1
                    found(:,nf)=q
                    kind=classify(sg, pt%g)
                    if (kind == KIND_SADDLE) then
                        info%saddles=info%saddles+1
                    else
                        info%vortices=info%vortices+1
                    end if
                end do
            end associate
        end do
        info%expected=info%winding-real(info%tail_index,DP)
        info%ok=abs(real(info%vortices-info%saddles,DP)-info%expected) < 0.01d0
        deallocate(found)
    end subroutine

! ------------------------------------------------------------------- output

! ------------------------------------------------------ separatrix surfaces

    ! Across a true stagnation line the current density vanishes linearly.
    ! Where the line is a saddle, the Jacobian in the plane normal to the
    ! line has one positive and one negative eigenvalue: streamlines leave
    ! the line along the eigenvector of the first and reach it along that of
    ! the second. The two families are the separatrix surfaces of the line.
    ! They are followed here from a small distance off the line, forwards
    ! and backwards, on both sides, with steps of fixed length, and
    ! neighbouring streamlines are joined into triangles.
    subroutine separatrix_surfaces(sg, mol, xdens, fname)
        type(stag_t) :: sg
        type(molecule_t) :: mol
        type(dens_t) :: xdens
        character(*), intent(in) :: fname

        ! per streamline: its part of a line (column of sg%sep), sense (1
        ! with the current, -1 against it), neighbour in its sheet, the
        ! point at its front and whether it still advances
        integer(I4), dimension(:), allocatable :: part, sense, nxt, cid, nid
        integer(I4), dimension(:), allocatable :: act
        logical, dimension(:), allocatable :: alive, moved
        real(DP), dimension(:,:), allocatable :: cur, new
        ! points and triangles of all surfaces
        real(DP), dimension(:,:), allocatable :: pp, tmpr
        real(DP), dimension(:), allocatable :: pdist, tmpd
        integer(I4), dimension(:), allocatable :: ppart, psense, tpart, tmpi
        integer(I4), dimension(:,:), allocatable :: tri, tmpt
        real(DP), dimension(:,:), allocatable :: x, xm, f, cen, nrm, vout, vin
        real(DP), dimension(:), allocatable :: rho, area
        logical, dimension(:), allocatable :: saddle
        integer(I4), dimension(:), allocatable :: pick
        real(DP), dimension(3) :: a1, a2, t, v, jc
        real(DP), dimension(3,3) :: gc
        real(DP), dimension(2,2) :: m
        real(DP) :: det, tr, disc, lam, big, len, q, jn, gap, dist, h
        integer(I4) :: nstep, ns, nsmax, npt, ntri, l, i, i0, i1, k, j, n, np
        integer(I4) :: na, side, fam, fd, nq, kk, a, b, c, e, ns0, mid, sub

        ! rows of points; the first steps are short, see below
        nstep=nint(sg%sep_length/(SEP_STEP*real(SEP_SUB,DP)))+40
        allocate(sg%sep(5,16))
        sg%nsep=0
        nsmax=4096
        allocate(part(nsmax), sense(nsmax), nxt(nsmax), cid(nsmax), nid(nsmax))
        allocate(alive(nsmax), moved(nsmax), cur(3,nsmax), new(3,nsmax))
        allocate(pp(3,8192), pdist(8192), ppart(8192), psense(8192))
        allocate(tri(3,8192), tpart(8192))
        ns=0
        npt=0
        ntri=0
        do l=1,sg%nlines
            associate (ln => sg%lines(l))
                if (.not.ln%true_line) cycle
                allocate(saddle(ln%n), vout(3,ln%n), vin(3,ln%n))
                do i=1,ln%n
                    ! the Jacobian of the Cartesian current in the plane
                    ! normal to the line
                    t=ln%p(i)%t
                    a1=0.d0
                    a1(minloc(abs(t), 1))=1.d0
                    a1=a1-dot_product(a1, t)*t
                    a1=a1/norm(a1)
                    a2=cross(t, a1)
                    gc=matmul(transpose(sg%e), ln%p(i)%g)
                    m(1,1)=dot_product(a1, matmul(gc, a1))
                    m(1,2)=dot_product(a1, matmul(gc, a2))
                    m(2,1)=dot_product(a2, matmul(gc, a1))
                    m(2,2)=dot_product(a2, matmul(gc, a2))
                    det=m(1,1)*m(2,2)-m(1,2)*m(2,1)
                    tr=m(1,1)+m(2,2)
                    big=sqrt(sum(m**2))
                    saddle(i)=det < -SEP_SADDLE*big**2 .and. big > 0.d0
                    if (.not.saddle(i)) cycle
                    disc=sqrt(0.25d0*tr**2-det)
                    do fam=1,2
                        lam=0.5d0*tr+merge(disc, -disc, fam == 1)
                        ! eigenvector: the better conditioned of the two rows
                        if (abs(m(1,2))+abs(lam-m(1,1)) > &
                            abs(m(2,1))+abs(lam-m(2,2))) then
                            v=m(1,2)*a1+(lam-m(1,1))*a2
                        else
                            v=(lam-m(2,2))*a1+m(2,1)*a2
                        end if
                        v=v/norm(v)
                        if (fam == 1) then
                            vout(:,i)=v
                        else
                            vin(:,i)=v
                        end if
                    end do
                end do
                ! runs of saddle points
                i=1
                do while (i <= ln%n)
                    if (.not.saddle(i)) then
                        i=i+1
                        cycle
                    end if
                    i0=i
                    do while (i < ln%n)
                        if (.not.saddle(i+1)) exit
                        i=i+1
                    end do
                    i1=i
                    i=i+1
                    ! every SEP_SPACING along the run, and its last point
                    allocate(pick(i1-i0+1))
                    np=1
                    pick(1)=i0
                    len=0.d0
                    do k=i0+1,i1
                        len=len+norm(ln%p(k)%r-ln%p(k-1)%r)
                        if (len >= SEP_SPACING .or. k == i1) then
                            np=np+1
                            pick(np)=k
                            len=0.d0
                        end if
                    end do
                    if (np < 2) then
                        deallocate(pick)
                        cycle
                    end if
                    ! one sense of the eigenvectors along the run
                    do k=2,np
                        if (dot_product(vout(:,pick(k)), vout(:,pick(k-1))) < 0.d0) &
                            vout(:,pick(k))=-vout(:,pick(k))
                        if (dot_product(vin(:,pick(k)), vin(:,pick(k-1))) < 0.d0) &
                            vin(:,pick(k))=-vin(:,pick(k))
                    end do
                    if (sg%nsep == size(sg%sep,2)) then
                        allocate(tmpt(5,2*sg%nsep))
                        tmpt(:,1:sg%nsep)=sg%sep
                        call move_alloc(tmpt, sg%sep)
                    end if
                    sg%nsep=sg%nsep+1
                    sg%sep(:,sg%nsep)=(/l, i0, i1, 0, 0/)
                    ! four sheets: leaving and reaching, on either side
                    do fam=1,2
                        do side=1,-1,-2
                            do k=1,np
                                call more_streamlines()
                                ns=ns+1
                                part(ns)=sg%nsep
                                ! streamlines now, and at the start
                                sg%sep(4:5,sg%nsep)=sg%sep(4:5,sg%nsep)+1
                                sense(ns)=merge(1, -1, fam == 1)
                                alive(ns)=.true.
                                nxt(ns)=merge(ns+1, 0, k < np)
                                if (fam == 1) then
                                    v=vout(:,pick(k))
                                else
                                    v=vin(:,pick(k))
                                end if
                                cur(:,ns)=ln%p(pick(k))%r+real(side,DP)*SEP_START*v
                                ! the point on the line and the first one
                                call add_point(ln%p(pick(k))%r, ns, 0.d0)
                                call add_point(cur(:,ns), ns, SEP_START)
                                cid(ns)=npt
                                if (k > 1) call add_quad(cid(ns-1)-1, cid(ns)-1, &
                                    cid(ns), cid(ns-1), ns)
                            end do
                        end do
                    end do
                    deallocate(pick)
                end do
                deallocate(saddle, vout, vin)
            end associate
        end do

        ! All streamlines step together: midpoint rule along the direction
        ! of the current with steps of the length SEP_STEP. Where two
        ! neighbours have moved more than SEP_SPLIT apart a streamline is
        ! started between them; beyond SEP_GAP the surface is left open.
        allocate(act(1), x(3,1), xm(3,1), f(3,1), rho(1))
        dist=SEP_START
        do k=1,nstep
            if (dist >= sg%sep_length) exit
            ! close to the line the current turns within a short distance:
            ! the steps start at half the distance from the line and grow
            h=min(SEP_STEP, 0.5d0*SEP_START*1.5d0**(k-1))
            if (size(act) < ns) then
                deallocate(act, x, xm, f, rho)
                allocate(act(2*ns), x(3,2*ns), xm(3,2*ns), f(3,2*ns), rho(2*ns))
            end if
            na=0
            do j=1,ns
                moved(j)=.false.
                if (alive(j)) then
                    na=na+1
                    act(na)=j
                    x(:,na)=cur(:,j)
                end if
            end do
            if (na == 0) exit
            ! SEP_SUB steps between two rows of points of the surface
            do sub=1,SEP_SUB
                call jfield(sg, mol, xdens, x(:,1:na), f(:,1:na), rho(1:na))
                do a=1,na
                    j=act(a)
                    xm(:,a)=x(:,a)
                    if (j < 0) cycle
                    jc=matmul(transpose(sg%e), f(:,a))
                    q=norm(jc)
                    if (q > SEP_JMIN .and. rho(a) > sg%rho_trace) then
                        xm(:,a)=x(:,a)+0.5d0*h*real(sense(j),DP)*jc/q
                    else
                        ! ends here
                        act(a)=-j
                    end if
                end do
                call jfield(sg, mol, xdens, xm(:,1:na), f(:,1:na), rho(1:na))
                do a=1,na
                    j=act(a)
                    if (j < 0) cycle
                    jc=matmul(transpose(sg%e), f(:,a))
                    q=norm(jc)
                    if (q > SEP_JMIN) then
                        x(:,a)=x(:,a)+h*real(sense(j),DP)*jc/q
                        v=matmul(sg%e, x(:,a)-sg%centre)
                        if (abs(v(3)) > sg%zmax .or. &
                            sqrt(v(1)**2+v(2)**2) > sg%radius) act(a)=-j
                    else
                        act(a)=-j
                    end if
                end do
            end do
            dist=dist+real(SEP_SUB,DP)*h
            do a=1,na
                j=act(a)
                if (j < 0) then
                    alive(-j)=.false.
                    cycle
                end if
                new(:,j)=x(:,a)
                call add_point(x(:,a), j, dist)
                nid(j)=npt
                moved(j)=.true.
            end do
            ns0=ns
            do j=1,ns0
                n=nxt(j)
                if (n == 0) cycle
                if (.not.(moved(j) .and. moved(n))) then
                    ! one of the two has ended: the surface ends between them
                    nxt(j)=0
                    cycle
                end if
                gap=norm(new(:,j)-new(:,n))
                if (gap > SEP_GAP) then
                    nxt(j)=0
                else if (gap > SEP_SPLIT .and. &
                    sg%sep(4,part(j)) < SEP_GROW*sg%sep(5,part(j))) then
                    call more_streamlines()
                    ns=ns+1
                    mid=ns
                    part(mid)=part(j)
                    sg%sep(4,part(j))=sg%sep(4,part(j))+1
                    sense(mid)=sense(j)
                    alive(mid)=.true.
                    moved(mid)=.false.
                    nxt(mid)=n
                    nxt(j)=mid
                    new(:,mid)=0.5d0*(new(:,j)+new(:,n))
                    call add_point(new(:,mid), mid, dist)
                    nid(mid)=npt
                    call add_triangle(cid(j), cid(n), nid(mid), j)
                    call add_triangle(cid(j), nid(mid), nid(j), j)
                    call add_triangle(cid(n), nid(n), nid(mid), j)
                else
                    call add_quad(cid(j), cid(n), nid(n), nid(j), j)
                end if
            end do
            do j=1,ns
                if (alive(j)) then
                    cur(:,j)=new(:,j)
                    cid(j)=nid(j)
                end if
            end do
        end do
        deallocate(act, x, xm, f, rho)

        ! how well the triangles follow the current: its component along
        ! their normal at their centres
        sg%sep_quality=0.d0
        if (ntri > 0) then
            allocate(cen(3,ntri), nrm(3,ntri), area(ntri), f(3,ntri), rho(ntri))
            do e=1,ntri
                a=tri(1,e)
                b=tri(2,e)
                c=tri(3,e)
                cen(:,e)=(pp(:,a)+pp(:,b)+pp(:,c))/3.d0
                nrm(:,e)=cross(pp(:,b)-pp(:,a), pp(:,c)-pp(:,a))
                area(e)=0.5d0*norm(nrm(:,e))
                if (area(e) > 0.d0) nrm(:,e)=nrm(:,e)/(2.d0*area(e))
            end do
            call jfield(sg, mol, xdens, cen, f, rho)
            len=0.d0
            nq=0
            kk=0
            do e=1,ntri
                jc=matmul(transpose(sg%e), f(:,e))
                q=norm(jc)
                if (q <= 10.d0*SEP_JMIN .or. area(e) == 0.d0) cycle
                ! not the first rows, which are finer than the spacing of the
                ! streamlines along the line
                if (pdist(tri(1,e)) < SEP_STEP) cycle
                jn=abs(dot_product(jc, nrm(:,e)))/q
                sg%sep_quality(1)=sg%sep_quality(1)+jn*area(e)
                len=len+area(e)
                nq=nq+1
                if (jn > 0.1d0) kk=kk+1
            end do
            if (len > 0.d0) sg%sep_quality(1)=sg%sep_quality(1)/len
            if (nq > 0) sg%sep_quality(2)=real(kk,DP)/real(nq,DP)
            deallocate(cen, nrm, area, f, rho)
        end if
        sg%sep(5,1:sg%nsep)=0
        do e=1,ntri
            sg%sep(5,tpart(e))=sg%sep(5,tpart(e))+1
        end do

        call getfd(fd)
        open(fd, file=trim(fname), status='unknown')
        write(fd, '(a)') '<?xml version="1.0"?>'
        write(fd, '(a)') '<VTKFile type="PolyData" version="0.1" &
            &byte_order="LittleEndian">'
        write(fd, '(a)') '<PolyData>'
        write(fd, '(a,i0,a,i0,a)') '<Piece NumberOfPoints="', npt, &
            '" NumberOfVerts="0" NumberOfLines="0" NumberOfStrips="0" &
            &NumberOfPolys="', ntri, '">'
        write(fd, '(a)') '<PointData>'
        write(fd, '(a)') '<DataArray type="Int32" Name="line" format="ascii">'
        if (npt > 0) write(fd, '(20i5)') sg%sep(1,ppart(1:npt))
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '<DataArray type="Int32" Name="manifold" format="ascii">'
        if (npt > 0) write(fd, '(30i3)') psense(1:npt)
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '<DataArray type="Float64" Name="distance" format="ascii">'
        if (npt > 0) write(fd, '(10f8.3)') pdist(1:npt)
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '</PointData>'
        write(fd, '(a)') '<Points>'
        write(fd, '(a)') '<DataArray type="Float64" NumberOfComponents="3" &
            &format="ascii">'
        if (npt > 0) write(fd, '(3f11.5)') pp(:,1:npt)
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '</Points>'
        write(fd, '(a)') '<Polys>'
        write(fd, '(a)') '<DataArray type="Int32" Name="connectivity" &
            &format="ascii">'
        if (ntri > 0) write(fd, '(3i9)') tri(:,1:ntri)-1
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '<DataArray type="Int32" Name="offsets" format="ascii">'
        if (ntri > 0) write(fd, '(12i9)') (3*e, e=1,ntri)
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '</Polys>'
        write(fd, '(a)') '</Piece>'
        write(fd, '(a)') '</PolyData>'
        write(fd, '(a)') '</VTKFile>'
        call closefd(fd)
        deallocate(part, sense, nxt, cid, nid, alive, moved, cur, new)
        deallocate(pp, pdist, ppart, psense, tri, tpart)

    contains

        subroutine more_streamlines()
            logical, dimension(:), allocatable :: tmpl

            if (ns < nsmax) return
            allocate(tmpi(2*nsmax)); tmpi(1:ns)=part(1:ns); call move_alloc(tmpi, part)
            allocate(tmpi(2*nsmax)); tmpi(1:ns)=sense(1:ns); call move_alloc(tmpi, sense)
            allocate(tmpi(2*nsmax)); tmpi(1:ns)=nxt(1:ns); call move_alloc(tmpi, nxt)
            allocate(tmpi(2*nsmax)); tmpi(1:ns)=cid(1:ns); call move_alloc(tmpi, cid)
            allocate(tmpi(2*nsmax)); tmpi(1:ns)=nid(1:ns); call move_alloc(tmpi, nid)
            allocate(tmpl(2*nsmax)); tmpl(1:ns)=alive(1:ns); call move_alloc(tmpl, alive)
            allocate(tmpl(2*nsmax)); tmpl(1:ns)=moved(1:ns); call move_alloc(tmpl, moved)
            allocate(tmpr(3,2*nsmax)); tmpr(:,1:ns)=cur(:,1:ns); call move_alloc(tmpr, cur)
            allocate(tmpr(3,2*nsmax)); tmpr(:,1:ns)=new(:,1:ns); call move_alloc(tmpr, new)
            nsmax=2*nsmax
        end subroutine

        ! a point of streamline js
        subroutine add_point(r, js, along)
            real(DP), dimension(3), intent(in) :: r
            integer(I4), intent(in) :: js
            real(DP), intent(in) :: along

            if (npt == size(pdist)) then
                allocate(tmpr(3,2*npt)); tmpr(:,1:npt)=pp; call move_alloc(tmpr, pp)
                allocate(tmpd(2*npt)); tmpd(1:npt)=pdist; call move_alloc(tmpd, pdist)
                allocate(tmpi(2*npt)); tmpi(1:npt)=ppart; call move_alloc(tmpi, ppart)
                allocate(tmpi(2*npt)); tmpi(1:npt)=psense; call move_alloc(tmpi, psense)
            end if
            npt=npt+1
            pp(:,npt)=r
            pdist(npt)=along
            ppart(npt)=part(js)
            psense(npt)=sense(js)
        end subroutine

        subroutine add_triangle(ia, ib, ic, js)
            integer(I4), intent(in) :: ia, ib, ic, js

            if (ntri == size(tpart)) then
                allocate(tmpt(3,2*ntri)); tmpt(:,1:ntri)=tri; call move_alloc(tmpt, tri)
                allocate(tmpi(2*ntri)); tmpi(1:ntri)=tpart; call move_alloc(tmpi, tpart)
            end if
            ntri=ntri+1
            tri(:,ntri)=(/ia, ib, ic/)
            tpart(ntri)=part(js)
        end subroutine

        subroutine add_quad(ia, ib, ic, id, js)
            integer(I4), intent(in) :: ia, ib, ic, id, js

            call add_triangle(ia, ib, ic, js)
            call add_triangle(ia, ic, id, js)
        end subroutine
    end subroutine

! ------------------------------------------------- streamlines and domains

    ! One step of the length h along the current (sense 1) or against it
    ! (sense -1) for the points x with go set, by the midpoint rule. go is
    ! cleared where the current or the density vanishes or the point leaves
    ! the region.
    subroutine stream_step(sg, mol, xdens, x, sense, h, go)
        type(stag_t) :: sg
        type(molecule_t) :: mol
        type(dens_t) :: xdens
        real(DP), dimension(:,:), intent(inout) :: x
        integer(I4), intent(in) :: sense
        real(DP), intent(in) :: h
        logical, dimension(:), intent(inout) :: go

        real(DP), dimension(:,:), allocatable :: y, xm, f
        real(DP), dimension(:), allocatable :: rho
        integer(I4), dimension(:), allocatable :: idx
        real(DP), dimension(3) :: jc, v
        real(DP) :: q
        integer(I4) :: n, a, j

        n=count(go)
        if (n == 0) return
        allocate(idx(n), y(3,n), xm(3,n), f(3,n), rho(n))
        n=0
        do j=1,size(go)
            if (go(j)) then
                n=n+1
                idx(n)=j
                y(:,n)=x(:,j)
            end if
        end do
        call jfield(sg, mol, xdens, y, f, rho)
        do a=1,n
            jc=matmul(transpose(sg%e), f(:,a))
            q=norm(jc)
            xm(:,a)=y(:,a)
            if (q > SEP_JMIN .and. rho(a) > sg%rho_trace) then
                xm(:,a)=y(:,a)+0.5d0*h*real(sense,DP)*jc/q
            else
                go(idx(a))=.false.
            end if
        end do
        call jfield(sg, mol, xdens, xm, f, rho)
        do a=1,n
            j=idx(a)
            if (.not.go(j)) cycle
            jc=matmul(transpose(sg%e), f(:,a))
            q=norm(jc)
            if (q <= SEP_JMIN) then
                go(j)=.false.
                cycle
            end if
            y(:,a)=y(:,a)+h*real(sense,DP)*jc/q
            v=matmul(sg%e, y(:,a)-sg%centre)
            if (abs(v(3)) > sg%zmax .or. sqrt(v(1)**2+v(2)**2) > sg%radius) then
                go(j)=.false.
            else
                x(:,j)=y(:,a)
            end if
        end do
        deallocate(idx, y, xm, f, rho)
    end subroutine

    ! Streamlines that show what each vortex line organises: six of them
    ! start on a ring of the radius sl_radius around the line, every
    ! sl_spacing along its diatropic and paratropic parts, and are followed
    ! with the current until they close, leave the region or reach
    ! sl_length. They carry the number and the type of the line.
    subroutine vortex_streamlines(sg, mol, xdens, fname)
        type(stag_t) :: sg
        type(molecule_t) :: mol
        type(dens_t) :: xdens
        character(*), intent(in) :: fname

        integer(I4), parameter :: RING = 6
        real(DP), parameter :: ROW = 2.d0*SEP_STEP
        real(DP), dimension(:,:,:), allocatable :: pos
        real(DP), dimension(:,:), allocatable :: x, start, tmp
        integer(I4), dimension(:), allocatable :: cnt, sline, skind, tmpi
        logical, dimension(:), allocatable :: go
        real(DP), dimension(3) :: t, a1, a2
        real(DP) :: len, ang
        integer(I4) :: ns, nrow, l, i, k, j, fd, npt, off, sub

        nrow=nint(sg%sl_length/ROW)
        ns=0
        allocate(start(3,256), sline(256), skind(256))
        do l=1,sg%nlines
            associate (ln => sg%lines(l))
                len=0.5d0*sg%sl_spacing
                do i=2,ln%n
                    len=len+norm(ln%p(i)%r-ln%p(i-1)%r)
                    if (len < sg%sl_spacing) cycle
                    len=0.d0
                    if (ln%kind(i) /= KIND_PARA .and. ln%kind(i) /= KIND_DIA) cycle
                    t=ln%p(i)%t
                    a1=0.d0
                    a1(minloc(abs(t), 1))=1.d0
                    a1=a1-dot_product(a1, t)*t
                    a1=a1/norm(a1)
                    a2=cross(t, a1)
                    if (ns+RING > size(sline)) then
                        allocate(tmp(3,2*ns+RING))
                        tmp(:,1:ns)=start(:,1:ns)
                        call move_alloc(tmp, start)
                        allocate(tmpi(2*ns+RING))
                        tmpi(1:ns)=sline(1:ns)
                        call move_alloc(tmpi, sline)
                        allocate(tmpi(2*ns+RING))
                        tmpi(1:ns)=skind(1:ns)
                        call move_alloc(tmpi, skind)
                    end if
                    do k=1,RING
                        ang=2.d0*PII*(real(k,DP)-0.5d0)/real(RING,DP)
                        ns=ns+1
                        start(:,ns)=ln%p(i)%r+sg%sl_radius*(cos(ang)*a1+sin(ang)*a2)
                        sline(ns)=l
                        skind(ns)=ln%kind(i)
                    end do
                end do
            end associate
        end do
        sg%nstream=ns

        allocate(pos(3,0:nrow,ns), x(3,ns), cnt(ns), go(ns))
        x=start(:,1:ns)
        pos(:,0,:)=x
        cnt=0
        go=.true.
        do k=1,nrow
            if (.not.any(go)) exit
            do sub=1,2
                call stream_step(sg, mol, xdens, x, 1, SEP_STEP, go)
            end do
            do j=1,ns
                if (.not.go(j)) cycle
                cnt(j)=k
                pos(:,k,j)=x(:,j)
                ! back at its start: closed
                if (k > 5 .and. norm(x(:,j)-pos(:,0,j)) < 1.5d0*ROW) then
                    if (k < nrow) then
                        cnt(j)=k+1
                        pos(:,k+1,j)=pos(:,0,j)
                    end if
                    go(j)=.false.
                end if
            end do
        end do

        npt=sum(cnt(1:ns)+1)
        call getfd(fd)
        open(fd, file=trim(fname), status='unknown')
        write(fd, '(a)') '<?xml version="1.0"?>'
        write(fd, '(a)') '<VTKFile type="PolyData" version="0.1" &
            &byte_order="LittleEndian">'
        write(fd, '(a)') '<PolyData>'
        write(fd, '(a,i0,a,i0,a)') '<Piece NumberOfPoints="', npt, &
            '" NumberOfVerts="0" NumberOfLines="', ns, &
            '" NumberOfStrips="0" NumberOfPolys="0">'
        write(fd, '(a)') '<PointData Scalars="kind">'
        write(fd, '(a)') '<DataArray type="Int32" Name="kind" format="ascii">'
        do j=1,ns
            write(fd, '(30i2)') (skind(j), k=0,cnt(j))
        end do
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '<DataArray type="Int32" Name="line" format="ascii">'
        do j=1,ns
            write(fd, '(15i5)') (sline(j), k=0,cnt(j))
        end do
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '</PointData>'
        write(fd, '(a)') '<Points>'
        write(fd, '(a)') '<DataArray type="Float64" NumberOfComponents="3" &
            &format="ascii">'
        do j=1,ns
            write(fd, '(3f11.5)') pos(:,0:cnt(j),j)
        end do
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '</Points>'
        write(fd, '(a)') '<Lines>'
        write(fd, '(a)') '<DataArray type="Int32" Name="connectivity" &
            &format="ascii">'
        if (npt > 0) write(fd, '(12i8)') (i, i=0,npt-1)
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '<DataArray type="Int32" Name="offsets" format="ascii">'
        off=0
        do j=1,ns
            off=off+cnt(j)+1
            write(fd, '(i8)') off
        end do
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '</Lines>'
        write(fd, '(a)') '</Piece>'
        write(fd, '(a)') '</PolyData>'
        write(fd, '(a)') '</VTKFile>'
        call closefd(fd)
        deallocate(pos, x, cnt, go, start, sline, skind)
    end subroutine

    ! Domains of the current density on a grid along x, y and z. The
    ! streamline through each grid point is followed until it comes back to
    ! the point. A closed streamline has a sense of circulation about the
    ! field (tropicity 1 diatropic, -1 paratropic), and the true stagnation
    ! line that passes through it (closed lines and lines through the whole
    ! region) is the vortex it belongs to. 0 where the streamline does not
    ! close within dom_length or no such line passes through it.
    subroutine vortex_domains(sg, mol, xdens, fname)
        type(stag_t) :: sg
        type(molecule_t) :: mol
        type(dens_t) :: xdens
        character(*), intent(in) :: fname

        integer(I4), parameter :: BATCH = 4096
        real(DP), parameter :: ROW = 4.d0*SEP_STEP
        integer(I4), dimension(:), allocatable :: vortex, trop, gid, cnt
        real(DP), dimension(:,:,:), allocatable :: pos
        real(DP), dimension(:,:), allocatable :: pts, f, x
        real(DP), dimension(:), allocatable :: rho
        logical, dimension(:), allocatable :: go, closed
        real(DP), dimension(3) :: lo, hi, d, c, area, p0, p1
        real(DP) :: ext, cross_at, best
        integer(I4), dimension(3) :: ng
        integer(I4) :: i, j, k, n, nrow, q, nb, b0, m, l, s, link, fd, sub, k2
        logical :: hit

        ! the box around the cylinder of the region
        do i=1,3
            ! the cylinder, not its corners, bounds the box along an axis
            ext=sg%radius*sqrt(max(0.d0, 1.d0-sg%e(3,i)**2))+sg%zmax*abs(sg%e(3,i))
            lo(i)=sg%centre(i)-ext
            hi(i)=sg%centre(i)+ext
        end do
        ng=int((hi-lo)/sg%dom_spacing)+1
        ! centred in the box
        lo=0.5d0*(lo+hi)-0.5d0*real(ng-1,DP)*sg%dom_spacing
        n=ng(1)*ng(2)*ng(3)
        allocate(pts(3,n), f(3,n), rho(n), vortex(n), trop(n), gid(n))
        do k=1,ng(3)
            do j=1,ng(2)
                do i=1,ng(1)
                    pts(:,i+(j-1)*ng(1)+(k-1)*ng(1)*ng(2))=lo+ &
                        real((/i-1, j-1, k-1/),DP)*sg%dom_spacing
                end do
            end do
        end do
        call jfield(sg, mol, xdens, pts, f, rho)
        vortex=0
        trop=0
        m=0
        do q=1,n
            d=matmul(sg%e, pts(:,q)-sg%centre)
            if (abs(d(3)) > sg%zmax .or. sqrt(d(1)**2+d(2)**2) > sg%radius) cycle
            if (rho(q) <= sg%rho_min) cycle
            m=m+1
            gid(m)=q
        end do
        sg%ndomain=(/m, 0, 0/)

        nrow=nint(sg%dom_length/ROW)
        nb=min(BATCH, max(m, 1))
        allocate(pos(3,0:nrow,nb), x(3,nb), cnt(nb), go(nb), closed(nb))
        do b0=1,m,BATCH
            nb=min(BATCH, m-b0+1)
            do j=1,nb
                x(:,j)=pts(:,gid(b0+j-1))
            end do
            pos(:,0,1:nb)=x(:,1:nb)
            cnt(1:nb)=0
            go(1:nb)=.true.
            closed(1:nb)=.false.
            do k=1,nrow
                if (.not.any(go(1:nb))) exit
                do sub=1,4
                    call stream_step(sg, mol, xdens, x(:,1:nb), 1, SEP_STEP, &
                        go(1:nb))
                end do
                do j=1,nb
                    if (.not.go(j)) cycle
                    cnt(j)=k
                    pos(:,k,j)=x(:,j)
                    if (k > 3 .and. norm(x(:,j)-pos(:,0,j)) < ROW) then
                        closed(j)=.true.
                        go(j)=.false.
                    end if
                end do
            end do
            !$omp parallel do default(shared) schedule(dynamic,16) &
            !$omp private(j, q, c, area, k, k2, link, l, s, p0, p1, hit, cross_at, best)
            do j=1,nb
                if (.not.closed(j)) cycle
                q=gid(b0+j-1)
                c=sum(pos(:,0:cnt(j),j), 2)/real(cnt(j)+1,DP)
                area=0.d0
                do k=0,cnt(j)
                    k2=mod(k+1, cnt(j)+1)
                    area=area+0.5d0*cross(pos(:,k,j)-c, pos(:,k2,j)-c)
                end do
                ! the current of an atom in a field runs around the field
                ! in the positive sense
                trop(q)=merge(1, -1, dot_product(area, sg%e(3,:)) > 0.d0)
                ! the true line that passes through the fan of the loop
                best=-1.d0
                do l=1,sg%nlines
                    if (sg%lines(l)%strength == 0) cycle
                    link=0
                    do s=1,sg%lines(l)%n-1+merge(1, 0, sg%lines(l)%closed)
                        p0=sg%lines(l)%p(s)%r
                        p1=sg%lines(l)%p(mod(s, sg%lines(l)%n)+1)%r
                        do k=0,cnt(j)
                            k2=mod(k+1, cnt(j)+1)
                            call segment_triangle(p0, p1, c, pos(:,k,j), &
                                pos(:,k2,j), hit, cross_at)
                            if (hit) link=link+merge(1, -1, cross_at > 0.d0)
                        end do
                    end do
                    ! of several lines, the one with the largest strength
                    if (link /= 0 .and. abs(sg%lines(l)%flux(1)) > best) then
                        vortex(q)=l
                        best=abs(sg%lines(l)%flux(1))
                    end if
                end do
            end do
            !$omp end parallel do
        end do
        sg%ndomain(2)=count(trop /= 0)
        sg%ndomain(3)=count(vortex /= 0)

        call getfd(fd)
        open(fd, file=trim(fname), status='unknown')
        write(fd, '(a)') '<?xml version="1.0"?>'
        write(fd, '(a)') '<VTKFile type="ImageData" version="0.1" &
            &byte_order="LittleEndian">'
        write(fd, '(a,6i6,a,3f14.8,a,3f12.8,a)') '<ImageData WholeExtent="', &
            0, ng(1)-1, 0, ng(2)-1, 0, ng(3)-1, '" Origin="', lo, &
            '" Spacing="', (sg%dom_spacing, i=1,3), '">'
        write(fd, '(a,6i6,a)') '<Piece Extent="', 0, ng(1)-1, 0, ng(2)-1, 0, &
            ng(3)-1, '">'
        write(fd, '(a)') '<PointData Scalars="tropicity">'
        write(fd, '(a)') '<DataArray type="Int32" Name="tropicity" format="ascii">'
        write(fd, '(30i3)') trop
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '<DataArray type="Int32" Name="vortex" format="ascii">'
        write(fd, '(20i5)') vortex
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '<DataArray type="Float64" Name="electron_density" &
            &format="ascii">'
        write(fd, '(6es12.4)') rho
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '</PointData>'
        write(fd, '(a)') '</Piece>'
        write(fd, '(a)') '</ImageData>'
        write(fd, '(a)') '</VTKFile>'
        call closefd(fd)
        deallocate(pts, f, rho, vortex, trop, gid, pos, x, cnt, go, closed)
    end subroutine

    ! Does the segment p0-p1 pass through the triangle a, b, c? cross_at is
    ! the component of the segment along the normal of the triangle.
    subroutine segment_triangle(p0, p1, a, b, c, hit, cross_at)
        real(DP), dimension(3), intent(in) :: p0, p1, a, b, c
        logical, intent(out) :: hit
        real(DP), intent(out) :: cross_at

        real(DP), dimension(3) :: nrm, e1, e2, d, pv, tv, qv
        real(DP) :: det, u, v, t

        hit=.false.
        e1=b-a
        e2=c-a
        d=p1-p0
        nrm=cross(e1, e2)
        cross_at=dot_product(d, nrm)
        pv=cross(d, e2)
        det=dot_product(e1, pv)
        if (abs(det) < 1.d-14) return
        tv=p0-a
        u=dot_product(tv, pv)/det
        if (u < 0.d0 .or. u > 1.d0) return
        qv=cross(tv, e1)
        v=dot_product(d, qv)/det
        if (v < 0.d0 .or. u+v > 1.d0) return
        t=dot_product(e2, qv)/det
        hit=t >= 0.d0 .and. t < 1.d0
    end subroutine

! ------------------------------------------------------- current strengths

    ! The current that circulates around a true stagnation line is the flux
    ! of the current density through a surface that ends on the line. For a
    ! closed line this is the surface spanned by the line (a fan from its
    ! centroid). For an open line that leaves the region at both ends it is
    ! the surface swept by moving the line normal to the field, away from
    ! the centre of the region, until the density has died off; the surface
    ! on the opposite side is integrated as well, and the two add up to
    ! zero as far as the current is conserved. The sign for an open line is
    ! that of GIMIC's integration planes: positive for a diatropic current
    ! around the line.
    subroutine line_strength(sg, mol, xdens, ln)
        type(stag_t) :: sg
        type(molecule_t) :: mol
        type(dens_t) :: xdens
        type(line_t) :: ln

        ! width of a panel of the quadrature (bohr), its nodes and weights,
        ! how far an open line is continued beyond the region
        real(DP), parameter :: PANEL = 0.15d0, BEYOND = 4.d0
        real(DP), dimension(3), parameter :: GX = (/0.1127016653792583d0, &
            0.5d0, 0.8872983346207417d0/), GW = (/5.d0/18.d0, 4.d0/9.d0, &
            5.d0/18.d0/)
        real(DP), dimension(:,:), allocatable :: q, r, w, f
        real(DP), dimension(:), allocatable :: rho
        real(DP), dimension(3) :: c, d, a, seg, mid, perp, b, area
        real(DP) :: far, tmax, qd, q2, t, val, piece, sgn
        integer(I4) :: nq, i, j, k, m, np, n, side, g

        ln%strength=0
        if (.not.ln%true_line .or. ln%n < 3) return
        b=sg%e(3,:)
        if (ln%closed) then
            ! the points once round
            nq=ln%n
            if (norm(ln%p(ln%n)%r-ln%p(1)%r) > SAME) nq=nq+1
            allocate(q(3,nq))
            do i=1,ln%n
                q(:,i)=ln%p(i)%r
            end do
            q(:,nq)=q(:,1)
            c=sum(q(:,1:nq-1), 2)/real(nq-1,DP)
            n=0
            do i=1,nq-1
                mid=0.5d0*(q(:,i)+q(:,i+1))
                n=n+3*(int(norm(mid-c)/PANEL)+1)
            end do
            allocate(r(3,n), w(3,n), f(3,n), rho(n))
            n=0
            do i=1,nq-1
                mid=0.5d0*(q(:,i)+q(:,i+1))
                seg=q(:,i+1)-q(:,i)
                np=int(norm(mid-c)/PANEL)+1
                area=cross(mid-c, seg)
                do j=1,np
                    do k=1,3
                        t=(real(j-1,DP)+GX(k))/real(np,DP)
                        n=n+1
                        r(:,n)=c+t*(mid-c)
                        w(:,n)=area*t*GW(k)/real(np,DP)
                    end do
                end do
            end do
            call jfield(sg, mol, xdens, r, f, rho)
            ln%flux=0.d0
            do m=1,n
                val=dot_product(matmul(transpose(sg%e), f(:,m)), w(:,m))
                ln%flux(1)=ln%flux(1)+val
                if (val > 0.d0) ln%flux(2)=ln%flux(2)+val
                if (val < 0.d0) ln%flux(3)=ln%flux(3)+val
            end do
            ! the normal that makes the net flux positive
            area=0.d0
            do i=1,nq-1
                area=area+0.5d0*cross(q(:,i)-c, q(:,i+1)-c)
            end do
            if (ln%flux(1) < 0.d0) then
                area=-area
                ln%flux=(/-ln%flux(1), -ln%flux(3), -ln%flux(2)/)
            end if
            ln%fdir=area/max(norm(area), 1.d-12)
            ln%strength=1
            deallocate(q, r, w, f, rho)
            return
        end if

        if (any(ln%ends /= END_LEFT)) return
        ! the line, continued straight at both ends
        nq=ln%n+2
        allocate(q(3,nq))
        do i=1,ln%n
            q(:,i+1)=ln%p(i)%r
        end do
        a=q(:,2)-q(:,3)
        q(:,1)=q(:,2)+BEYOND*a/norm(a)
        a=q(:,nq-1)-q(:,nq-2)
        q(:,nq)=q(:,nq-1)+BEYOND*a/norm(a)
        sgn=sign(1.d0, dot_product(q(:,nq)-q(:,1), b))
        ! the direction of the surface
        if (sg%has_direction) then
            d=sg%direction
        else
            c=sum(q(:,2:nq-1), 2)/real(nq-2,DP)-sg%centre
            d=c-dot_product(c, b)*b
            if (norm(d) < 0.05d0) then
                d=sg%e(1,:)
            else
                d=d/norm(d)
            end if
        end if
        far=sg%radius+BEYOND
        do side=1,2
            if (side == 2) d=-d
            ! the continuations are cut into pieces as long as the others
            piece=DS_MAX
            n=0
            do i=1,nq-1
                m=int(norm(q(:,i+1)-q(:,i))/piece)+1
                n=n+m*3*(int(2.d0*far/PANEL)+1)
            end do
            allocate(r(3,n), w(3,n), f(3,n), rho(n))
            n=0
            do i=1,nq-1
                m=int(norm(q(:,i+1)-q(:,i))/piece)+1
                seg=(q(:,i+1)-q(:,i))/real(m,DP)
                do np=1,m
                    mid=q(:,i)+(real(np,DP)-0.5d0)*seg
                    ! where the surface leaves the cylinder of radius far
                    perp=mid-sg%centre
                    perp=perp-dot_product(perp, b)*b
                    qd=dot_product(perp, d)
                    q2=dot_product(perp, perp)
                    if (q2 >= far**2) cycle
                    tmax=-qd+sqrt(qd**2+far**2-q2)
                    area=sgn*cross(seg, d)
                    k=int(tmax/PANEL)+1
                    do j=1,k
                        do g=1,3
                            t=tmax*(real(j-1,DP)+GX(g))/real(k,DP)
                            n=n+1
                            r(:,n)=mid+t*d
                            w(:,n)=area*tmax*GW(g)/real(k,DP)
                        end do
                    end do
                end do
            end do
            call jfield(sg, mol, xdens, r(:,1:n), f(:,1:n), rho(1:n))
            a=0.d0
            do m=1,n
                val=dot_product(matmul(transpose(sg%e), f(:,m)), w(:,m))
                a(1)=a(1)+val
                if (val > 0.d0) a(2)=a(2)+val
                if (val < 0.d0) a(3)=a(3)+val
            end do
            if (side == 1) then
                ln%flux=a
                ln%fdir=d
            else
                ! with the normal turned as well, the same current
                ln%flux_opposite=a
            end if
            deallocate(r, w, f, rho)
        end do
        ln%strength=2
        deallocate(q)
    end subroutine

    function kind_name(kind) result(name)
        integer(I4), intent(in) :: kind
        character(10) :: name

        select case (kind)
            case (KIND_PARA)
                name='paratropic'
            case (KIND_DIA)
                name='diatropic'
            case (KIND_SADDLE)
                name='saddle'
            case default
                name='undefined'
        end select
    end function

    function end_name(ending) result(name)
        integer(I4), intent(in) :: ending
        character(11) :: name

        select case (ending)
            case (END_LEFT)
                name='left region'
            case (END_CLOSED)
                name='closed'
            case (END_JOINED)
                name='joined'
            case (END_FAILED)
                name='step failed'
            case default
                name='too long'
        end select
    end function

    subroutine report(sg, planes)
        type(stag_t) :: sg
        type(plane_t), dimension(:), intent(in) :: planes

        integer(I4) :: fd, i, l, k, nk, ntrue, nzero, nbad
        real(DP) :: length, zlo, zhi, z
        real(DP), dimension(3) :: d
        character(64) :: types
        character(12) :: part
        character(3) :: yesno

        call getfd(fd)
        open(fd, file='stagnation.txt', status='unknown')
        write(fd, '(a)') '# Lines on which the current density is parallel to &
            &the magnetic field (calc=stagnation)'
        write(fd, '(a)') '# bohr, ' // trim(current_unit) // ' per bohr^2; &
            &positions relative to the centre, along e1, e2 and the field'
        write(fd, '(a,3f14.8)') 'centre ', sg%centre
        write(fd, '(a,3f14.8)') 'e1     ', sg%e(1,:)
        write(fd, '(a,3f14.8)') 'e2     ', sg%e(2,:)
        write(fd, '(a,3f14.8)') 'field  ', sg%e(3,:)
        write(fd, '(a,2f10.4)') 'region ', sg%radius, sg%zmax
        write(fd, *)
        write(fd, '(a)') '# Planes normal to the field. Vortices and saddle &
            &points where the traced lines cross the plane;'
        write(fd, '(a)') '# their difference must equal the winding number of &
            &the current on the boundary circle,'
        write(fd, '(a)') '# less the index of the zeros dropped in the tail &
            &of the density.'
        write(fd, '(a)') '#  height  vortices  saddles  expected  check     &
            &grid step  on the grid  dropped'
        nbad=0
        do i=1,size(planes)
            if (.not.planes(i)%ok) nbad=nbad+1
            write(fd, '(a,f7.2,2i9,f10.2,2x,a8,f10.4,i7,i5,i8)') 'plane ', &
                planes(i)%z, planes(i)%vortices, planes(i)%saddles, &
                planes(i)%expected, merge('OK      ', 'MISMATCH', planes(i)%ok), &
                planes(i)%step, planes(i)%grid_vortices, planes(i)%grid_saddles, &
                planes(i)%in_tail
        end do
        write(fd, *)
        write(fd, '(a)') '#     points  length  ends                      &
            &lowest highest  max|J_par|  true  types (points)'
        ntrue=0
        nzero=0
        do l=1,sg%nlines
            associate (ln => sg%lines(l))
                length=0.d0
                zlo=huge(1.d0)
                zhi=-huge(1.d0)
                do i=1,ln%n
                    if (i > 1) length=length+norm(ln%p(i)%r-ln%p(i-1)%r)
                    z=dot_product(ln%p(i)%r-sg%centre, sg%e(3,:))
                    zlo=min(zlo, z)
                    zhi=max(zhi, z)
                end do
                types=''
                do k=KIND_PARA,KIND_UNDEF
                    nk=count(ln%kind == k)
                    if (nk == 0) cycle
                    write(part, '(i0)') nk
                    types=trim(types) // ' ' // trim(kind_name(k)) // ' ' // &
                        trim(part)
                end do
                yesno='no'
                if (ln%true_line) then
                    yesno='yes'
                    ntrue=ntrue+1
                end if
                nzero=nzero+ln%nzero
                write(fd, '(a,i4,i7,f8.2,2x,a,a,a,f8.2,f8.2,es12.2,2x,a3,2x,a,a)') &
                    'line ', l, ln%n, length, end_name(ln%ends(1)), ' / ', &
                    end_name(ln%ends(2)), zlo, zhi, &
                    maxval(abs(ln%p(1:ln%n)%f(3))), yesno, trim(adjustl(types)), &
                    trim(merge('  (found from a plane containing B)', &
                    '                                   ', ln%vertical))
            end associate
        end do
        if (sg%strengths) then
            write(fd, *)
            write(fd, '(a)') '# Current strengths (' // trim(current_unit) // &
                '): the flux of the current density through a surface that &
                &ends on a true stagnation line.'
            write(fd, '(a)') '# loop: through the closed line, normal as given. &
                &open: through the surface from the line in the direction given,'
            write(fd, '(a)') '# positive for a diatropic current around the &
                &line; "opposite" is the same current seen through the surface &
                &on the other side, and'
            write(fd, '(a)') '# "leak" their difference, which vanishes for a &
                &conserved current.'
            write(fd, '(a)') '#        line  kind       net  positive  negative   &
                &direction or normal           opposite      leak'
            do l=1,sg%nlines
                associate (ln => sg%lines(l))
                    if (ln%strength == 1) then
                        write(fd, '(a,i4,2x,a,3f10.4,3x,3f8.4)') 'strength ', l, &
                            'loop', ln%flux, ln%fdir
                    else if (ln%strength == 2) then
                        write(fd, '(a,i4,2x,a,3f10.4,3x,3f8.4,2f10.4)') &
                            'strength ', l, 'open', ln%flux, ln%fdir, &
                            ln%flux_opposite(1), ln%flux(1)-ln%flux_opposite(1)
                    end if
                end associate
            end do
        end if
        if (sg%separatrices) then
            write(fd, *)
            write(fd, '(a)') '# Separatrix surfaces (separatrix.vtp): the &
                &streamlines that leave (manifold 1) or reach (manifold -1) &
                &the saddle parts of the'
            write(fd, '(a,f6.2,a)') '# true stagnation lines, followed for ', &
                sg%sep_length, ' bohr or to the edge of the region.'
            write(fd, '(a,2es10.2)') '# Component of the current normal to &
                &the triangles over its length, beyond 0.05 bohr from the &
                &line: mean, and share of the triangles where it is above 0.1: ', &
                sg%sep_quality
            write(fd, '(a)') '#          line  points        streamlines  triangles'
            do l=1,sg%nsep
                write(fd, '(a,i4,2x,i5,a,i5,2i12)') 'separatrix ', sg%sep(1,l), &
                    sg%sep(2,l), ' -', sg%sep(3,l), sg%sep(4,l), sg%sep(5,l)
            end do
        end if
        write(fd, *)
        write(fd, '(a)') '# True stagnation points on the lines that are not &
            &true stagnation lines:'
        write(fd, '(a)') '#    line  position                       rank  &
            &signature  eigenvalues (real, imaginary)                    div J'
        do l=1,sg%nlines
            associate (ln => sg%lines(l))
                do k=1,ln%nzero
                    d=matmul(sg%e, ln%zero(k)%r-sg%centre)
                    write(fd, '(a,i4,3f10.4,i6,i8,3x,3(f9.4,f8.4),es11.2)') &
                        'zero ', l, d, ln%zero(k)%rank, ln%zero(k)%signature, &
                        (ln%zero(k)%wr(i), ln%zero(k)%wi(i), i=1,3), ln%zero(k)%div
                end do
            end associate
        end do
        call closefd(fd)

        call nl
        write(str_g, '(i0,a,i0,a,i0,a)') sg%nlines, ' lines, ', ntrue, &
            ' of them true stagnation lines; ', nzero, &
            ' isolated stagnation points on the others'
        call msg_out(str_g)
        if (sg%separatrices) then
            write(str_g, '(i0,a,i0,a)') sum(sg%sep(4,1:sg%nsep)), &
                ' streamlines on the separatrix surfaces of ', sg%nsep, &
                ' saddle parts of true stagnation lines (separatrix.vtp)'
            call msg_out(str_g)
        end if
        if (sg%streamlines) then
            write(str_g, '(i0,a)') sg%nstream, &
                ' streamlines around the vortex lines (streamlines.vtp)'
            call msg_out(str_g)
        end if
        if (sg%domains) then
            write(str_g, '(a,i0,a,i0,a,i0,a)') 'Domains (domains.vti): of ', &
                sg%ndomain(1), ' grid points in the region ', sg%ndomain(2), &
                ' have a closed streamline, ', sg%ndomain(3), &
                ' of them around a true stagnation line'
            call msg_out(str_g)
        end if
        write(str_g, '(a,4f8.1)') 'Wall time (s) of seeding and tracing, &
            &stagnation points, strengths, index count:', sg%seconds(1:4)
        call msg_out(str_g)
        write(str_g, '(a,3f8.1)') 'Wall time (s) of separatrices, &
            &streamlines, domains:', sg%seconds(5:7)
        call msg_out(str_g)
        write(str_g, '(i0,a)') sg%neval, ' evaluations of the current density'
        call msg_out(str_g)
        if (nbad == 0) then
            call msg_out('The index count closes in every plane normal to the &
                &field.')
        else
            write(str_g, '(a,i0,a)') 'The index count does not close in ', nbad, &
                ' planes: lines are missing (see stagnation.txt).'
            call msg_warn(str_g)
        end if
        if (any((/(any(sg%lines(l)%ends == END_FAILED), l=1,sg%nlines)/))) then
            call msg_info('Some lines end where the tracing step failed, &
                &typically where lines meet.')
        end if
        call msg_out('Written to stagnation.txt, stagnation.vtp and &
            &stagnation_points.vtp; the molecule to mol-bohr.cml (bohr)')
        call nl
    end subroutine

    subroutine write_lines_vtp(sg, fname)
        type(stag_t) :: sg
        character(*), intent(in) :: fname

        integer(I4) :: fd, l, i, npts, off

        npts=sum(sg%lines(1:sg%nlines)%n)
        call getfd(fd)
        open(fd, file=trim(fname), status='unknown')
        write(fd, '(a)') '<?xml version="1.0"?>'
        write(fd, '(a)') '<VTKFile type="PolyData" version="0.1" &
            &byte_order="LittleEndian">'
        write(fd, '(a)') '<PolyData>'
        write(fd, '(a,i0,a,i0,a)') '<Piece NumberOfPoints="', npts, &
            '" NumberOfVerts="0" NumberOfLines="', sg%nlines, &
            '" NumberOfStrips="0" NumberOfPolys="0">'
        write(fd, '(a)') '<PointData Scalars="kind">'
        write(fd, '(a)') '<DataArray type="Int32" Name="kind" format="ascii">'
        do l=1,sg%nlines
            write(fd, '(20i2)') sg%lines(l)%kind
        end do
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '<DataArray type="Int32" Name="line" format="ascii">'
        do l=1,sg%nlines
            write(fd, '(12i6)') (l, i=1,sg%lines(l)%n)
        end do
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '<DataArray type="Int32" Name="true_stagnation_line" &
            &format="ascii">'
        do l=1,sg%nlines
            write(fd, '(20i2)') (merge(1, 0, sg%lines(l)%true_line), &
                i=1,sg%lines(l)%n)
        end do
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '<DataArray type="Float64" Name="J_along_B" &
            &format="ascii">'
        do l=1,sg%nlines
            write(fd, '(4es16.7)') sg%lines(l)%p(1:sg%lines(l)%n)%f(3)
        end do
        write(fd, '(a)') '</DataArray>'
        ! the current strength of the line, zero where none was computed,
        ! and its magnitude for tubes of varying thickness
        write(fd, '(a)') '<DataArray type="Float64" Name="strength" &
            &format="ascii">'
        do l=1,sg%nlines
            write(fd, '(8f10.4)') (merge(sg%lines(l)%flux(1), 0.d0, &
                sg%lines(l)%strength /= 0), i=1,sg%lines(l)%n)
        end do
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '<DataArray type="Float64" Name="strength_magnitude" &
            &format="ascii">'
        do l=1,sg%nlines
            write(fd, '(8f10.4)') (merge(abs(sg%lines(l)%flux(1)), 0.d0, &
                sg%lines(l)%strength /= 0), i=1,sg%lines(l)%n)
        end do
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '<DataArray type="Float64" Name="div_J" format="ascii">'
        do l=1,sg%nlines
            write(fd, '(4es16.7)') (divergence(sg, sg%lines(l)%p(i)%g), &
                i=1,sg%lines(l)%n)
        end do
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '<DataArray type="Float64" Name="tilt_deg" &
            &format="ascii">'
        do l=1,sg%nlines
            write(fd, '(4es16.7)') (acos(min(1.d0, abs(dot_product( &
                sg%lines(l)%p(i)%t, sg%e(3,:)))))*180.d0/PII, i=1,sg%lines(l)%n)
        end do
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '<DataArray type="Float64" Name="electron_density" &
            &format="ascii">'
        do l=1,sg%nlines
            write(fd, '(4es16.7)') sg%lines(l)%p(1:sg%lines(l)%n)%rho
        end do
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '</PointData>'
        write(fd, '(a)') '<Points>'
        write(fd, '(a)') '<DataArray type="Float64" NumberOfComponents="3" &
            &format="ascii">'
        do l=1,sg%nlines
            do i=1,sg%lines(l)%n
                write(fd, '(3f16.9)') sg%lines(l)%p(i)%r
            end do
        end do
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '</Points>'
        write(fd, '(a)') '<Lines>'
        write(fd, '(a)') '<DataArray type="Int32" Name="connectivity" &
            &format="ascii">'
        write(fd, '(12i8)') (i, i=0,npts-1)
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '<DataArray type="Int32" Name="offsets" format="ascii">'
        off=0
        do l=1,sg%nlines
            off=off+sg%lines(l)%n
            write(fd, '(i8)') off
        end do
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '</Lines>'
        write(fd, '(a)') '</Piece>'
        write(fd, '(a)') '</PolyData>'
        write(fd, '(a)') '</VTKFile>'
        call closefd(fd)
    end subroutine

    subroutine write_points_vtp(sg, fname)
        type(stag_t) :: sg
        character(*), intent(in) :: fname

        integer(I4) :: fd, l, k, i, n

        n=sum(sg%lines(1:sg%nlines)%nzero)
        call getfd(fd)
        open(fd, file=trim(fname), status='unknown')
        write(fd, '(a)') '<?xml version="1.0"?>'
        write(fd, '(a)') '<VTKFile type="PolyData" version="0.1" &
            &byte_order="LittleEndian">'
        write(fd, '(a)') '<PolyData>'
        write(fd, '(a,i0,a,i0,a)') '<Piece NumberOfPoints="', n, &
            '" NumberOfVerts="', n, '" NumberOfLines="0" NumberOfStrips="0" &
            &NumberOfPolys="0">'
        write(fd, '(a)') '<PointData>'
        write(fd, '(a)') '<DataArray type="Int32" Name="rank" format="ascii">'
        do l=1,sg%nlines
            if (sg%lines(l)%nzero > 0) write(fd, '(20i3)') &
                sg%lines(l)%zero(1:sg%lines(l)%nzero)%rank
        end do
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '<DataArray type="Int32" Name="signature" &
            &format="ascii">'
        do l=1,sg%nlines
            if (sg%lines(l)%nzero > 0) write(fd, '(20i3)') &
                sg%lines(l)%zero(1:sg%lines(l)%nzero)%signature
        end do
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '<DataArray type="Int32" Name="flow_along_axis" &
            &format="ascii">'
        do l=1,sg%nlines
            if (sg%lines(l)%nzero > 0) write(fd, '(20i3)') &
                sg%lines(l)%zero(1:sg%lines(l)%nzero)%flow
        end do
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '<DataArray type="Int32" Name="focus" format="ascii">'
        do l=1,sg%nlines
            if (sg%lines(l)%nzero > 0) write(fd, '(20i3)') &
                sg%lines(l)%zero(1:sg%lines(l)%nzero)%focus
        end do
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '<DataArray type="Float64" Name="axis" &
            &NumberOfComponents="3" format="ascii">'
        do l=1,sg%nlines
            do k=1,sg%lines(l)%nzero
                write(fd, '(3f12.6)') sg%lines(l)%zero(k)%axis
            end do
        end do
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '</PointData>'
        write(fd, '(a)') '<Points>'
        write(fd, '(a)') '<DataArray type="Float64" NumberOfComponents="3" &
            &format="ascii">'
        do l=1,sg%nlines
            do k=1,sg%lines(l)%nzero
                write(fd, '(3f16.9)') sg%lines(l)%zero(k)%r
            end do
        end do
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '</Points>'
        write(fd, '(a)') '<Verts>'
        write(fd, '(a)') '<DataArray type="Int32" Name="connectivity" &
            &format="ascii">'
        if (n > 0) write(fd, '(12i8)') (i, i=0,n-1)
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '<DataArray type="Int32" Name="offsets" format="ascii">'
        if (n > 0) write(fd, '(12i8)') (i, i=1,n)
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '</Verts>'
        write(fd, '(a)') '</Piece>'
        write(fd, '(a)') '</PolyData>'
        write(fd, '(a)') '</VTKFile>'
        call closefd(fd)
    end subroutine

    ! The molecule in CML with the coordinates in bohr, the unit of the vtp
    ! files, for the CML reader of ParaView (as gimic-prepare writes it for
    ! the other calculations). Bonds: atoms closer than 1.25 times the sum of
    ! their covalent radii, all written as single bonds.
    subroutine write_cml(mol, fname)
        type(molecule_t) :: mol
        character(*), intent(in) :: fname

        type(atom_t), pointer :: atom
        real(DP), dimension(:,:), allocatable :: xyz
        real(DP), dimension(:), allocatable :: rad
        character(2), dimension(:), allocatable :: sym
        character(2) :: s
        character(16), dimension(3) :: num
        integer(I4) :: fd, i, j, n, c

        n=get_natoms(mol)
        allocate(xyz(3,n), rad(n), sym(n))
        do i=1,n
            call get_atom(mol, i, atom)
            call get_coord(atom, xyz(:,i))
            call get_symbol(atom, s)
            s=adjustl(s)
            c=iachar(s(1:1))
            if (c >= iachar('a') .and. c <= iachar('z')) s(1:1)=achar(c-32)
            c=iachar(s(2:2))
            if (c >= iachar('A') .and. c <= iachar('Z')) s(2:2)=achar(c+32)
            sym(i)=s
            rad(i)=covalent_radius(s)
        end do
        call getfd(fd)
        open(fd, file=trim(fname), status='unknown')
        write(fd, '(a)') '<?xml version="1.0"?>'
        write(fd, '(a)') '<molecule xmlns="http://www.xml-cml.org/schema">'
        write(fd, '(a)') ' <atomArray>'
        do i=1,n
            do j=1,3
                write(num(j), '(f16.8)') xyz(j,i)
            end do
            write(fd, '(a,i0,9a)') '  <atom id="a', i, '" elementType="', &
                trim(sym(i)), '" x3="', trim(adjustl(num(1))), '" y3="', &
                trim(adjustl(num(2))), '" z3="', trim(adjustl(num(3))), '"/>'
        end do
        write(fd, '(a)') ' </atomArray>'
        write(fd, '(a)') ' <bondArray>'
        do i=1,n
            do j=i+1,n
                if (norm(xyz(:,i)-xyz(:,j)) < 1.25d0*(rad(i)+rad(j))) &
                    write(fd, '(a,i0,a,i0,a)') '  <bond atomRefs2="a', i, ' a', &
                    j, '" order="1"/>'
            end do
        end do
        write(fd, '(a)') ' </bondArray>'
        write(fd, '(a)') '</molecule>'
        call closefd(fd)
        deallocate(xyz, rad, sym)
    end subroutine

    ! covalent radius in bohr (Cordero et al. 2008, rounded); 1.5 A for the
    ! elements not listed
    function covalent_radius(s) result(r)
        character(2), intent(in) :: s
        real(DP) :: r

        character(2), dimension(36), parameter :: el = (/ &
            'H ', 'He', 'Li', 'Be', 'B ', 'C ', 'N ', 'O ', 'F ', 'Ne', &
            'Na', 'Mg', 'Al', 'Si', 'P ', 'S ', 'Cl', 'Ar', 'K ', 'Ca', &
            'Sc', 'Ti', 'V ', 'Cr', 'Mn', 'Fe', 'Co', 'Ni', 'Cu', 'Zn', &
            'Ga', 'Ge', 'As', 'Se', 'Br', 'Kr'/)
        real(DP), dimension(36), parameter :: ang = (/ &
            0.31d0, 0.28d0, 1.28d0, 0.96d0, 0.84d0, 0.76d0, 0.71d0, 0.66d0, &
            0.57d0, 0.58d0, 1.66d0, 1.41d0, 1.21d0, 1.11d0, 1.07d0, 1.05d0, &
            1.02d0, 1.06d0, 2.03d0, 1.76d0, 1.70d0, 1.60d0, 1.53d0, 1.39d0, &
            1.39d0, 1.32d0, 1.26d0, 1.24d0, 1.32d0, 1.22d0, 1.22d0, 1.20d0, &
            1.19d0, 1.20d0, 1.20d0, 1.16d0/)
        integer(I4) :: i

        r=1.5d0
        do i=1,size(el)
            if (el(i) == s) r=ang(i)
        end do
        r=r/0.52917721d0
    end function

    function divergence(sg, g) result(div)
        type(stag_t), intent(in) :: sg
        real(DP), dimension(3,3), intent(in) :: g
        real(DP) :: div

        real(DP), dimension(3,3) :: m

        m=matmul(g, transpose(sg%e))
        div=m(1,1)+m(2,2)+m(3,3)
    end function

! ----------------------------------------------------------- linear algebra

    function cross(a, b) result(c)
        real(DP), dimension(3), intent(in) :: a, b
        real(DP), dimension(3) :: c

        c(1)=a(2)*b(3)-a(3)*b(2)
        c(2)=a(3)*b(1)-a(1)*b(3)
        c(3)=a(1)*b(2)-a(2)*b(1)
    end function

    function norm(a) result(len)
        real(DP), dimension(3), intent(in) :: a
        real(DP) :: len

        len=sqrt(sum(a**2))
    end function

    function det3(a) result(det)
        real(DP), dimension(3,3), intent(in) :: a
        real(DP) :: det

        det=dot_product(a(1,:), cross(a(2,:), a(3,:)))
    end function

    ! a x = rhs by Cramer's rule; regular is false for a singular matrix
    subroutine solve3(a, rhs, x, regular)
        real(DP), dimension(3,3), intent(in) :: a
        real(DP), dimension(3), intent(in) :: rhs
        real(DP), dimension(3), intent(out) :: x
        logical, intent(out) :: regular

        real(DP), dimension(3,3) :: m
        real(DP) :: det
        integer(I4) :: c

        det=det3(a)
        regular=abs(det) > 1.d-14*norm(a(1,:))*norm(a(2,:))*norm(a(3,:))
        x=0.d0
        if (.not.regular) return
        do c=1,3
            m=a
            m(:,c)=rhs
            x(c)=det3(m)/det
        end do
    end subroutine

    ! Eigenvalues (real parts wr, imaginary parts wi) of a real 3x3 matrix
    ! from its characteristic polynomial x^3 - tr x^2 + c2 x - det. One real
    ! root is polished with Newton's method; the other two follow from their
    ! sum and product, so that a root near zero (a zero of rank two) keeps
    ! its relative accuracy.
    subroutine eigenvalues3(a, wr, wi)
        real(DP), dimension(3,3), intent(in) :: a
        real(DP), dimension(3), intent(out) :: wr, wi

        real(DP) :: tr, c2, det, scale, x, p, dp, s, pr, disc, big, x0
        integer(I4) :: it

        wr=0.d0
        wi=0.d0
        scale=maxval(abs(a))
        if (scale <= 0.d0) return
        tr=(a(1,1)+a(2,2)+a(3,3))/scale
        c2=(a(1,1)*a(2,2)-a(1,2)*a(2,1)+a(1,1)*a(3,3)-a(1,3)*a(3,1)+ &
            a(2,2)*a(3,3)-a(2,3)*a(3,2))/scale**2
        det=det3(a)/scale**3
        ! a real root: start outside all roots (they lie within 1+max|coeff|)
        ! on the side where the polynomial has the sign of its value at
        ! infinity, from where Newton's method converges monotonically
        big=1.d0+max(abs(tr), abs(c2), abs(det))
        x0=tr/3.d0
        if (x0**3-tr*x0**2+c2*x0-det > 0.d0) then
            x=-big
        else
            x=big
        end if
        do it=1,200
            p=((x-tr)*x+c2)*x-det
            dp=(3.d0*x-2.d0*tr)*x+c2
            if (dp == 0.d0) exit
            if (abs(p/dp) <= 1.d-16*max(abs(x), 1.d-300)) exit
            x=x-p/dp
        end do
        ! the other two: sum s and product pr
        s=tr-x
        pr=c2-x*s
        disc=0.25d0*s**2-pr
        wr(1)=x
        if (disc >= 0.d0) then
            wr(2)=0.5d0*s+sign(sqrt(disc), s)
            if (wr(2) /= 0.d0) then
                wr(3)=pr/wr(2)
            else
                wr(3)=0.d0
            end if
        else
            wr(2)=0.5d0*s
            wr(3)=0.5d0*s
            wi(2)=sqrt(-disc)
            wi(3)=-sqrt(-disc)
        end if
        ! the smallest root from the determinant, if it is real and alone
        if (disc >= 0.d0) then
            if (abs(wr(1)) < 1.d-3*min(abs(wr(2)), abs(wr(3)))) &
                wr(1)=det/(wr(2)*wr(3))
            if (abs(wr(3)) < 1.d-3*min(abs(wr(1)), abs(wr(2)))) &
                wr(3)=det/(wr(1)*wr(2))
        else if (abs(wr(1)) < 1.d-3*sqrt(pr)) then
            wr(1)=det/pr
        end if
        wr=wr*scale
        wi=wi*scale
    end subroutine

end module

! vim:et:sw=4:ts=4
