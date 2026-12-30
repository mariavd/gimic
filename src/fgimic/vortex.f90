!
! Vortex origin for the placement of integration planes (calc=vortex).
!
! The current strength through a half plane that contains the field direction
! depends on where the plane starts. Let K be the current density integrated
! along the field,
!
!   K(u,v) = int J(S + u e1 + v e2 + h b) dh,
!
! with b the unit vector of the field and e1, e2 two unit vectors
! perpendicular to it. K is a two-dimensional vector field in the plane
! perpendicular to the field, and it is divergence free when J is. Moving the
! inner edge of a half plane by dP changes the strength through it by
! (b x dP).K, so the strength is stationary where K = 0. For a ring current
! that point is the centre of the vortex of K: the vortex origin, where an
! integration plane has to start to collect the whole ring current, and
! around which the strength varies only to second order.
!
! This is not the stagnation line of the current density itself, which is a
! curve in space that in general is neither straight nor parallel to the
! field. An integration plane has a straight edge along the field, and the
! zero of K is the position of that edge.
!
! The zero is searched with Newton's method from a starting point (the
! centroid of the ring atoms, typically), with the Jacobian of K from central
! differences. The Jacobian classifies the zero: a vortex (complex
! eigenvalues), or a saddle point (negative determinant), which separates two
! vortices and is not a place to start a plane. The sign of its curl along the
! field gives the sense of the vortex. If the first search does not end in a
! vortex, |K| is scanned within the search radius and the search is repeated
! from the minima of the scan, nearest first.
!
module vortex_module
    use globals_module
    use settings_module
    use basis_class
    use dens_class
    use jtensor_class
    use gaussint_module
    use getkw_class
    use teletype_module
    implicit none

    public vortex_search, field_direction
    ! the field-integrated current itself, for calc=streamfunction
    public vortex_t, kfield, field_frame, field_quadrature
    private

    integer(I4), parameter :: ZERO_NONE = 0, ZERO_VORTEX = 1, ZERO_SADDLE = 2, &
        ZERO_NODE = 3
    ! Gauss points per segment along the field
    integer(I4), parameter :: NGAUSS = 5
    ! Newton: step of the central differences, largest step, convergence (bohr)
    real(DP), parameter :: FD_STEP = 1.d-2
    real(DP), parameter :: MAX_STEP = 0.25d0
    real(DP), parameter :: CONV = 1.d-7
    integer(I4), parameter :: MAX_ITER = 60
    ! points along each direction of the scan, from -radius to radius
    integer(I4), parameter :: NSCAN = 21

    type vortex_t
        real(DP), dimension(3) :: start, b, e1, e2
        real(DP) :: radius
        ! quadrature along the field: heights relative to the start, weights
        real(DP), dimension(:), allocatable :: h, w
    end type

contains

    subroutine vortex_search(input, mol, xdens)
        type(getkw_t) :: input
        type(molecule_t) :: mol
        type(dens_t) :: xdens

        type(vortex_t) :: vx
        real(DP), dimension(2) :: p, k0, k, p_first
        real(DP), dimension(2,2) :: jac, jac_first
        real(DP), dimension(3) :: origin
        integer(I4) :: kind, kind_first, fd
        logical :: ok, ok_first, scanned

        call msg_out('Searching for the vortex origin')
        call msg_out('*****************************************')
        call setup(vx, input, mol)
        if (settings%dryrun) return

        call k_at(vx, mol, xdens, (/0.d0, 0.d0/), k0)
        scanned=.false.
        p=0.d0
        call newton(vx, mol, xdens, p, k, jac, kind, ok)
        if (.not.(ok .and. kind == ZERO_VORTEX)) then
            ok_first=ok; p_first=p; jac_first=jac; kind_first=kind
            if (ok) then
                call msg_info('The search from the starting point ended at a ' // &
                    trim(kind_name(kind)) // ', not at a vortex: scanning')
            else
                call msg_info('The search from the starting point did not &
                    &converge within the radius: scanning')
            end if
            scanned=.true.
            call scan_and_search(vx, mol, xdens, p, k, jac, kind, ok)
            if (.not.ok .and. ok_first) then
                ! no vortex within the radius: report the zero that was found
                ok=.true.; p=p_first; jac=jac_first; kind=kind_first
                call k_at(vx, mol, xdens, p, k)
            end if
        end if
        if (.not.ok) then
            call msg_error('No zero of the field-integrated current found &
                &within the search radius.')
            call msg_error('Give another starting point (Vortex.start, &
                &Vortex.start_coord) or a larger Vortex.radius.')
            stop 1
        end if

        origin=vx%start+p(1)*vx%e1+p(2)*vx%e2
        call report(vx, p, origin, k0, k, jac, kind, scanned)

        call getfd(fd)
        open(fd, file='vortex_origin.dat', status='unknown')
        write(fd, '(a)') '# zero of the current density integrated along the &
            &field (calc=vortex); bohr, ' // trim(current_unit) // ' per bohr'
        write(fd, '(a,3f16.8)') 'start      ', vx%start
        write(fd, '(a,3f16.8)') 'origin     ', origin
        write(fd, '(a,f16.8)')  'distance   ', sqrt(sum(p**2))
        write(fd, '(a,3f16.8)') 'field      ', vx%b
        write(fd, '(a,a)')      'type       ', trim(kind_name(kind))
        write(fd, '(a,a)')      'sense      ', trim(sense_name(kind, jac))
        write(fd, '(a,es16.6)') 'residual   ', au2si(sqrt(sum(k**2)))
        write(fd, '(a,es16.6)') 'at_start   ', au2si(sqrt(sum(k0**2)))
        write(fd, '(a,f16.8)')  'curl       ', au2si(jac(2,1)-jac(1,2))
        write(fd, '(a,f16.8)')  'divergence ', au2si(jac(1,1)+jac(2,2))
        call closefd(fd)
        call msg_out('Written to vortex_origin.dat')
        call nl
        deallocate(vx%h, vx%w)
    end subroutine

    ! starting point, field direction, quadrature
    subroutine setup(vx, input, mol)
        type(vortex_t) :: vx
        type(getkw_t) :: input
        type(molecule_t) :: mol

        integer(I4), dimension(:), pointer :: iptr
        type(atom_t), pointer :: atom
        real(DP), dimension(3) :: coord
        real(DP), dimension(2) :: hgt
        real(DP) :: spacing
        integer(I4) :: i

        if (keyword_is_set(input, 'Vortex.start')) then
            nullify(iptr)
            call getkw_ptr(input, 'Vortex.start', iptr)
            if (.not.associated(iptr)) then
                call msg_error('Vortex.start: no atoms given')
                stop 1
            end if
            vx%start=0.d0
            do i=1,size(iptr)
                if (iptr(i) < 1 .or. iptr(i) > get_natoms(mol)) then
                    call msg_error('Vortex.start: atom index out of range')
                    stop 1
                end if
                call get_atom(mol, iptr(i), atom)
                call get_coord(atom, coord)
                vx%start=vx%start+coord
            end do
            vx%start=vx%start/real(size(iptr),DP)
        else if (keyword_is_set(input, 'Vortex.start_coord')) then
            call getkw(input, 'Vortex.start_coord', vx%start)
        else
            call msg_error('calc=vortex: give the starting point, Vortex.start &
                &(atoms, their centroid is used) or Vortex.start_coord')
            stop 1
        end if

        call field_direction('calc=vortex', vx%b)

        call field_frame(vx)

        hgt=(/-8.d0, 8.d0/)
        vx%radius=2.d0
        spacing=0.05d0
        call getkw(input, 'Vortex.height', hgt)
        call getkw(input, 'Vortex.radius', vx%radius)
        call getkw(input, 'Vortex.spacing', spacing)
        if (hgt(2) <= hgt(1) .or. vx%radius <= 0.d0 .or. spacing <= 0.d0) then
            call msg_error('Vortex: height must be [low, high] with low < high, &
                &radius and spacing positive')
            stop 1
        end if

        call field_quadrature(vx, hgt, spacing)

        write(str_g, '(a,3f12.6)') 'Starting point (bohr)   :', vx%start
        call msg_out(str_g)
        write(str_g, '(a,3f12.6)') 'Field direction         :', vx%b
        call msg_out(str_g)
        write(str_g, '(a,2f9.3,a,i0,a)') 'Integrated along it from:', hgt, &
            ' bohr (', size(vx%h), ' points)'
        call msg_out(str_g)
        write(str_g, '(a,f9.3,a)') 'Search radius           :', vx%radius, ' bohr'
        call msg_out(str_g)
        call nl
    end subroutine

    ! e1 and e2 perpendicular to the field vx%b, e1, e2, b right-handed. e1 is
    ! the projection of xaxis, or of the Cartesian axis that is the most
    ! perpendicular to the field.
    subroutine field_frame(vx, xaxis)
        type(vortex_t) :: vx
        real(DP), dimension(3), intent(in), optional :: xaxis

        real(DP), dimension(3) :: t

        if (present(xaxis)) then
            t=xaxis
        else
            t=0.d0
            t(minloc(abs(vx%b), 1))=1.d0
        end if
        vx%e1=t-dot_product(t, vx%b)*vx%b
        vx%e1=vx%e1/sqrt(sum(vx%e1**2))
        vx%e2(1)=vx%b(2)*vx%e1(3)-vx%b(3)*vx%e1(2)
        vx%e2(2)=vx%b(3)*vx%e1(1)-vx%b(1)*vx%e1(3)
        vx%e2(3)=vx%b(1)*vx%e1(2)-vx%b(2)*vx%e1(1)
    end subroutine

    ! composite Gauss quadrature along the field, from hgt(1) to hgt(2)
    ! relative to the start, with this average distance of the points
    subroutine field_quadrature(vx, hgt, spacing)
        type(vortex_t) :: vx
        real(DP), dimension(2), intent(in) :: hgt
        real(DP), intent(in) :: spacing

        real(DP), dimension(NGAUSS) :: gp, gw
        real(DP) :: seg
        integer(I4) :: i, nseg

        nseg=max(1, nint((hgt(2)-hgt(1))/(spacing*real(NGAUSS,DP))))
        seg=(hgt(2)-hgt(1))/real(nseg,DP)
        allocate(vx%h(nseg*NGAUSS), vx%w(nseg*NGAUSS))
        do i=1,nseg
            call gaussl(hgt(1)+real(i-1,DP)*seg, hgt(1)+real(i,DP)*seg, gp, gw)
            vx%h((i-1)*NGAUSS+1:i*NGAUSS)=gp
            vx%w((i-1)*NGAUSS+1:i*NGAUSS)=gw
        end do
    end subroutine

    ! The unit vector of the magnetic field without a grid: an explicit
    ! vector, a Cartesian axis, or the field of a finite-field density.
    ! what names the calculation in the error messages.
    subroutine field_direction(what, b)
        character(*), intent(in) :: what
        real(DP), dimension(3), intent(out) :: b

        integer(I4) :: i

        b=settings%magnet
        if (settings%finite_field .and. settings%ff_field_known) then
            b=settings%ff_field
        else if (trim(settings%magnet_axis) /= '') then
            b=0.d0
            i=len_trim(settings%magnet_axis)
            select case (settings%magnet_axis(i:i))
                case ('x')
                    b(1)=1.d0
                case ('y')
                    b(2)=1.d0
                case ('z')
                    b(3)=1.d0
                case default
                    call msg_error(what // ': magnet_axis must be x, y or z &
                        &(there is no grid), or give a magnet vector')
                    stop 1
            end select
            if (settings%magnet_axis(1:1) == '-') b=-b
        end if
        if (settings%dryrun .and. settings%finite_field) b=(/0.d0, 0.d0, 1.d0/)
        if (sqrt(sum(b**2)) < 1.d-12) then
            call msg_error(what // ': the direction of the magnetic field &
                &must be set')
            stop 1
        end if
        b=b/sqrt(sum(b**2))
    end subroutine

    ! K at the points p(2,n), given in the (e1, e2) coordinates relative to
    ! the start; k(2,n) holds its components along e1 and e2 in atomic units.
    ! spin: the spin case as in ctensor_batch, 'total' by default. jend: the
    ! largest current density perpendicular to the field at the first and the
    ! last point of the quadrature, which should be negligible.
    subroutine kfield(vx, mol, xdens, p, k, spin, jend)
        type(vortex_t) :: vx
        type(molecule_t) :: mol
        type(dens_t) :: xdens
        real(DP), dimension(:,:), intent(in) :: p
        real(DP), dimension(:,:), intent(out) :: k
        character(*), intent(in), optional :: spin
        real(DP), intent(out), optional :: jend

        character(8) :: op
        real(DP) :: jmax
        integer(I4) :: i, q, nq
        real(DP), dimension(:,:), allocatable :: coords, tens
        real(DP), dimension(3) :: r0, jv, ksum
        type(jtensor_t) :: jt

        op='total'
        if (present(spin)) op=spin
        jmax=0.d0
        nq=size(vx%h)
        !$omp parallel default(none) shared(vx,mol,xdens,p,k,nq,op) &
        !$omp private(jt,coords,tens,i,q,r0,jv,ksum) reduction(max:jmax)
        call new_jtensor(jt, mol, xdens)
        allocate(coords(3,nq), tens(9,nq))
        !$omp do schedule(dynamic)
        do i=1,size(p,2)
            r0=vx%start+p(1,i)*vx%e1+p(2,i)*vx%e2
            do q=1,nq
                coords(:,q)=r0+vx%h(q)*vx%b
            end do
            call ctensor_batch(jt, coords, tens, trim(op))
            ksum=0.d0
            do q=1,nq
                ! J_a = sum_c T(a,c) B_c, T(a,c) = tens(a+3*(c-1))
                jv=matmul(reshape(tens(:,q), (/3,3/)), vx%b)
                ksum=ksum+vx%w(q)*jv
                if (q == 1 .or. q == nq) then
                    jmax=max(jmax, sqrt(dot_product(jv, vx%e1)**2+ &
                        dot_product(jv, vx%e2)**2))
                end if
            end do
            k(1,i)=dot_product(ksum, vx%e1)
            k(2,i)=dot_product(ksum, vx%e2)
        end do
        !$omp end do
        deallocate(coords, tens)
        call del_jtensor(jt)
        !$omp end parallel
        if (present(jend)) jend=jmax
    end subroutine

    ! K at one point
    subroutine k_at(vx, mol, xdens, p, k)
        type(vortex_t) :: vx
        type(molecule_t) :: mol
        type(dens_t) :: xdens
        real(DP), dimension(2), intent(in) :: p
        real(DP), dimension(2), intent(out) :: k

        real(DP), dimension(2,1) :: pp, kk

        pp(:,1)=p
        call kfield(vx, mol, xdens, pp, kk)
        k=kk(:,1)
    end subroutine

    ! K and its Jacobian jac(a,c) = dK_a/dp_c at p, by central differences
    subroutine k_and_jacobian(vx, mol, xdens, p, k, jac)
        type(vortex_t) :: vx
        type(molecule_t) :: mol
        type(dens_t) :: xdens
        real(DP), dimension(2), intent(in) :: p
        real(DP), dimension(2), intent(out) :: k
        real(DP), dimension(2,2), intent(out) :: jac

        real(DP), dimension(2,5) :: pts, kk
        integer(I4) :: c

        pts=spread(p, 2, 5)
        do c=1,2
            pts(c,2*c)=p(c)+FD_STEP
            pts(c,2*c+1)=p(c)-FD_STEP
        end do
        call kfield(vx, mol, xdens, pts, kk)
        k=kk(:,1)
        do c=1,2
            jac(:,c)=(kk(:,2*c)-kk(:,2*c+1))/(2.d0*FD_STEP)
        end do
    end subroutine

    ! Newton's method from p; on return p is the zero, k and jac are those
    ! at p, kind its type. ok is false if it left the search radius, met a
    ! singular Jacobian or did not converge.
    subroutine newton(vx, mol, xdens, p, k, jac, kind, ok)
        type(vortex_t) :: vx
        type(molecule_t) :: mol
        type(dens_t) :: xdens
        real(DP), dimension(2), intent(inout) :: p
        real(DP), dimension(2), intent(out) :: k
        real(DP), dimension(2,2), intent(out) :: jac
        integer(I4), intent(out) :: kind
        logical, intent(out) :: ok

        real(DP), dimension(2) :: step
        real(DP) :: det, len
        integer(I4) :: it

        ok=.false.
        kind=ZERO_NONE
        do it=1,MAX_ITER
            call k_and_jacobian(vx, mol, xdens, p, k, jac)
            det=jac(1,1)*jac(2,2)-jac(1,2)*jac(2,1)
            if (abs(det) < 1.d-14*max(1.d-30, sum(jac**2))) return
            step(1)=-( jac(2,2)*k(1)-jac(1,2)*k(2))/det
            step(2)=-(-jac(2,1)*k(1)+jac(1,1)*k(2))/det
            len=sqrt(sum(step**2))
            if (len < CONV) then
                ok=.true.
                kind=classify(jac)
                return
            end if
            if (len > MAX_STEP) step=step*MAX_STEP/len
            p=p+step
            if (sqrt(sum(p**2)) > vx%radius) return
        end do
    end subroutine

    ! Scan |K| on a square grid within the search radius and repeat the
    ! search from its local minima, nearest to the start first, until one
    ! ends at a vortex.
    subroutine scan_and_search(vx, mol, xdens, p, k, jac, kind, ok)
        type(vortex_t) :: vx
        type(molecule_t) :: mol
        type(dens_t) :: xdens
        real(DP), dimension(2), intent(out) :: p
        real(DP), dimension(2), intent(out) :: k
        real(DP), dimension(2,2), intent(out) :: jac
        integer(I4), intent(out) :: kind
        logical, intent(out) :: ok

        real(DP), dimension(:,:), allocatable :: pts, kk
        real(DP), dimension(NSCAN,NSCAN) :: kmod
        real(DP), dimension(2,NSCAN*NSCAN) :: cand
        real(DP), dimension(NSCAN*NSCAN) :: dist
        logical, dimension(NSCAN*NSCAN) :: done
        real(DP) :: step
        integer(I4) :: i, j, n, ncand, c

        step=2.d0*vx%radius/real(NSCAN-1,DP)
        allocate(pts(2,NSCAN*NSCAN), kk(2,NSCAN*NSCAN))
        do j=1,NSCAN
            do i=1,NSCAN
                pts(1,i+(j-1)*NSCAN)=-vx%radius+real(i-1,DP)*step
                pts(2,i+(j-1)*NSCAN)=-vx%radius+real(j-1,DP)*step
            end do
        end do
        call kfield(vx, mol, xdens, pts, kk)
        do j=1,NSCAN
            do i=1,NSCAN
                kmod(i,j)=sqrt(sum(kk(:,i+(j-1)*NSCAN)**2))
            end do
        end do

        ncand=0
        do j=2,NSCAN-1
            do i=2,NSCAN-1
                n=i+(j-1)*NSCAN
                if (sqrt(sum(pts(:,n)**2)) > vx%radius) cycle
                if (kmod(i,j) > minval(kmod(i-1:i+1,j-1:j+1))) cycle
                ncand=ncand+1
                cand(:,ncand)=pts(:,n)
                dist(ncand)=sqrt(sum(pts(:,n)**2))
            end do
        end do
        deallocate(pts, kk)

        ok=.false.
        done=.false.
        do n=1,ncand
            c=minloc(dist(1:ncand), 1, mask=.not.done(1:ncand))
            done(c)=.true.
            p=cand(:,c)
            call newton(vx, mol, xdens, p, k, jac, kind, ok)
            if (ok .and. kind == ZERO_VORTEX) return
            ok=.false.
        end do
    end subroutine

    ! the type of a zero from the Jacobian of K there
    function classify(jac) result(kind)
        real(DP), dimension(2,2), intent(in) :: jac
        integer(I4) :: kind

        real(DP) :: det, tr

        det=jac(1,1)*jac(2,2)-jac(1,2)*jac(2,1)
        tr=jac(1,1)+jac(2,2)
        if (det < 0.d0) then
            kind=ZERO_SADDLE
        else if (tr**2-4.d0*det < 0.d0) then
            kind=ZERO_VORTEX
        else
            kind=ZERO_NODE
        end if
    end function

    function kind_name(kind) result(name)
        integer(I4), intent(in) :: kind
        character(8) :: name

        select case (kind)
            case (ZERO_VORTEX)
                name='vortex'
            case (ZERO_SADDLE)
                name='saddle'
            case (ZERO_NODE)
                name='node'
            case default
                name='none'
        end select
    end function

    ! A current circulating in the right-handed sense around the field is
    ! diatropic (the convention of the tropicity module): its curl is along
    ! the field. e1, e2 and the field are right-handed.
    function sense_name(kind, jac) result(name)
        integer(I4), intent(in) :: kind
        real(DP), dimension(2,2), intent(in) :: jac
        character(12) :: name

        if (kind /= ZERO_VORTEX) then
            name='none'
        else if (jac(2,1)-jac(1,2) > 0.d0) then
            name='diatropic'
        else
            name='paratropic'
        end if
    end function

    subroutine report(vx, p, origin, k0, k, jac, kind, scanned)
        type(vortex_t) :: vx
        real(DP), dimension(2), intent(in) :: p, k0, k
        real(DP), dimension(3), intent(in) :: origin
        real(DP), dimension(2,2), intent(in) :: jac
        integer(I4), intent(in) :: kind
        logical, intent(in) :: scanned

        real(DP) :: curl, div

        curl=jac(2,1)-jac(1,2)
        div=jac(1,1)+jac(2,2)
        if (kind == ZERO_VORTEX) then
            call msg_out('Zero of the field-integrated current: a ' // &
                trim(sense_name(kind, jac)) // ' vortex')
        else
            call msg_out('Zero of the field-integrated current: a ' // &
                trim(kind_name(kind)))
        end if
        write(str_g, '(a,3f12.6)') '   Vortex origin (bohr)        :', origin
        call msg_out(str_g)
        write(str_g, '(a,f12.6,a)') '   Distance from the start     :', &
            sqrt(sum(p**2)), ' bohr'
        call msg_out(str_g)
        write(str_g, '(a,es12.3,a)') '   Integrated current at start :', &
            au2si(sqrt(sum(k0**2))), ' ' // trim(current_unit) // ' per bohr'
        call msg_out(str_g)
        write(str_g, '(a,es12.3,a)') '   Integrated current at origin:', &
            au2si(sqrt(sum(k**2))), ' ' // trim(current_unit) // ' per bohr'
        call msg_out(str_g)
        write(str_g, '(a,f12.6,a)') '   Curl along the field        :', &
            au2si(curl), ' ' // trim(current_unit) // ' per bohr^2'
        call msg_out(str_g)
        write(str_g, '(a,f12.6,a)') '   Divergence (zero if exact)  :', &
            au2si(div), ' ' // trim(current_unit) // ' per bohr^2'
        call msg_out(str_g)
        ! second-order estimate: a start that is off by d changes the
        ! strength by about |curl| d^2 / 4
        write(str_g, '(a,f9.4,a)') '   A plane that starts 0.1 bohr from the origin &
            &gives a strength off by about', 0.25d0*abs(au2si(curl))*1.d-2, &
            ' ' // trim(current_unit)
        call msg_out(str_g)
        if (kind == ZERO_SADDLE) then
            call msg_warn('A saddle point separates two vortices: it is not the &
                &centre of a ring current.')
        else if (kind == ZERO_NODE) then
            call msg_warn('The zero is a node, which a divergence-free current &
                &cannot have: the basis set is too small here.')
        end if
        if (scanned .and. kind == ZERO_VORTEX) then
            call msg_info('Found by scanning: check that this is the vortex &
                &you want (a smaller Vortex.radius restricts the search).')
        end if
        call nl
    end subroutine

end module

! vim:et:sw=4:ts=4
