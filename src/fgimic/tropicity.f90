!
! Tropicity of the current density at a point, by following the streamline
! through that point.
!
! The tropicity is a non-local property: it is the sense in which the
! streamline through a point circulates with respect to the magnetic field.
! Here the streamline is integrated with an adaptive Runge-Kutta method,
! the current density being evaluated analytically at every stage (no
! interpolation on a grid). A streamline is classified as soon as it has
! made one turn, which is detected in two ways:
!
!   * it comes back to its starting point. The sense of circulation is the
!     sign of the area it encloses, projected on the magnetic field,
!     A = 1/2 sum (r - r0) x dr . B
!   * the direction of the current, projected on the plane perpendicular to
!     the field, has turned by more than a full turn. This classifies
!     streamlines that spiral and never close.
!
! A streamline that does neither within the maximum path length, that runs
! into a region of vanishing current, that gets stuck at a zero of the
! current, or that encloses no area with respect
! to the field (a loop in a plane containing the field) is left undefined.
!
! On a grid most of this work can be saved: a classified streamline gives
! its label to every grid point it passes (capture_t), so that only a small
! part of the grid points has to be followed.
!
! On a GPU (tropicity_offload) the current density is evaluated on the
! device for a large number of streamlines at a time, and the integration
! itself runs here, with OpenMP over the streamlines. A streamline that is
! finished is replaced by the next one, so that the blocks stay full.
!
! Convention: a diatropic current circulates in the right-handed sense
! around the magnetic field (A > 0), i.e. clockwise when looking along the
! field, and a paratropic current in the left-handed sense (A < 0). This is
! the sign of (B x r).J for a current circulating around the origin, as
! used for the signed modulus of the current density (jmod.vti).
!
module tropicity_module
    use globals_module
    use settings_module
    use jtensor_class
    use jtensor_offload
    use teletype_module
    use, intrinsic :: iso_fortran_env, only: error_unit
    implicit none

    integer(I4), parameter :: TROP_UNDEF = 0
    integer(I4), parameter :: TROP_DIA = 1
    integer(I4), parameter :: TROP_PARA = -1

    real(DP), parameter :: PI = 3.141592653589793d0
    ! currents weaker than this (au) have no direction worth following
    real(DP), parameter :: JMIN = 1.d-12
    ! a closed streamline must enclose at least this fraction of the area
    ! of a circle of the same perimeter, projected on the field
    real(DP), parameter :: FLAT = 1.d-2
    ! the projected direction of the current is followed only where it is
    ! not nearly parallel to the field
    real(DP), parameter :: PMIN = 1.d-1
    ! turn of the projected direction that classifies an open streamline
    real(DP), parameter :: FULL_TURN = 2.d0*PI*1.02d0

    ! smallest step, as a fraction of the largest one
    real(DP), parameter :: HMIN_FAC = 1.d-3
    ! steps (accepted or not) after which a streamline is given up
    integer(I4), parameter :: MAXITER = 20000
    ! At a zero of the current (the centre of a vortex, for example) the
    ! direction of the current jumps, and no step is short enough to follow
    ! it: the streamline goes back and forth, or stays where it is, with the
    ! smallest step until MAXITER. It is given up when NSTUCK steps in a row
    ! were too inaccurate even with the smallest step and have together
    ! moved it by less than STUCK_FAC times their length.
    integer(I4), parameter :: NSTUCK = 100
    real(DP), parameter :: STUCK_FAC = 1.d-1

    ! An even grid whose points take the label of a streamline that passes
    ! within radius of them, and the points collected in one call of
    ! tropicity_batch: node(1:n) are their indices i+(j-1)*p1+(k-1)*p1*p2
    ! and lab(1:n) the labels.
    type capture_t
        real(DP), dimension(3) :: origin   ! grid point (1,1,1)
        real(DP), dimension(3,3) :: basv   ! orthonormal grid axes
        real(DP), dimension(3) :: step
        integer(I4), dimension(3) :: npts
        real(DP) :: radius
        integer(I4) :: n = 0
        integer(I4), dimension(:), allocatable :: node, lab
    end type

    public tropicity_batch, tropicity_offload, tropicity_summary, capture_t
    public TROP_UNDEF, TROP_DIA, TROP_PARA
    private

contains
    ! Classify the points r0(3,n). jt must be private to the calling thread.
    !
    ! With cap, the grid points that a classified streamline passes are
    ! returned in cap together with its label.
    subroutine tropicity_batch(jt, r0, bb, spin, label, cap)
        type(jtensor_t) :: jt
        real(DP), dimension(:,:), intent(in) :: r0
        real(DP), dimension(3), intent(in) :: bb
        character(*), intent(in) :: spin
        integer(I4), dimension(:), intent(out) :: label
        type(capture_t), intent(inout), optional :: cap

        call trace(r0, bb, label, size(r0,2), spin, jt=jt, cap=cap)
    end subroutine

    ! The same on the GPU, for any number of points and the total current
    ! of a closed-shell molecule. Not to be called from a parallel region.
    subroutine tropicity_offload(r0, bb, label, cap)
        real(DP), dimension(:,:), intent(in) :: r0
        real(DP), dimension(3), intent(in) :: bb
        integer(I4), dimension(:), intent(out) :: label
        type(capture_t), intent(inout), optional :: cap

        call offload_set_field(bb)
        call trace(r0, bb, label, offload_block(), 'total', cap=cap)
    end subroutine

    ! Follow the streamlines through the points r0(3,n), at most nact at a
    ! time, with the current density from jt or, without jt, from the GPU.
    !
    ! The streamlines are advanced together, so that the current density is
    ! evaluated for many points at a time. Each has its own step, chosen by
    ! the embedded Dormand-Prince 5(4) pair to keep the estimated error of a
    ! step below settings%trop_accuracy.
    subroutine trace(r0, bb, label, nact, spin, jt, cap)
        real(DP), dimension(:,:), intent(in) :: r0
        real(DP), dimension(3), intent(in) :: bb
        integer(I4), dimension(:), intent(out) :: label
        integer(I4), intent(in) :: nact
        character(*), intent(in) :: spin
        type(jtensor_t), optional :: jt
        type(capture_t), intent(inout), optional :: cap

        ! Dormand-Prince coefficients
        real(DP), parameter :: A21=1.d0/5.d0
        real(DP), parameter :: A31=3.d0/40.d0, A32=9.d0/40.d0
        real(DP), parameter :: A41=44.d0/45.d0, A42=-56.d0/15.d0, &
            A43=32.d0/9.d0
        real(DP), parameter :: A51=19372.d0/6561.d0, A52=-25360.d0/2187.d0, &
            A53=64448.d0/6561.d0, A54=-212.d0/729.d0
        real(DP), parameter :: A61=9017.d0/3168.d0, A62=-355.d0/33.d0, &
            A63=46732.d0/5247.d0, A64=49.d0/176.d0, A65=-5103.d0/18656.d0
        real(DP), parameter :: B1=35.d0/384.d0, B3=500.d0/1113.d0, &
            B4=125.d0/192.d0, B5=-2187.d0/6784.d0, B6=11.d0/84.d0
        real(DP), parameter :: E1=71.d0/57600.d0, E3=-71.d0/16695.d0, &
            E4=71.d0/1920.d0, E5=-17253.d0/339200.d0, E6=22.d0/525.d0, &
            E7=-1.d0/40.d0
        ! a step of the integration is never longer than this times h
        real(DP), parameter :: BSUM=1.7d0

        integer(I4) :: n, na, nmax, next, ia, ip, nfree, nsmax, ndone, nreport
        integer(I4) :: longest
        logical :: capture, gpu
        ! Streamline ip of the active ones starts at r0(:,idx(ip)) and has
        ! made age(ip) steps. The grid points it has passed are
        ! vis(1:nvis(m),m), m=slot(ip).
        ! The last nforced(ip) steps were inaccurate ones of the smallest
        ! size, and began at rforced(:,ip).
        integer(I4), dimension(:), allocatable :: idx, age, slot, nvis, free
        integer(I4), dimension(:), allocatable :: nforced
        integer(I4), dimension(:,:), allocatable :: vis, vtmp
        real(DP) :: hmax, hmin, tol, etol, maxlen
        real(DP), dimension(3) :: b
        real(DP), dimension(:), allocatable :: area, turn, h, plen
        logical, dimension(:), allocatable :: away, hasp, done
        real(DP), dimension(:,:), allocatable :: r, rs, pold, tt, rforced
        real(DP), dimension(:,:,:), allocatable :: k
        ! what streamline i has put into cap, and the step it ended in
        integer(I4), dimension(:), allocatable :: first, many, last
        integer(8) :: t0, t1, rate

        n=size(r0,2)
        label=TROP_UNDEF
        if (present(cap)) cap%n=0
        if (n < 1) return

        gpu=.not.present(jt)
        nmax=min(n, nact)
        hmax=settings%trop_step
        hmin=HMIN_FAC*hmax
        tol=settings%trop_tol
        etol=settings%trop_accuracy
        maxlen=settings%trop_length
        b=bb/sqrt(sum(bb**2))

        allocate(idx(nmax), age(nmax), area(nmax), turn(nmax), h(nmax))
        allocate(plen(nmax), away(nmax), hasp(nmax), done(nmax))
        allocate(r(3,nmax), rs(3,nmax), pold(3,nmax), k(3,7,nmax))
        allocate(nforced(nmax), rforced(3,nmax))
        if (gpu) then
            allocate(tt(3,nmax))
        else
            allocate(tt(9,nmax))
        end if

        capture=present(cap)
        if (capture) then
            if (.not.allocated(cap%node)) allocate(cap%node(1024), cap%lab(1024))
            allocate(slot(nmax), nvis(nmax), free(nmax), vis(256,nmax))
            do ip=1,nmax
                slot(ip)=ip
            end do
            nsmax=ceiling(2.d0*BSUM*hmax/cap%radius)+1
            if (gpu) then
                allocate(first(n), many(n), last(n))
                many=0
                last=0
            end if
        end if

        na=0
        next=0
        ndone=0
        longest=0
        nreport=max(1, n/10)
        call system_clock(t0, rate)
        call start_lines()

        do while (na > 0)
            !$omp parallel do schedule(static) if(gpu)
            do ip=1,na
                rs(:,ip)=r(:,ip)+h(ip)*A21*k(:,1,ip)
            end do
            !$omp end parallel do
            call direction(rs, 1, na, 2)
            !$omp parallel do schedule(static) if(gpu)
            do ip=1,na
                rs(:,ip)=r(:,ip)+h(ip)*(A31*k(:,1,ip)+A32*k(:,2,ip))
            end do
            !$omp end parallel do
            call direction(rs, 1, na, 3)
            !$omp parallel do schedule(static) if(gpu)
            do ip=1,na
                rs(:,ip)=r(:,ip)+h(ip)*(A41*k(:,1,ip)+A42*k(:,2,ip)+ &
                    A43*k(:,3,ip))
            end do
            !$omp end parallel do
            call direction(rs, 1, na, 4)
            !$omp parallel do schedule(static) if(gpu)
            do ip=1,na
                rs(:,ip)=r(:,ip)+h(ip)*(A51*k(:,1,ip)+A52*k(:,2,ip)+ &
                    A53*k(:,3,ip)+A54*k(:,4,ip))
            end do
            !$omp end parallel do
            call direction(rs, 1, na, 5)
            !$omp parallel do schedule(static) if(gpu)
            do ip=1,na
                rs(:,ip)=r(:,ip)+h(ip)*(A61*k(:,1,ip)+A62*k(:,2,ip)+ &
                    A63*k(:,3,ip)+A64*k(:,4,ip)+A65*k(:,5,ip))
            end do
            !$omp end parallel do
            call direction(rs, 1, na, 6)
            !$omp parallel do schedule(static) if(gpu)
            do ip=1,na
                rs(:,ip)=r(:,ip)+h(ip)*(B1*k(:,1,ip)+B3*k(:,3,ip)+ &
                    B4*k(:,4,ip)+B5*k(:,5,ip)+B6*k(:,6,ip))
            end do
            !$omp end parallel do
            ! the last stage is the first one of the next step
            call direction(rs, 1, na, 7)

            if (capture) then
                ! room for the grid points of one more step
                ia=maxval(nvis(slot(1:na)))+nsmax
                if (ia > size(vis,1)) then
                    allocate(vtmp(max(ia, 2*size(vis,1)),size(vis,2)))
                    vtmp(1:size(vis,1),:)=vis
                    call move_alloc(vtmp, vis)
                end if
            end if
            !$omp parallel do schedule(static) if(gpu)
            do ip=1,na
                call finish_step(ip)
            end do
            !$omp end parallel do

            ! keep the unfinished streamlines at the front, in their order
            ia=0
            nfree=0
            do ip=1,na
                if (done(ip)) then
                    ndone=ndone+1
                    longest=max(longest, age(ip))
                    if (gpu .and. n >= 10000 .and. mod(ndone, nreport) == 0) then
                        call system_clock(t1)
                        write(error_unit, '(a,i10,a,i10,a,f10.1,a)') &
                            ' streamlines done:', ndone, ' of', n, &
                            '   wall time', real(t1-t0,DP)/real(rate,DP), ' s'
                        flush(error_unit)
                    end if
                    if (.not.capture) cycle
                    nfree=nfree+1
                    free(nfree)=slot(ip)
                    if (gpu) last(idx(ip))=age(ip)
                    ! a classified streamline gives its label to the grid
                    ! points it has passed
                    if (label(idx(ip)) /= TROP_UNDEF) then
                        if (gpu) then
                            first(idx(ip))=cap%n+1
                            many(idx(ip))=nvis(slot(ip))
                        end if
                        call collect(cap, vis(1:nvis(slot(ip)),slot(ip)), &
                            label(idx(ip)))
                    end if
                    cycle
                end if
                ia=ia+1
                if (ia == ip) cycle
                if (capture) slot(ia)=slot(ip)
                idx(ia)=idx(ip)
                age(ia)=age(ip)
                r(:,ia)=r(:,ip)
                k(:,1,ia)=k(:,1,ip)
                h(ia)=h(ip)
                plen(ia)=plen(ip)
                area(ia)=area(ip)
                turn(ia)=turn(ip)
                away(ia)=away(ip)
                hasp(ia)=hasp(ip)
                pold(:,ia)=pold(:,ip)
                nforced(ia)=nforced(ip)
                rforced(:,ia)=rforced(:,ip)
            end do
            if (capture) slot(ia+1:na)=free(1:nfree)
            na=ia

            ! replace the finished ones, a good number at a time
            if (next < n .and. nmax-na >= max(1, nmax/16)) call start_lines()
        end do

        if (gpu) then
            write(str_g, '(a,i0,a)') 'longest streamline: ', longest, ' steps'
            call msg_debug(str_g, 2)
        end if
        if (capture .and. gpu) call sort_capture(cap, first, many, last)

    contains
        ! fill the active streamlines up with the next starting points
        subroutine start_lines()
            integer(I4) :: i, i0

            i0=na+1
            do i=i0,min(nmax, na+n-next)
                next=next+1
                idx(i)=next
                age(i)=0
                r(:,i)=r0(:,next)
                area(i)=0.d0
                turn(i)=0.d0
                plen(i)=0.d0
                h(i)=min(hmax, 0.1d0)
                away(i)=.false.
                hasp(i)=.false.
                nforced(i)=0
                if (capture) nvis(slot(i))=0
                na=i
            end do
            call direction(r, i0, na, 1)
        end subroutine

        ! stage st: unit vector along the current at the points x(:,i0:i1);
        ! zero where the current vanishes
        subroutine direction(x, i0, i1, st)
            real(DP), dimension(:,:), intent(in), contiguous :: x
            integer(I4), intent(in) :: i0, i1, st

            integer(I4) :: i
            real(DP) :: jn
            real(DP), dimension(3) :: jv

            if (i1 < i0) return
            if (gpu) then
                call current_offload(i1-i0+1, x(:,i0:i1), tt(:,i0:i1))
            else
                call ctensor_batch(jt, x(:,i0:i1), tt(:,i0:i1), spin)
            end if
            !$omp parallel do schedule(static) private(jv,jn) if(gpu)
            do i=i0,i1
                if (gpu) then
                    jv=tt(:,i)
                else
                    jv=matmul(reshape(tt(:,i),(/3,3/)), bb)
                end if
                jn=sqrt(sum(jv**2))
                if (jn > JMIN) then
                    k(:,st,i)=jv/jn
                else
                    k(:,st,i)=0.d0
                end if
            end do
            !$omp end parallel do
        end subroutine

        ! accept or reject the step of streamline ip, and see whether the
        ! streamline has ended: done(ip)
        subroutine finish_step(ip)
            integer(I4), intent(in) :: ip

            integer(I4) :: st, m, ns, node, nv, sl
            real(DP) :: d, pn, err, hh
            real(DP), dimension(3) :: dr, rel, p, q
            logical :: stuck

            done(ip)=.false.
            age(ip)=age(ip)+1
            ! a vanishing current at any stage: nothing to follow
            stuck=.false.
            hh=h(ip)
            do st=1,7
                if (sum(k(:,st,ip)**2) < 0.5d0) stuck=.true.
            end do
            if (stuck) then
                done(ip)=.true.
                return
            end if
            err=hh*sqrt(sum((E1*k(:,1,ip)+E3*k(:,3,ip)+E4*k(:,4,ip)+ &
                E5*k(:,5,ip)+E6*k(:,6,ip)+E7*k(:,7,ip))**2))
            h(ip)=hh*min(5.d0, max(0.2d0, &
                0.9d0*(etol/max(err, 1.d-30))**0.2d0))
            h(ip)=min(hmax, max(hmin, h(ip)))
            if (age(ip) >= MAXITER) done(ip)=.true.
            if (err > etol .and. hh > hmin) return

            ! step accepted
            dr=rs(:,ip)-r(:,ip)
            rel=r(:,ip)-r0(:,idx(ip))
            area(ip)=area(ip)+0.5d0*dot_product(cross(rel,dr), b)
            plen(ip)=plen(ip)+hh

            ! grid points along this step
            if (capture) then
                sl=slot(ip)
                ns=max(1, ceiling(2.d0*sqrt(sum(dr**2))/cap%radius))
                do m=1,ns
                    node=nearest_node(cap, &
                        r(:,ip)+(real(m,DP)/real(ns,DP))*dr)
                    if (node < 1) cycle
                    nv=nvis(sl)
                    if (nv > 0) then
                        if (vis(nv,sl) == node) cycle
                    end if
                    nvis(sl)=nv+1
                    vis(nv+1,sl)=node
                end do
            end if

            ! turn of the direction of the current around the field
            p=k(:,7,ip)-dot_product(k(:,7,ip),b)*b
            pn=sqrt(sum(p**2))
            if (pn > PMIN) then
                p=p/pn
                if (hasp(ip)) then
                    q=pold(:,ip)
                    turn(ip)=turn(ip)+atan2( &
                        dot_product(cross(q,p), b), dot_product(q,p))
                end if
                pold(:,ip)=p
                hasp(ip)=.true.
            end if

            ! back at the starting point?
            d=segment_distance(rel, dr)
            if (.not.away(ip)) then
                if (sqrt(sum((rel+dr)**2)) > 2.d0*tol) away(ip)=.true.
            else if (d < tol) then
                if (abs(area(ip)) > FLAT*plen(ip)**2/(4.d0*PI)) then
                    label(idx(ip))=sense(area(ip))
                end if
                done(ip)=.true.
                return
            end if
            if (abs(turn(ip)) > FULL_TURN) then
                label(idx(ip))=sense(turn(ip))
                done(ip)=.true.
            end if
            if (plen(ip) > maxlen) done(ip)=.true.

            ! stuck at a zero of the current?
            if (err > etol) then
                if (nforced(ip) == 0) rforced(:,ip)=r(:,ip)
                nforced(ip)=nforced(ip)+1
                if (nforced(ip) == NSTUCK) then
                    d=sqrt(sum((rs(:,ip)-rforced(:,ip))**2))
                    if (d < STUCK_FAC*real(NSTUCK,DP)*hmin) done(ip)=.true.
                    nforced(ip)=0
                end if
            else
                nforced(ip)=0
            end if
            r(:,ip)=rs(:,ip)
            k(:,1,ip)=k(:,7,ip)
        end subroutine
    end subroutine

    ! Put the captured grid points into the order in which the CPU code
    ! finds them, so that a point near two streamlines gets the same label:
    ! blocks of JT_BLOCK streamlines, each in the order in which they end.
    ! Streamline i has many(i) points from first(i) on and ended in step
    ! last(i).
    subroutine sort_capture(cap, first, many, last)
        type(capture_t), intent(inout) :: cap
        integer(I4), dimension(:), intent(in) :: first, many, last

        integer(I4) :: i0, i, j, m, l, nl, n
        integer(I4), dimension(JT_BLOCK) :: ord
        integer(I4), dimension(:), allocatable :: node, lab

        allocate(node(max(1, cap%n)), lab(max(1, cap%n)))
        n=0
        do i0=1,size(many),JT_BLOCK
            nl=min(JT_BLOCK, size(many)-i0+1)
            do i=1,nl
                l=i0+i-1
                j=i
                do while (j > 1)
                    if (last(ord(j-1)) <= last(l)) exit
                    ord(j)=ord(j-1)
                    j=j-1
                end do
                ord(j)=l
            end do
            do i=1,nl
                l=ord(i)
                m=many(l)
                if (m < 1) cycle
                node(n+1:n+m)=cap%node(first(l):first(l)+m-1)
                lab(n+1:n+m)=cap%lab(first(l):first(l)+m-1)
                n=n+m
            end do
        end do
        call move_alloc(node, cap%node)
        call move_alloc(lab, cap%lab)
        cap%n=n
    end subroutine

    ! index of the grid point within cap%radius of x, or 0
    function nearest_node(cap, x) result(node)
        type(capture_t), intent(in) :: cap
        real(DP), dimension(3), intent(in) :: x
        integer(I4) :: node

        integer(I4) :: d
        integer(I4), dimension(3) :: i
        real(DP) :: u, d2

        node=0
        d2=0.d0
        do d=1,3
            u=dot_product(x-cap%origin, cap%basv(:,d))
            i(d)=1
            if (cap%npts(d) > 1) i(d)=nint(u/cap%step(d))+1
            if (i(d) < 1 .or. i(d) > cap%npts(d)) return
            if (cap%npts(d) > 1) u=u-real(i(d)-1,DP)*cap%step(d)
            d2=d2+u**2
        end do
        if (d2 > cap%radius**2) return
        node=i(1)+(i(2)-1)*cap%npts(1)+(i(3)-1)*cap%npts(1)*cap%npts(2)
    end function

    subroutine collect(cap, nodes, lab)
        type(capture_t), intent(inout) :: cap
        integer(I4), dimension(:), intent(in) :: nodes
        integer(I4), intent(in) :: lab

        integer(I4) :: m
        integer(I4), dimension(:), allocatable :: tmp

        m=size(nodes)
        if (cap%n+m > size(cap%node)) then
            allocate(tmp(2*(cap%n+m)))
            tmp(1:cap%n)=cap%node(1:cap%n)
            call move_alloc(tmp, cap%node)
            allocate(tmp(2*(cap%n+m)))
            tmp(1:cap%n)=cap%lab(1:cap%n)
            call move_alloc(tmp, cap%lab)
        end if
        cap%node(cap%n+1:cap%n+m)=nodes
        cap%lab(cap%n+1:cap%n+m)=lab
        cap%n=cap%n+m
    end subroutine

    function sense(x) result(l)
        real(DP), intent(in) :: x
        integer(I4) :: l

        if (x > 0.d0) then
            l=TROP_DIA
        else
            l=TROP_PARA
        end if
    end function

    ! distance from the origin to the segment a -> a+d
    function segment_distance(a, d) result(dist)
        real(DP), dimension(3), intent(in) :: a, d
        real(DP) :: dist

        real(DP) :: s, d2

        d2=sum(d**2)
        if (d2 > 0.d0) then
            s=-dot_product(a,d)/d2
            s=max(0.d0, min(1.d0, s))
        else
            s=0.d0
        end if
        dist=sqrt(sum((a+s*d)**2))
    end function

    function cross(a, b) result(c)
        real(DP), dimension(3), intent(in) :: a, b
        real(DP), dimension(3) :: c

        c(1)=a(2)*b(3)-a(3)*b(2)
        c(2)=a(3)*b(1)-a(1)*b(3)
        c(3)=a(1)*b(2)-a(2)*b(1)
    end function

    subroutine tropicity_summary(label)
        integer(I4), dimension(:), intent(in) :: label

        integer(I4) :: n

        n=size(label)
        if (n < 1) return
        write(str_g, '(a,i0,a)') 'Tropicity assigned by streamline tracing (', &
            n, ' points)'
        call msg_out(str_g)
        write(str_g, '(a,i10,a,f6.2,a)') '   diatropic :', &
            count(label == TROP_DIA), '  (', &
            100.d0*real(count(label == TROP_DIA), DP)/real(n, DP), ' %)'
        call msg_out(str_g)
        write(str_g, '(a,i10,a,f6.2,a)') '   paratropic:', &
            count(label == TROP_PARA), '  (', &
            100.d0*real(count(label == TROP_PARA), DP)/real(n, DP), ' %)'
        call msg_out(str_g)
        write(str_g, '(a,i10,a,f6.2,a)') '   undefined :', &
            count(label == TROP_UNDEF), '  (', &
            100.d0*real(count(label == TROP_UNDEF), DP)/real(n, DP), ' %)'
        call msg_out(str_g)
        call nl
    end subroutine
end module

! vim:et:sw=4:ts=4
