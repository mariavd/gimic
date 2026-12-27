!
! Critical points of the isotropically averaged Lorentz force density
! (calc=lorentz).
!
! The field f(r) = -1/12 sum_bc eps_abc T(b,c) is the antisymmetric part of
! the current density tensor T(b,c) = dJ_b/dB_c (see tensor_parts_plots in
! jfield.f90 and G. Monaco and R. Zanasi, J. Chem. Phys. 153, 104114
! (2020)). It depends neither on the direction of the magnetic field nor on
! an origin, so its critical points, f = 0, can be searched for and
! classified like those of the gradient of the electron density (M. Orza,
! F. F. Summa, R. Zanasi and G. Monaco, Molecules 29, 4502 (2024)).
!
! 1. f is evaluated on a grid in a box around the nuclei (Lorentz.margin,
!    Lorentz.spacing). The grid is shifted off the symmetry elements.
! 2. Newton's method starts from every nucleus, from every cell in whose
!    corners each component of f takes both signs, and from every grid
!    point where |f| is smaller than at its 26 neighbours. The Jacobian
!    G(a,c) = df_a/dx_c comes from central differences. Cells and points
!    where the electron density is below Lorentz.rho_min are left out: f
!    is numerically zero there.
! 3. The zeros are sorted and classified by rank and signature (r, s) of G:
!    (3,-3) attractor, (3,-1) and (3,+1) saddles, (3,+3) repeller; "c" marks
!    a complex pair of eigenvalues (a focus).
!
! Output: lorentz_cp.txt, lorentz_cp.vtp (points for ParaView, coordinates
! in bohr) and mol-bohr.cml. No magnetic field and no Grid section are
! needed. Parallelised with OpenMP.
!
module lorentzcp_module
    use globals_module
    use settings_module
    use basis_class
    use dens_class
    use jtensor_class
    use getkw_class
    use teletype_module
    use stagnation_module, only: solve3, eigenvalues3, write_cml
    !$ use omp_lib
    implicit none

    public lorentz_critical_points
    private

    ! step of the central differences (bohr)
    real(DP), parameter :: FD_STEP = 1.d-3
    ! Newton: convergence of the step (bohr), most iterations
    real(DP), parameter :: CONV = 1.d-9
    integer(I4), parameter :: MAX_ITER = 60
    ! two zeros closer than this are the same (bohr)
    real(DP), parameter :: SAME = 1.d-4
    ! an eigenvalue below this fraction of the largest counts as zero
    real(DP), parameter :: RANK_TOL = 1.d-4

    type cp_t
        real(DP), dimension(3) :: r = 0.d0
        real(DP), dimension(3) :: wr = 0.d0, wi = 0.d0
        real(DP) :: rho = 0.d0, div = 0.d0
        integer(I4) :: rank = 0, signature = 0, nneg = 0
        logical :: focus = .false.
        integer(I4) :: atom = 0
        real(DP) :: dist = 0.d0
    end type

    type lcp_t
        real(DP), dimension(3) :: lo, hi
        real(DP) :: margin, spacing, rho_min
        type(jtensor_t), dimension(:), allocatable :: jt
        type(cp_t), dimension(:), allocatable :: cp
        integer(I4) :: ncp = 0
        integer(I8) :: neval = 0
    end type

contains

    subroutine lorentz_critical_points(input, mol, xdens)
        type(getkw_t) :: input
        type(molecule_t) :: mol
        type(dens_t) :: xdens

        type(lcp_t) :: lc
        type(atom_t), pointer :: atom
        real(DP), dimension(:,:), allocatable :: seeds, found, nuc
        logical, dimension(:), allocatable :: ok
        type(cp_t), dimension(:), allocatable :: pts
        real(DP), dimension(3) :: coord
        integer(I4) :: i, nt, nseed, natoms, nfail
        integer(I8) :: c0, c1, rate

        call msg_out('Critical points of the Lorentz force density')
        call msg_out('*****************************************')
        call getkw(input, 'Lorentz.margin', lc%margin)
        call getkw(input, 'Lorentz.spacing', lc%spacing)
        call getkw(input, 'Lorentz.rho_min', lc%rho_min)
        if (lc%spacing <= 0.d0 .or. lc%margin <= 0.d0) then
            call msg_error('Lorentz.spacing and Lorentz.margin must be positive')
            stop 1
        end if

        natoms=get_natoms(mol)
        allocate(nuc(3,natoms))
        do i=1,natoms
            call get_atom(mol, i, atom)
            call get_coord(atom, coord)
            nuc(:,i)=coord
        end do
        lc%lo=minval(nuc, dim=2)-lc%margin
        lc%hi=maxval(nuc, dim=2)+lc%margin
        write(str_g, '(a,3f10.4)') 'Box from <x,y,z> = ', lc%lo
        call msg_out(str_g)
        write(str_g, '(a,3f10.4)') '      to <x,y,z> = ', lc%hi
        call msg_out(str_g)
        write(str_g, '(a,f8.4,a,es9.2)') 'Spacing of the seed grid = ', &
            lc%spacing, ' bohr, smallest electron density = ', lc%rho_min
        call msg_out(str_g)
        call nl
        if (settings%dryrun) return

        nt=1
        !$ nt=omp_get_max_threads()
        allocate(lc%jt(0:nt-1))
        do i=0,nt-1
            call new_jtensor(lc%jt(i), mol, xdens)
        end do
        call system_clock(c0, rate)

        call make_seeds(lc, mol, xdens, nuc, seeds)
        nseed=size(seeds, 2)
        allocate(pts(nseed), ok(nseed))
        !$omp parallel do default(shared) private(i) schedule(dynamic)
        do i=1,nseed
            call newton(lc, seeds(:,i), pts(i), ok(i))
        end do
        !$omp end parallel do
        nfail=count(.not.ok)

        ! distinct zeros, in the order of the seeds
        allocate(lc%cp(max(1, count(ok))))
        do i=1,nseed
            if (.not.ok(i)) cycle
            if (known(lc, pts(i)%r)) cycle
            lc%ncp=lc%ncp+1
            lc%cp(lc%ncp)=pts(i)
        end do
        do i=1,lc%ncp
            call nearest_atom(nuc, lc%cp(i))
        end do
        call sort_points(lc)
        call system_clock(c1)

        call report(lc, mol, nseed, nfail, real(c1-c0,DP)/real(rate,DP))
        call write_vtp(lc, 'lorentz_cp.vtp')
        call write_cml(mol, 'mol-bohr.cml')

        do i=0,nt-1
            call del_jtensor(lc%jt(i))
        end do
        deallocate(lc%jt, lc%cp, pts, ok, seeds, nuc)
        if (allocated(found)) deallocate(found)
    end subroutine

    ! f at the points r, and the electron density
    subroutine field(lc, r, f, rho)
        type(lcp_t) :: lc
        real(DP), dimension(:,:), intent(in) :: r
        real(DP), dimension(:,:), intent(out) :: f
        real(DP), dimension(:), intent(out) :: rho

        real(DP), dimension(9,size(r,2)) :: tens
        integer(I4) :: q, me, n

        n=size(r,2)
        !$omp atomic
        lc%neval=lc%neval+n
        me=0
        !$ me=omp_get_thread_num()
        call ctensor_batch(lc%jt(me), r, tens, 'total', rho)
        do q=1,n
            f(1,q)=-(tens(8,q)-tens(6,q))/12.d0
            f(2,q)=-(tens(3,q)-tens(7,q))/12.d0
            f(3,q)=-(tens(4,q)-tens(2,q))/12.d0
        end do
    end subroutine

    ! f at r and g(a,c) = df_a/dx_c
    subroutine jacobian(lc, r, f, g, rho)
        type(lcp_t) :: lc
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
        call field(lc, pts, ff, rr)
        f=ff(:,1)
        rho=rr(1)
        do c=1,3
            g(:,c)=(ff(:,2*c)-ff(:,2*c+1))/(2.d0*FD_STEP)
        end do
    end subroutine

    ! The seeds: the nuclei, the centres of the cells in whose corners every
    ! component of f changes sign, and the grid points that are local minima
    ! of |f|
    subroutine make_seeds(lc, mol, xdens, nuc, seeds)
        type(lcp_t) :: lc
        type(molecule_t) :: mol
        type(dens_t) :: xdens
        real(DP), dimension(:,:), intent(in) :: nuc
        real(DP), dimension(:,:), allocatable, intent(out) :: seeds

        integer(I4), parameter :: CHUNK = 256
        ! fractions of the spacing by which the grid is shifted, so that no
        ! grid plane coincides with a symmetry plane of the molecule
        real(DP), dimension(3), parameter :: SHIFT = &
            (/ 0.3819660d0, 0.2360680d0, 0.4142136d0 /)
        integer(I4), dimension(3) :: np
        integer(I4) :: i, j, k, n, q, i0, i1, ntot, ns, a, di, dj, dk
        real(DP), dimension(:,:), allocatable :: r, f
        real(DP), dimension(:), allocatable :: rho, f2
        real(DP), dimension(:,:), allocatable :: tmp
        real(DP), dimension(3) :: origin
        real(DP) :: fmin, fmax
        logical :: change, lowest

        np=int((lc%hi-lc%lo)/lc%spacing)+1
        origin=lc%lo+SHIFT*lc%spacing
        ntot=np(1)*np(2)*np(3)
        allocate(r(3,ntot), f(3,ntot), rho(ntot), f2(ntot))
        do k=1,np(3)
            do j=1,np(2)
                do i=1,np(1)
                    n=i+(j-1)*np(1)+(k-1)*np(1)*np(2)
                    r(:,n)=origin+real((/i-1,j-1,k-1/),DP)*lc%spacing
                end do
            end do
        end do
        write(str_g, '(a,i0,a,i0,a,i0,a,i0,a)') 'Seed grid of ', np(1), &
            ' x ', np(2), ' x ', np(3), ' = ', ntot, ' points'
        call msg_out(str_g)
        !$omp parallel do default(shared) private(i0,i1) schedule(dynamic)
        do i0=1,ntot,CHUNK
            i1=min(ntot, i0+CHUNK-1)
            call field(lc, r(:,i0:i1), f(:,i0:i1), rho(i0:i1))
        end do
        !$omp end parallel do
        f2=sum(f**2, dim=1)

        allocate(tmp(3,size(nuc,2)+2*ntot))
        ns=size(nuc,2)
        ! a little off the nucleus, where the Gaussians are well behaved
        tmp(:,1:ns)=nuc+1.d-3
        do k=1,np(3)-1
            do j=1,np(2)-1
                do i=1,np(1)-1
                    n=i+(j-1)*np(1)+(k-1)*np(1)*np(2)
                    change=.true.
                    lowest=.false.
                    do a=1,3
                        fmin=huge(1.d0)
                        fmax=-huge(1.d0)
                        do dk=0,1
                            do dj=0,1
                                do di=0,1
                                    q=n+di+dj*np(1)+dk*np(1)*np(2)
                                    fmin=min(fmin, f(a,q))
                                    fmax=max(fmax, f(a,q))
                                    lowest=lowest .or. rho(q) >= lc%rho_min
                                end do
                            end do
                        end do
                        if (fmin > 0.d0 .or. fmax < 0.d0) change=.false.
                    end do
                    ! lowest: here, at least one corner with enough density
                    if (change .and. lowest) then
                        ns=ns+1
                        tmp(:,ns)=r(:,n)+0.5d0*lc%spacing
                    end if
                end do
            end do
        end do
        do k=2,np(3)-1
            do j=2,np(2)-1
                do i=2,np(1)-1
                    n=i+(j-1)*np(1)+(k-1)*np(1)*np(2)
                    if (rho(n) < lc%rho_min) cycle
                    lowest=.true.
                    do dk=-1,1
                        do dj=-1,1
                            do di=-1,1
                                q=n+di+dj*np(1)+dk*np(1)*np(2)
                                if (q /= n .and. f2(q) <= f2(n)) lowest=.false.
                            end do
                        end do
                    end do
                    if (lowest) then
                        ns=ns+1
                        tmp(:,ns)=r(:,n)
                    end if
                end do
            end do
        end do
        allocate(seeds(3,ns))
        seeds=tmp(:,1:ns)
        write(str_g, '(i0,a)') ns, ' starting points for Newton''s method'
        call msg_out(str_g)
        call nl
        deallocate(r, f, rho, f2, tmp)
    end subroutine

    ! Newton's method from the seed. A step is at most half the spacing of
    ! the seed grid, and the search is given up when it has moved more than
    ! four spacings from the seed (another seed is closer), has left the box
    ! or has reached a region of too low density.
    subroutine newton(lc, seed, pt, ok)
        type(lcp_t) :: lc
        real(DP), dimension(3), intent(in) :: seed
        type(cp_t), intent(out) :: pt
        logical, intent(out) :: ok

        real(DP), dimension(3) :: r, f, dr
        real(DP), dimension(3,3) :: g
        real(DP) :: rho, len, maxstep
        integer(I4) :: it
        logical :: regular

        ok=.false.
        r=seed
        maxstep=0.5d0*lc%spacing
        do it=1,MAX_ITER
            call jacobian(lc, r, f, g, rho)
            call solve3(g, -f, dr, regular)
            if (.not.regular) return
            len=sqrt(sum(dr**2))
            if (len > maxstep) dr=dr*maxstep/len
            r=r+dr
            if (any(r < lc%lo) .or. any(r > lc%hi)) return
            if (sqrt(sum((r-seed)**2)) > 4.d0*lc%spacing) return
            if (len < CONV) then
                call jacobian(lc, r, f, g, rho)
                if (rho < lc%rho_min) return
                pt%r=r
                pt%rho=rho
                pt%div=g(1,1)+g(2,2)+g(3,3)
                call classify(g, pt)
                ok=.true.
                return
            end if
        end do
    end subroutine

    ! rank and signature of the Jacobian from the real parts of its
    ! eigenvalues; a complex pair makes the point a focus
    subroutine classify(g, pt)
        real(DP), dimension(3,3), intent(in) :: g
        type(cp_t), intent(inout) :: pt

        real(DP) :: big
        integer(I4) :: a

        call eigenvalues3(g, pt%wr, pt%wi)
        big=maxval(sqrt(pt%wr**2+pt%wi**2))
        pt%rank=0
        pt%signature=0
        pt%nneg=0
        do a=1,3
            if (abs(pt%wr(a)) <= RANK_TOL*big) cycle
            pt%rank=pt%rank+1
            if (pt%wr(a) > 0.d0) then
                pt%signature=pt%signature+1
            else
                pt%signature=pt%signature-1
                pt%nneg=pt%nneg+1
            end if
        end do
        pt%focus=any(abs(pt%wi) > RANK_TOL*big)
    end subroutine

    function known(lc, r) result(yes)
        type(lcp_t), intent(in) :: lc
        real(DP), dimension(3), intent(in) :: r
        logical :: yes

        integer(I4) :: i

        yes=.false.
        do i=1,lc%ncp
            if (sum((lc%cp(i)%r-r)**2) < SAME**2) then
                yes=.true.
                return
            end if
        end do
    end function

    subroutine nearest_atom(nuc, pt)
        real(DP), dimension(:,:), intent(in) :: nuc
        type(cp_t), intent(inout) :: pt

        integer(I4) :: i
        real(DP) :: d

        pt%dist=huge(1.d0)
        do i=1,size(nuc,2)
            d=sqrt(sum((nuc(:,i)-pt%r)**2))
            if (d < pt%dist) then
                pt%dist=d
                pt%atom=i
            end if
        end do
    end subroutine

    ! attractors first, then by nearest atom and distance from it
    subroutine sort_points(lc)
        type(lcp_t) :: lc

        integer(I4) :: i, j
        type(cp_t) :: t

        do i=2,lc%ncp
            t=lc%cp(i)
            j=i-1
            do while (j >= 1)
                if (.not.before(t, lc%cp(j))) exit
                lc%cp(j+1)=lc%cp(j)
                j=j-1
            end do
            lc%cp(j+1)=t
        end do
    contains
        function before(a, b) result(yes)
            type(cp_t), intent(in) :: a, b
            logical :: yes

            if (a%signature /= b%signature) then
                yes=a%signature < b%signature
            else if (a%atom /= b%atom) then
                yes=a%atom < b%atom
            else
                yes=a%dist < b%dist
            end if
        end function
    end subroutine

    function type_name(pt) result(name)
        type(cp_t), intent(in) :: pt
        character(8) :: name

        write(name, '(a,i1,a,sp,i2,ss,a)') '(', pt%rank, ',', pt%signature, ')'
        if (pt%focus) name=trim(name) // 'c'
    end function

    subroutine report(lc, mol, nseed, nfail, seconds)
        type(lcp_t) :: lc
        type(molecule_t) :: mol
        integer(I4), intent(in) :: nseed, nfail
        real(DP), intent(in) :: seconds

        type(atom_t), pointer :: atom
        character(2) :: symbol
        integer(I4) :: fd, i, k, u
        integer(I4), dimension(0:3) :: nk
        integer(I4) :: lowrank, total
        character(len=*), parameter :: HEAD = &
            '#   n  type            x            y            z   &
            &nearest atom  distance           rho         div f   &
            &eigenvalues of the Jacobian (real parts; imaginary part of a pair)'

        nk=0
        lowrank=0
        do i=1,lc%ncp
            if (lc%cp(i)%rank == 3) then
                nk(lc%cp(i)%nneg)=nk(lc%cp(i)%nneg)+1
            else
                lowrank=lowrank+1
            end if
        end do
        total=-nk(3)+nk(2)-nk(1)+nk(0)

        call getfd(fd)
        open(fd, file='lorentz_cp.txt', status='unknown')
        do k=1,2
            if (k == 1) then
                u=6
            else
                u=fd
            end if
            if (k == 2) then
                write(u, '(a)') '# Critical points of the isotropically &
                    &averaged Lorentz force density per B^2'
                write(u, '(a)') '# coordinates and distances in bohr, the &
                    &rest in atomic units'
            end if
            write(u, '(a)') HEAD
            do i=1,lc%ncp
                call get_atom(mol, lc%cp(i)%atom, atom)
                call get_symbol(atom, symbol)
                write(u, '(i5,2x,a8,3f13.7,3x,a2,i4,f13.7,2es14.5,3es14.5,es12.3)') &
                    i, type_name(lc%cp(i)), lc%cp(i)%r, symbol, &
                    lc%cp(i)%atom, lc%cp(i)%dist, lc%cp(i)%rho, &
                    lc%cp(i)%div, lc%cp(i)%wr, maxval(abs(lc%cp(i)%wi))
            end do
            write(u, '(a)') '#'
            write(u, '(a,i0)') '# critical points: ', lc%ncp
            write(u, '(a,i6)') '#   (3,-3) attractors, n3 = ', nk(3)
            write(u, '(a,i6)') '#   (3,-1) saddles,    n2 = ', nk(2)
            write(u, '(a,i6)') '#   (3,+1) saddles,    n1 = ', nk(1)
            write(u, '(a,i6)') '#   (3,+3) repellers,  n0 = ', nk(0)
            write(u, '(a,i6)') '#   of lower rank           ', lowrank
            write(u, '(a,i0)') '# sum of the indices, -n3 + n2 - n1 + n0 = ', &
                total
        end do
        call closefd(fd)
        call nl
        write(str_g, '(i0,a,i0,a)') nseed, ' Newton searches, ', nfail, &
            ' without a zero inside the box'
        call msg_out(str_g)
        write(str_g, '(i0,a,f8.1,a)') lc%neval, &
            ' evaluations of the current density tensor, ', seconds, ' s'
        call msg_out(str_g)
        call msg_out('written to lorentz_cp.txt, lorentz_cp.vtp and &
            &mol-bohr.cml')
        call nl
    end subroutine

    ! The points for ParaView. Arrays: signature (-3, -1, 1, 3), rank,
    ! negative (number of negative eigenvalues), focus (0 or 1), rho, div_f.
    subroutine write_vtp(lc, fname)
        type(lcp_t) :: lc
        character(*), intent(in) :: fname

        integer(I4) :: fd, i, n

        n=lc%ncp
        call getfd(fd)
        open(fd, file=trim(fname), status='unknown')
        write(fd, '(a)') '<?xml version="1.0"?>'
        write(fd, '(a)') '<VTKFile type="PolyData" version="0.1" &
            &byte_order="LittleEndian">'
        write(fd, '(a)') '<PolyData>'
        write(fd, '(a,i0,a,i0,a)') '<Piece NumberOfPoints="', n, &
            '" NumberOfVerts="', n, '" NumberOfLines="0" NumberOfStrips="0" &
            &NumberOfPolys="0">'
        write(fd, '(a)') '<PointData Scalars="signature">'
        write(fd, '(a)') '<DataArray type="Int32" Name="signature" &
            &format="ascii">'
        if (n > 0) write(fd, '(20i3)') lc%cp(1:n)%signature
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '<DataArray type="Int32" Name="rank" format="ascii">'
        if (n > 0) write(fd, '(20i3)') lc%cp(1:n)%rank
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '<DataArray type="Int32" Name="negative" &
            &format="ascii">'
        if (n > 0) write(fd, '(20i3)') lc%cp(1:n)%nneg
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '<DataArray type="Int32" Name="focus" format="ascii">'
        if (n > 0) write(fd, '(20i3)') (merge(1, 0, lc%cp(i)%focus), i=1,n)
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '<DataArray type="Float64" Name="rho" format="ascii">'
        if (n > 0) write(fd, '(4es16.7)') lc%cp(1:n)%rho
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '<DataArray type="Float64" Name="div_f" &
            &format="ascii">'
        if (n > 0) write(fd, '(4es16.7)') lc%cp(1:n)%div
        write(fd, '(a)') '</DataArray>'
        write(fd, '(a)') '</PointData>'
        write(fd, '(a)') '<Points>'
        write(fd, '(a)') '<DataArray type="Float64" NumberOfComponents="3" &
            &format="ascii">'
        do i=1,n
            write(fd, '(3f16.9)') lc%cp(i)%r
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

end module

! vim:et:sw=4:ts=4
