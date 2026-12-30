!
! The field-integrated current density and its stream function
! (calc=streamfunction).
!
! The current density is integrated along the magnetic field,
!
!   K(x,y) = int J(x e1 + y e2 + h b) dh,
!
! with b the unit vector of the field and e1, e2, b right-handed; only the two
! components perpendicular to the field are kept. When J is divergence free
! and vanishes at both ends of the integration, K is a divergence-free vector
! field in the plane, so it has a stream function psi:
!
!   K_x = dpsi/dy,   K_y = -dpsi/dx,   psi = 0 far from the molecule.
!
! The contour lines of psi are the flow lines of K. They are closed, and the
! difference of psi between two lines is the current that flows between them.
! psi at a point is the net current through a half plane along the field from
! that point to the outside, the number that calc=integral gives, with the
! same sign: diatropic positive. J is the vector that GIMIC writes to
! jvec.vti; it circulates in the right-handed sense around the field where the
! current is diatropic, and there psi has a maximum.
!
! psi is not obtained from the values of K at the grid points but from the
! currents through the edges between neighbouring points, by quadrature
! (Simpson) along each edge: K varies fast close to the nuclei. In a finite
! basis set J is not exactly divergence free, and the currents through the
! four edges of a grid cell do not add up to zero. psi is the least-squares
! solution for all edges. The matrix of these equations is the Laplacian of
! the grid with free borders, which cosines diagonalise, so that they are
! solved directly. What is left over is reported.
!
module streamfunction_module
    use globals_module
    use settings_module
    use basis_class
    use dens_class
    use getkw_class
    use teletype_module
    use vtkplot_module
    use vortex_module
    implicit none

    public stream_function
    private

    ! extrema of psi below this are not listed (nA/T)
    real(DP), parameter :: PSI_MIN = 1.d-2

    type stream_t
        type(vortex_t) :: vx
        ! the grid: first point, step, number of points along e1 and e2
        real(DP), dimension(2) :: q0, step
        integer(I4), dimension(2) :: n
        ! height of the plane of the output: mean height of the nuclei
        real(DP) :: h0
        real(DP), dimension(2) :: hgt
        ! at the grid points: K (2,n1,n2) and psi, in atomic units
        real(DP), dimension(:,:,:), allocatable :: k
        real(DP), dimension(:,:), allocatable :: psi
        ! errors, see check_errors
        real(DP) :: path_err, rim, krim, jend, kmax
    end type

contains

    subroutine stream_function(input, mol, xdens, spin)
        type(getkw_t) :: input
        type(molecule_t) :: mol
        type(dens_t) :: xdens
        character(*), intent(in), optional :: spin

        type(stream_t) :: st
        character(8) :: tag, op
        ! current through the edges along e1 and along e2
        real(DP), dimension(:,:), allocatable :: g1, g2

        tag=''
        op='total'
        if (present(spin)) then
            tag=spin
            op=spin
        end if
        call msg_out('Integrating the current density along the field')
        call msg_out('*****************************************')
        if (present(spin)) call msg_out('Spin case: ' // trim(spin))
        call setup(st, input, mol, .not.present(spin))
        if (settings%dryrun) return

        allocate(g1(st%n(1)-1,st%n(2)), g2(st%n(1),st%n(2)-1))
        call edge_currents(st, mol, xdens, trim(op), g1, g2)
        call solve(st, g1, g2)
        call check_errors(st, g1, g2)
        call report(st)
        call write_text(st, mol, 'streamfunction' // trim(tag) // '.txt')
        call write_vts(st, 'streamfunction' // trim(tag) // '.vts')
        call msg_out('Written to streamfunction' // trim(tag) // '.txt and .vts')
        call nl
    end subroutine

    ! the frame, the grid and the quadrature along the field
    subroutine setup(st, input, mol, verbose)
        type(stream_t) :: st
        type(getkw_t) :: input
        type(molecule_t) :: mol
        logical, intent(in) :: verbose

        type(atom_t), pointer :: atom
        real(DP), dimension(3) :: coord, xaxis
        real(DP), dimension(2,3) :: box
        real(DP), dimension(2) :: rng
        real(DP) :: margin, spacing, height, hspacing, x
        integer(I4) :: i, c

        margin=6.d0
        spacing=0.2d0
        height=8.d0
        hspacing=0.1d0
        call getkw(input, 'Streamfunction.margin', margin)
        call getkw(input, 'Streamfunction.spacing', spacing)
        call getkw(input, 'Streamfunction.height', height)
        call getkw(input, 'Streamfunction.height_spacing', hspacing)
        if (margin <= 0.d0 .or. spacing <= 0.d0 .or. height <= 0.d0 .or. &
            hspacing <= 0.d0) then
            call msg_error('Streamfunction: margin, spacing, height and &
                &height_spacing must be positive')
            stop 1
        end if

        ! the coordinates of the map are those of the molecule
        st%vx%start=0.d0
        call field_direction('calc=streamfunction', st%vx%b)
        if (keyword_is_set(input, 'Streamfunction.xaxis')) then
            call getkw(input, 'Streamfunction.xaxis', xaxis)
            x=dot_product(xaxis, st%vx%b)
            if (sum(xaxis**2)-x**2 <= 1.d-6*sum(xaxis**2)) then
                call msg_error('Streamfunction.xaxis is zero or parallel to &
                    &the field')
                stop 1
            end if
            call field_frame(st%vx, xaxis)
        else
            call field_frame(st%vx)
        end if

        st%h0=0.d0
        do i=1,get_natoms(mol)
            call get_atom(mol, i, atom)
            call get_coord(atom, coord)
            coord=(/dot_product(coord, st%vx%e1), &
                dot_product(coord, st%vx%e2), dot_product(coord, st%vx%b)/)
            if (i == 1) then
                box(1,:)=coord
                box(2,:)=coord
            else
                box(1,:)=min(box(1,:), coord)
                box(2,:)=max(box(2,:), coord)
            end if
            st%h0=st%h0+coord(3)/real(get_natoms(mol),DP)
        end do
        box(1,1:2)=box(1,1:2)-margin
        box(2,1:2)=box(2,1:2)+margin
        if (keyword_is_set(input, 'Streamfunction.xrange')) then
            call getkw(input, 'Streamfunction.xrange', rng)
            box(:,1)=rng
        end if
        if (keyword_is_set(input, 'Streamfunction.yrange')) then
            call getkw(input, 'Streamfunction.yrange', rng)
            box(:,2)=rng
        end if
        do c=1,2
            if (box(2,c) <= box(1,c)) then
                call msg_error('Streamfunction: xrange and yrange must be &
                    &[low, high] with low < high')
                stop 1
            end if
            st%n(c)=max(3, nint((box(2,c)-box(1,c))/spacing)+1)
            st%step(c)=(box(2,c)-box(1,c))/real(st%n(c)-1,DP)
            st%q0(c)=box(1,c)
        end do
        st%hgt=(/box(1,3)-height, box(2,3)+height/)
        call field_quadrature(st%vx, st%hgt, hspacing)

        if (.not.verbose) return
        write(str_g, '(a,3f12.6)') 'Field direction         :', st%vx%b
        call msg_out(str_g)
        write(str_g, '(a,3f12.6)') 'Horizontal axis x       :', st%vx%e1
        call msg_out(str_g)
        write(str_g, '(a,3f12.6)') 'Vertical axis y         :', st%vx%e2
        call msg_out(str_g)
        write(str_g, '(a,2f9.3,a,i0,a,f7.4,a)') 'Range of x              :', &
            box(:,1), ' bohr (', st%n(1), ' points,', st%step(1), ' apart)'
        call msg_out(str_g)
        write(str_g, '(a,2f9.3,a,i0,a,f7.4,a)') 'Range of y              :', &
            box(:,2), ' bohr (', st%n(2), ' points,', st%step(2), ' apart)'
        call msg_out(str_g)
        write(str_g, '(a,2f9.3,a,i0,a)') 'Integrated along it from:', &
            st%hgt, ' bohr (', size(st%vx%h), ' points)'
        call msg_out(str_g)
        write(str_g, '(a,es10.2)') 'Points in space         :', &
            real(size(st%vx%h),DP)*(3.d0*real(st%n(1),DP)*real(st%n(2),DP) &
            -real(st%n(1)+st%n(2),DP))
        call msg_out(str_g)
        call nl
    end subroutine

    ! K at the grid points, and the change of psi along every edge between
    ! neighbouring points by Simpson's rule:
    ! g1(i,j)=psi(i+1,j)-psi(i,j), g2(i,j)=psi(i,j+1)-psi(i,j)
    subroutine edge_currents(st, mol, xdens, op, g1, g2)
        type(stream_t) :: st
        type(molecule_t) :: mol
        type(dens_t) :: xdens
        character(*), intent(in) :: op
        real(DP), dimension(:,:), intent(out) :: g1, g2

        real(DP), dimension(:,:), allocatable :: p, k
        real(DP), dimension(3) :: jend
        integer(I4) :: i, j, m, n1, n2

        n1=st%n(1)
        n2=st%n(2)
        allocate(st%k(2,n1,n2), st%psi(n1,n2))

        allocate(p(2,n1*n2), k(2,n1*n2))
        do j=1,n2
            do i=1,n1
                p(:,i+(j-1)*n1)=st%q0+st%step*real((/i-1, j-1/),DP)
            end do
        end do
        call kfield(st%vx, mol, xdens, p, k, op, jend(1))
        st%k=reshape(k, (/2, n1, n2/))
        deallocate(p, k)

        ! midpoints of the edges along e1: the current crosses along e2
        allocate(p(2,(n1-1)*n2), k(2,(n1-1)*n2))
        do j=1,n2
            do i=1,n1-1
                p(:,i+(j-1)*(n1-1))=st%q0+ &
                    st%step*(/real(i,DP)-0.5d0, real(j-1,DP)/)
            end do
        end do
        call kfield(st%vx, mol, xdens, p, k, op, jend(2))
        do j=1,n2
            do i=1,n1-1
                m=i+(j-1)*(n1-1)
                g1(i,j)=-st%step(1)/6.d0* &
                    (st%k(2,i,j)+4.d0*k(2,m)+st%k(2,i+1,j))
            end do
        end do
        deallocate(p, k)

        allocate(p(2,n1*(n2-1)), k(2,n1*(n2-1)))
        do j=1,n2-1
            do i=1,n1
                p(:,i+(j-1)*n1)=st%q0+ &
                    st%step*(/real(i-1,DP), real(j,DP)-0.5d0/)
            end do
        end do
        call kfield(st%vx, mol, xdens, p, k, op, jend(3))
        do j=1,n2-1
            do i=1,n1
                m=i+(j-1)*n1
                g2(i,j)=st%step(2)/6.d0* &
                    (st%k(1,i,j)+4.d0*k(1,m)+st%k(1,i,j+1))
            end do
        end do
        deallocate(p, k)
        st%jend=maxval(jend)
        st%kmax=sqrt(maxval(st%k(1,:,:)**2+st%k(2,:,:)**2))
    end subroutine

    ! the least-squares psi for g1 and g2, with a mean of zero on the border
    subroutine solve(st, g1, g2)
        type(stream_t) :: st
        real(DP), dimension(:,:), intent(in) :: g1, g2

        real(DP), dimension(:,:), allocatable :: rhs, c1, c2
        real(DP), dimension(:), allocatable :: l1, l2
        real(DP) :: w1, w2, border
        integer(I4) :: i, j, n1, n2

        n1=st%n(1)
        n2=st%n(2)
        ! every edge stands for the same area: weights 1/length^2
        w1=1.d0/st%step(1)**2
        w2=1.d0/st%step(2)**2
        allocate(rhs(n1,n2), c1(n1,n1), c2(n2,n2), l1(n1), l2(n2))
        rhs=0.d0
        rhs(1:n1-1,:)=rhs(1:n1-1,:)-w1*g1
        rhs(2:n1,:)=rhs(2:n1,:)+w1*g1
        rhs(:,1:n2-1)=rhs(:,1:n2-1)-w2*g2
        rhs(:,2:n2)=rhs(:,2:n2)+w2*g2

        call cosines(c1, l1)
        call cosines(c2, l2)
        rhs=matmul(transpose(c1), matmul(rhs, c2))
        do j=1,n2
            do i=1,n1
                if (i == 1 .and. j == 1) then
                    rhs(i,j)=0.d0
                else
                    rhs(i,j)=rhs(i,j)/(w1*l1(i)+w2*l2(j))
                end if
            end do
        end do
        st%psi=matmul(c1, matmul(rhs, transpose(c2)))

        border=sum(st%psi(:,1))+sum(st%psi(:,n2)) &
            +sum(st%psi(1,2:n2-1))+sum(st%psi(n1,2:n2-1))
        st%psi=st%psi-border/real(2*(n1+n2)-4,DP)
    end subroutine

    ! orthonormal eigenvectors (columns of c) and eigenvalues of the matrix
    ! of second differences with free ends
    subroutine cosines(c, l)
        real(DP), dimension(:,:), intent(out) :: c
        real(DP), dimension(:), intent(out) :: l

        integer(I4) :: i, k, n
        real(DP) :: pi

        pi=acos(-1.d0)
        n=size(l)
        do k=1,n
            l(k)=2.d0-2.d0*cos(pi*real(k-1,DP)/real(n,DP))
            do i=1,n
                c(i,k)=sqrt(2.d0/real(n,DP))* &
                    cos(pi*real(k-1,DP)*(real(i,DP)-0.5d0)/real(n,DP))
            end do
        end do
        c(:,1)=sqrt(1.d0/real(n,DP))
    end subroutine

    ! path_err: the largest difference between psi summed up from the first
    ! corner along e1 and then e2, and along e2 and then e1; it is the current
    ! that the divergence of J creates or removes in between.
    ! rim: the largest |psi| on the border, where it should be zero.
    ! krim: the largest |K| on the border; the map is too small if it is not
    ! negligible.
    subroutine check_errors(st, g1, g2)
        type(stream_t) :: st
        real(DP), dimension(:,:), intent(in) :: g1, g2

        real(DP), dimension(:,:), allocatable :: a, b
        integer(I4) :: i, j, n1, n2

        n1=st%n(1)
        n2=st%n(2)
        allocate(a(n1,n2), b(n1,n2))
        a(1,1)=0.d0
        do i=2,n1
            a(i,1)=a(i-1,1)+g1(i-1,1)
        end do
        do j=2,n2
            a(:,j)=a(:,j-1)+g2(:,j-1)
        end do
        b(1,1)=0.d0
        do j=2,n2
            b(1,j)=b(1,j-1)+g2(1,j-1)
        end do
        do i=2,n1
            b(i,:)=b(i-1,:)+g1(i-1,:)
        end do
        st%path_err=maxval(abs(a-b))
        st%rim=max(maxval(abs(st%psi(:,1))), maxval(abs(st%psi(:,n2))), &
            maxval(abs(st%psi(1,:))), maxval(abs(st%psi(n1,:))))
        st%krim=sqrt(max(maxval(sum(st%k(:,:,1)**2, 1)), &
            maxval(sum(st%k(:,:,n2)**2, 1)), &
            maxval(sum(st%k(:,1,:)**2, 1)), maxval(sum(st%k(:,n1,:)**2, 1))))
    end subroutine

    subroutine report(st)
        type(stream_t) :: st

        character(16) :: unit
        character(10) :: sense
        real(DP), dimension(2) :: q, d
        real(DP) :: p, curv, floor
        integer(I4) :: i, j

        unit=' ' // trim(current_unit)
        write(str_g, '(a,2f12.4,a)') &
            'Smallest and largest value of the stream function :', &
            au2si(minval(st%psi)), au2si(maxval(st%psi)), unit
        call msg_out(str_g)
        write(str_g, '(a,f12.4,a)') &
            'Largest difference between two paths (divergence) :', &
            au2si(st%path_err), unit
        call msg_out(str_g)
        write(str_g, '(a,f12.4,a)') &
            'Largest value on the border of the map            :', &
            au2si(st%rim), unit
        call msg_out(str_g)
        write(str_g, '(a,es12.2,a)') &
            'Largest integrated current on the border          :', &
            au2si(st%krim), trim(unit) // ' per bohr'
        call msg_out(str_g)
        write(str_g, '(a,es12.2,a)') &
            'Largest current density at the ends of the heights:', &
            au2si(st%jend), trim(unit) // ' per bohr^2'
        call msg_out(str_g)
        ! the current outside falls off over about one bohr
        if (st%krim > 0.02d0*maxval(abs(st%psi))) then
            call msg_warn('The current does not vanish at the border of the &
                &map: the zero of the stream function')
            call msg_warn('is arbitrary, only differences are currents. Use &
                &a larger Streamfunction.margin')
        end if
        if (st%path_err > 0.1d0*(maxval(st%psi)-minval(st%psi))) then
            call msg_warn('The current is far from divergence free, the &
                &stream function is a rough')
            call msg_warn('approximation. Use a smaller spacing or a larger &
                &basis set' // ' (and gauge-including orbitals)')
        end if
        if (st%jend > 1.d-3*st%kmax) then
            call msg_warn('The current does not vanish at the ends of the &
                &integration along the field:')
            call msg_warn('use a larger Streamfunction.height')
        end if
        call nl

        call msg_out('Vortices of the field-integrated current: the strength &
            &is the net current')
        call msg_out('between the centre and the outside')
        call msg_out('           x           y        strength   ' // &
            trim(current_unit))
        floor=max(st%rim, st%path_err, PSI_MIN/au2si(1.d0))
        do j=2,st%n(2)-1
            do i=2,st%n(1)-1
                p=st%psi(i,j)
                if (abs(p) < floor) cycle
                ! >= on one half of the neighbours: two equal points count once
                if (is_peak(st%psi(i-1:i+1,j-1:j+1))) then
                    sense='diatropic'
                else if (is_peak(-st%psi(i-1:i+1,j-1:j+1))) then
                    sense='paratropic'
                else
                    cycle
                end if
                d=0.d0
                curv=st%psi(i+1,j)-2.d0*p+st%psi(i-1,j)
                if (curv /= 0.d0) d(1)=-0.5d0*(st%psi(i+1,j)-st%psi(i-1,j))/curv
                curv=st%psi(i,j+1)-2.d0*p+st%psi(i,j-1)
                if (curv /= 0.d0) d(2)=-0.5d0*(st%psi(i,j+1)-st%psi(i,j-1))/curv
                p=p+0.25d0*(d(1)*(st%psi(i+1,j)-st%psi(i-1,j)) &
                    +d(2)*(st%psi(i,j+1)-st%psi(i,j-1)))
                q=st%q0+st%step*(real((/i-1, j-1/),DP)+d)
                write(str_g, '(2f12.4,f16.4,3x,a)') q, au2si(p), sense
                call msg_out(str_g)
            end do
        end do
        call nl
    end subroutine

    function is_peak(f) result(peak)
        real(DP), dimension(3,3), intent(in) :: f
        logical :: peak

        peak=all(f(:,1) <= f(2,2)) .and. f(1,2) <= f(2,2) .and. &
            all(f(:,3) < f(2,2)) .and. f(3,2) < f(2,2)
    end function

    subroutine write_text(st, mol, fname)
        type(stream_t) :: st
        type(molecule_t) :: mol
        character(*), intent(in) :: fname

        type(atom_t), pointer :: atom
        character(2) :: sym
        real(DP), dimension(3) :: coord
        real(DP) :: au
        integer(I4) :: i, j, fd

        au=au2si(1.d0)
        call getfd(fd)
        open(fd, file=fname, status='replace')
        write(fd, '(a)') '# current density integrated along the magnetic &
            &field and its stream function (calc=streamfunction)'
        write(fd, '(a)') '# lengths in bohr, psi in ' // trim(current_unit) // &
            ' (diatropic positive), K in ' // trim(current_unit) // &
            ' per bohr (direction as in jvec.vti)'
        write(fd, '(a,3f16.10)') '# field ', st%vx%b
        write(fd, '(a,3f16.10)') '# xaxis ', st%vx%e1
        write(fd, '(a,3f16.10)') '# yaxis ', st%vx%e2
        write(fd, '(a,2f14.6)') '# height ', st%hgt
        write(fd, '(a,2i8)') '# points ', st%n
        write(fd, '(a,es14.6)') '# path_difference ', st%path_err*au
        write(fd, '(a,es14.6)') '# border ', st%rim*au
        write(fd, '(a,a)') '# unit ', trim(current_unit)
        do i=1,get_natoms(mol)
            call get_atom(mol, i, atom)
            call get_coord(atom, coord)
            call get_symbol(atom, sym)
            write(fd, '(a,a2,3f14.8)') '# atom ', sym, &
                dot_product(coord, st%vx%e1), dot_product(coord, st%vx%e2), &
                dot_product(coord, st%vx%b)
        end do
        write(fd, '(a)') '#          x             y               psi        &
            &       K_x               K_y'
        do j=1,st%n(2)
            do i=1,st%n(1)
                write(fd, '(2f14.6,3es18.8)') &
                    st%q0+st%step*real((/i-1, j-1/),DP), &
                    st%psi(i,j)*au, st%k(:,i,j)*au
            end do
            write(fd, '(a)') ''
        end do
        call closefd(fd)
    end subroutine

    ! A StructuredGrid holds the positions of the points, so the map lies at
    ! its place in the molecule for any direction of the field.
    subroutine write_vts(st, fname)
        type(stream_t) :: st
        character(*), intent(in) :: fname

        real(real32), dimension(:,:,:), allocatable :: xyz, kv
        real(real32), dimension(:,:), allocatable :: psi
        character(64) :: extent
        character(16) :: order
        integer(I4) :: i, j, fd
        integer(int64) :: np
        real(DP), dimension(2) :: q
        integer(int8), dimension(4) :: bytes

        allocate(xyz(3,st%n(1),st%n(2)), kv(3,st%n(1),st%n(2)), &
            psi(st%n(1),st%n(2)))
        do j=1,st%n(2)
            do i=1,st%n(1)
                q=st%q0+st%step*real((/i-1, j-1/),DP)
                xyz(:,i,j)=real(q(1)*st%vx%e1+q(2)*st%vx%e2+st%h0*st%vx%b, real32)
                kv(:,i,j)=real(au2si(1.d0)*(st%k(1,i,j)*st%vx%e1 &
                    +st%k(2,i,j)*st%vx%e2), real32)
                psi(i,j)=real(au2si(st%psi(i,j)), real32)
            end do
        end do
        np=int(st%n(1),int64)*int(st%n(2),int64)
        bytes=transfer(1_I4, bytes)
        order='BigEndian'
        if (bytes(1) == 1) order='LittleEndian'
        write(extent, '(5(i0,1x),i0)') 0, st%n(1)-1, 0, st%n(2)-1, 0, 0

        call getfd(fd)
        open(fd, file=fname, access='stream', form='unformatted', &
            status='replace')
        call put(fd, '<?xml version="1.0"?>')
        call put(fd, '<VTKFile type="StructuredGrid" version="1.0" byte_order="' &
            // trim(order) // '" header_type="UInt64">')
        call put(fd, '  <StructuredGrid WholeExtent="' // trim(extent) // '">')
        call put(fd, '    <Piece Extent="' // trim(extent) // '">')
        call put(fd, '      <PointData Scalars="psi" Vectors="K">')
        call put_dataarray(fd, 'psi', 1, 0_int64)
        call put_dataarray(fd, 'K', 3, 8+4*np)
        call put(fd, '      </PointData>')
        call put(fd, '      <Points>')
        call put_dataarray(fd, 'Points', 3, 16+16*np)
        call put(fd, '      </Points>')
        call put(fd, '    </Piece>')
        call put(fd, '  </StructuredGrid>')
        call put(fd, '  <AppendedData encoding="raw">')
        write(fd) '_', 4*np, psi, 12*np, kv, 12*np, xyz, new_line('a')
        call put(fd, '  </AppendedData>')
        call put(fd, '</VTKFile>')
        call closefd(fd)
    end subroutine

end module

! vim:et:sw=4:ts=4
