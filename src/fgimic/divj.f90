!
! Divergence of the current density, div J, by central finite differences.
!
! For every grid point r the current density is evaluated at the six points
! r +- h*e_x, r +- h*e_y, r +- h*e_z, and
!
!   div J(r) = sum_a [J_a(r + h*e_a) - J_a(r - h*e_a)] / (2h)
!
! The stencil is built around each point separately, so the result does not
! depend on the kind of grid: evenly spaced, quadrature or read from a file.
! The step h is Advanced.divj_step (in bohr).
!
! The same six evaluations give all nine derivatives G(a,c) = dJ_a/dx_c, so
! with Essential.vorticity=on the vorticity w = curl J, its component along
! the magnetic field and the Q criterion
!
!   Q = 1/2 (|W|^2 - |S|^2) = -1/2 sum_ac G(a,c) G(c,a),
!
! with S and W the symmetric and antisymmetric parts of G, are written as
! well (see vorticity_plots). Q > 0 where rotation dominates over strain.
!
! With Essential.lorentz=on the six tensors also give the divergence of the
! isotropically averaged Lorentz force density f (see tensor_parts_plots in
! jfield.f90),
!
!   div f = -1/12 sum_abc eps_abc dT(b,c)/dx_a,
!
! which does not depend on the direction of the field (see dial_plots).
!
! Parallelised with OpenMP only.
!
module divj_class
    use globals_module
    use settings_module
    use jtensor_class
    use jfield_class
    use dens_class
    use grid_class
    use basis_class
    use teletype_module
    implicit none

    type divj_t
        real(DP), dimension(3) :: b
        real(DP) :: step
        ! in the order of the grid points
        real(DP), dimension(:), allocatable :: div
        ! G(a,c) = dJ_a/dx_c at element a+3*(c-1), with vorticity=on
        real(DP), dimension(:,:), allocatable :: jac
        ! divergence of the Lorentz force density, with lorentz=on
        real(DP), dimension(:), allocatable :: dial
        type(grid_t), pointer :: grid
    end type

    public divj_t, new_divj, del_divj, calc_divj, divj_plots, vorticity_plots
    public dial_plots
    private

contains

    subroutine new_divj(this, g, magnet)
        type(divj_t) :: this
        type(grid_t), target :: g
        real(DP), dimension(3), intent(in) :: magnet

        integer(I4) :: i, j, k

        this%b=magnet
        this%grid=>g
        this%step=settings%divj_step

        if (this%step <= 0.d0) then
            call msg_error('new_divj(): Advanced.divj_step must be positive!')
            stop 1
        end if

        call get_grid_size(g, i, j, k)
        allocate(this%div(i*j*k))
        this%div=0.d0
        if (settings%vorticity) then
            allocate(this%jac(9,i*j*k))
            this%jac=0.d0
        end if
        if (settings%lorentz) then
            allocate(this%dial(i*j*k))
            this%dial=0.d0
        end if

        write(str_g, '(a,es10.3,a)') 'Central differences, step = ', &
            this%step, ' bohr'
        call msg_info(str_g)
        call nl
    end subroutine

    subroutine del_divj(this)
        type(divj_t), intent(inout) :: this

        deallocate(this%div)
        if (allocated(this%jac)) deallocate(this%jac)
        if (allocated(this%dial)) deallocate(this%dial)
        nullify(this%grid)
    end subroutine

    subroutine calc_divj(this, mol, xdens, spin)
        type(divj_t) :: this
        type(molecule_t) :: mol
        type(dens_t) :: xdens
        character(*), optional :: spin

        integer(I4) :: i, j, k, p1, p2, p3
        integer(I4) :: n, nn, ip, a, c, q
        integer(I4) :: npts
        logical :: full, want_dial
        real(DP) :: h, jp, jm
        real(DP), dimension(3) :: r
        real(DP), dimension(:,:), allocatable :: coords, tens
        character(8) :: spincase
        type(jtensor_t) :: jt
        type(jfield_t) :: jf

        if (present(spin)) then
            spincase=spin
        else
            spincase='total'
        end if

        h=this%step
        full=allocated(this%jac)
        want_dial=allocated(this%dial)
        call get_grid_size(this%grid, p1, p2, p3)
        npts=p1*p2*p3


        ! six evaluations of J per grid point
        call new_jfield(jf, this%grid, this%b)
        call jfield_eta(jf, mol, xdens, 6.d0)
        call del_jfield(jf)

        !$omp parallel default(none) &
        !$omp private(jt,coords,tens,n,nn,ip,i,j,k,a,c,q,r,jp,jm) &
        !$omp shared(this,mol,xdens,spincase,npts,h,full,want_dial)
        call new_jtensor(jt, mol, xdens)
        allocate(coords(3,6*JT_BLOCK), tens(9,6*JT_BLOCK))

        !$omp do schedule(static)
        do n=1,npts,JT_BLOCK
            nn=min(JT_BLOCK, npts-n+1)
            ! point ip, direction a: +h at column 6*(ip-1)+2*a-1, -h at the
            ! next one
            do ip=1,nn
                call get_grid_index(this%grid, n+ip-1, i, j, k)
                r=gridpoint(this%grid, i, j, k)
                do a=1,3
                    q=6*(ip-1)+2*a-1
                    coords(:,q)=r
                    coords(a,q)=r(a)+h
                    coords(:,q+1)=r
                    coords(a,q+1)=r(a)-h
                end do
            end do
            call ctensor_batch(jt, coords(:,1:6*nn), tens(:,1:6*nn), spincase)
            do ip=1,nn
                this%div(n+ip-1)=0.d0
                do a=1,3
                    q=6*(ip-1)+2*a-1
                    ! J_a = sum_b T(a,b) B_b, T(a,b) = tens(a+3*(b-1))
                    jp=dot_product(tens(a:9:3,q), this%b)
                    jm=dot_product(tens(a:9:3,q+1), this%b)
                    this%div(n+ip-1)=this%div(n+ip-1)+(jp-jm)/(2.d0*h)
                end do
                if (want_dial) then
                    ! a = 1, 2, 3 with (b,c) = (2,3), (3,1), (1,2):
                    ! T(b,c) - T(c,b) at the points displaced along a
                    q=6*(ip-1)
                    this%dial(n+ip-1)=-( &
                        (tens(8,q+1)-tens(6,q+1)) - (tens(8,q+2)-tens(6,q+2)) + &
                        (tens(3,q+3)-tens(7,q+3)) - (tens(3,q+4)-tens(7,q+4)) + &
                        (tens(4,q+5)-tens(2,q+5)) - (tens(4,q+6)-tens(2,q+6)) &
                        )/(24.d0*h)
                end if
                if (.not.full) cycle
                ! dJ_a/dx_c from the points displaced along c
                do c=1,3
                    q=6*(ip-1)+2*c-1
                    do a=1,3
                        jp=dot_product(tens(a:9:3,q), this%b)
                        jm=dot_product(tens(a:9:3,q+1), this%b)
                        this%jac(a+3*(c-1),n+ip-1)=(jp-jm)/(2.d0*h)
                    end do
                end do
            end do
        end do
        !$omp end do

        deallocate(coords, tens)
        call del_jtensor(jt)
        !$omp end parallel
    end subroutine

    ! Write div J to divj.txt (all grids), divj.vti (evenly spaced grids) and
    ! divj.vtu (file and quadrature grids, if the mesh grid.1.ele is there).
    ! Coordinates and div J are in atomic units.
    subroutine divj_plots(this, tag)
        use vtkplot_module
        type(divj_t), intent(inout) :: this
        character(*), optional :: tag

        integer(I4) :: i, j, k, p1, p2, p3, n, np, fd
        integer(int32) :: ncells, dummy1, dummy2
        integer(int32), allocatable :: cells(:,:)
        real(DP), allocatable :: val(:,:,:)
        real(DP), allocatable :: xyz(:,:)
        real(DP) :: dmax, drms
        real(DP), dimension(3) :: rmax
        character(BUFLEN) :: base
        logical :: is_regular, elements_exists

        if (present(tag)) then
            base='divj' // trim(tag)
        else
            base='divj'
        end if

        call get_grid_size(this%grid, p1, p2, p3)
        np=p1*p2*p3

        call getfd(fd)
        open(fd, file=trim(base) // '.txt', status='unknown')
        dmax=-1.d0
        drms=0.d0
        rmax=0.d0
        do n=1,np
            call get_grid_index(this%grid, n, i, j, k)
            write(fd, '(3f16.10,es20.10)') gridpoint(this%grid, i, j, k), &
                this%div(n)
            drms=drms+this%div(n)**2
            if (abs(this%div(n)) > dmax) then
                dmax=abs(this%div(n))
                rmax=gridpoint(this%grid, i, j, k)
            end if
        end do
        call closefd(fd)
        if (np > 0) drms=sqrt(drms/real(np, DP))

        if (present(tag)) then
            call msg_out('Divergence of the current density (' // &
                trim(tag) // '), atomic units:')
        else
            call msg_out('Divergence of the current density, atomic units:')
        end if
        write(str_g, '(a,es14.6)') '   max |div J| = ', dmax
        call msg_out(str_g)
        write(str_g, '(a,3f12.6)') '      at <x,y,z> = ', rmax
        call msg_out(str_g)
        write(str_g, '(a,es14.6)') '   rms  div J  = ', drms
        call msg_out(str_g)
        call msg_out('   written to ' // trim(base) // '.txt')
        call nl

        is_regular = trim(this%grid%mode) /= 'file' .and. &
            trim(this%grid%gtype) == 'even'

        if (is_regular) then
            allocate(val(p1,p2,p3))
            val=reshape(this%div(1:np), (/p1,p2,p3/))
            call write_vtk_imagedata(trim(base) // '.vti', this%grid, val)
            deallocate(val)
        else
            ! tetrahedral mesh: the number of cells is first on the first line
            inquire(file='grid.1.ele', exist=elements_exists)
            if (elements_exists) then
                open(GRIDELE, file='grid.1.ele')
                read(GRIDELE, *) ncells, dummy1, dummy2
                allocate(cells(4,ncells))
                do n=1,ncells
                    read(GRIDELE, *) dummy1, cells(1:4,n)
                end do
                close(GRIDELE)
                allocate(xyz(3,np))
                do n=1,np
                    call get_grid_index(this%grid, n, i, j, k)
                    xyz(:,n)=gridpoint(this%grid, i, j, k)
                end do
                call write_vtk_scalar_unstructuredgrid(trim(base) // '.vtu', &
                    xyz, this%div(1:np), cells)
                deallocate(xyz, cells)
            end if
        end if
    end subroutine

    ! Write the divergence of the isotropically averaged Lorentz force
    ! density per unit of B^2 (DIAL) to dial.txt (all grids: x, y, z, div f)
    ! and dial.vti (evenly spaced grids) or dial.vtu (file and quadrature
    ! grids, if the mesh grid.1.ele is there). Atomic units. Negative where the
    ! local contribution to the magnetizability is diamagnetic, positive
    ! where it is paramagnetic; -rho/4 for a closed-shell atom.
    subroutine dial_plots(this)
        use vtkplot_module
        type(divj_t), intent(inout) :: this

        integer(I4) :: i, j, k, p1, p2, p3, n, np, fd
        real(DP), allocatable :: val(:,:,:)
        integer(int32), allocatable :: cells(:,:)
        real(DP), allocatable :: xyz(:,:)
        integer :: ncells, dummy1, dummy2
        logical :: elements_exists

        if (.not.allocated(this%dial)) return
        call get_grid_size(this%grid, p1, p2, p3)
        np=p1*p2*p3

        call getfd(fd)
        open(fd, file='dial.txt', status='unknown')
        do n=1,np
            call get_grid_index(this%grid, n, i, j, k)
            write(fd, '(3f16.10,es20.10)') gridpoint(this%grid, i, j, k), &
                this%dial(n)
        end do
        call closefd(fd)

        call msg_out('Divergence of the isotropically averaged Lorentz &
            &force density per B^2, atomic units:')
        write(str_g, '(a,2es14.6)') '   min, max = ', minval(this%dial), &
            maxval(this%dial)
        call msg_out(str_g)
        call msg_out('   written to dial.txt')
        call nl

        if (trim(this%grid%mode) /= 'file' .and. &
            trim(this%grid%gtype) == 'even') then
            allocate(val(p1,p2,p3))
            val=reshape(this%dial(1:np), (/p1,p2,p3/))
            call write_vtk_imagedata('dial.vti', this%grid, val)
            deallocate(val)
        else
            inquire(file='grid.1.ele', exist=elements_exists)
            if (elements_exists) then
                open(GRIDELE, file='grid.1.ele')
                read(GRIDELE, *) ncells, dummy1, dummy2
                allocate(cells(4,ncells))
                do n=1,ncells
                    read(GRIDELE, *) dummy1, cells(1:4,n)
                end do
                close(GRIDELE)
                allocate(xyz(3,np))
                do n=1,np
                    call get_grid_index(this%grid, n, i, j, k)
                    xyz(:,n)=gridpoint(this%grid, i, j, k)
                end do
                call write_vtk_scalar_unstructuredgrid('dial.vtu', xyz, &
                    this%dial(1:np), cells)
                deallocate(xyz, cells)
            end if
        end if
    end subroutine

    ! Write the vorticity w = curl J (vorticity.vti, a vector), its component
    ! along the unit vector of the magnetic field (vorticity_b.vti) and the
    ! Q criterion (qcriterion.vti) for evenly spaced grids, and all of them
    ! to vorticity.txt for every kind of grid: x, y, z, w_x, w_y, w_z, w.B,
    ! Q. Atomic units, per unit magnetic field.
    subroutine vorticity_plots(this, tag)
        use vtkplot_module
        type(divj_t), intent(inout) :: this
        character(*), optional :: tag

        integer(I4) :: i, j, k, p1, p2, p3, n, np, fd, a, c
        real(DP), dimension(3) :: bhat, w
        real(DP), dimension(3,3) :: g
        real(DP), allocatable :: wv(:,:), wb(:), qc(:)
        real(DP), allocatable :: vec(:,:,:,:), val(:,:,:)
        real(DP) :: qmax, wbmin, wbmax
        integer(I4) :: npos
        character(BUFLEN) :: sfx

        if (.not.allocated(this%jac)) return
        if (present(tag)) then
            sfx=trim(tag)
        else
            sfx=''
        end if

        call get_grid_size(this%grid, p1, p2, p3)
        np=p1*p2*p3
        bhat=this%b/sqrt(sum(this%b**2))
        allocate(wv(3,np), wb(np), qc(np))
        do n=1,np
            g=reshape(this%jac(:,n), (/3,3/))
            w(1)=g(3,2)-g(2,3)
            w(2)=g(1,3)-g(3,1)
            w(3)=g(2,1)-g(1,2)
            wv(:,n)=w
            wb(n)=dot_product(w, bhat)
            qc(n)=0.d0
            do c=1,3
                do a=1,3
                    qc(n)=qc(n)-0.5d0*g(a,c)*g(c,a)
                end do
            end do
        end do

        call getfd(fd)
        open(fd, file='vorticity' // trim(sfx) // '.txt', status='unknown')
        do n=1,np
            call get_grid_index(this%grid, n, i, j, k)
            write(fd, '(3f16.10,5es20.10)') gridpoint(this%grid, i, j, k), &
                wv(:,n), wb(n), qc(n)
        end do
        call closefd(fd)

        qmax=maxval(qc)
        wbmin=minval(wb)
        wbmax=maxval(wb)
        npos=count(qc > 0.d0)
        if (present(tag)) then
            call msg_out('Vorticity and Q criterion (' // trim(tag) // &
                '), atomic units:')
        else
            call msg_out('Vorticity and Q criterion, atomic units:')
        end if
        write(str_g, '(a,2es14.6)') '   min, max w.B = ', wbmin, wbmax
        call msg_out(str_g)
        write(str_g, '(a,es14.6)') '   max Q       = ', qmax
        call msg_out(str_g)
        write(str_g, '(a,i0,a,i0,a)') '   Q > 0 at ', npos, ' of ', np, &
            ' grid points'
        call msg_out(str_g)
        call msg_out('   written to vorticity' // trim(sfx) // '.txt')
        call nl

        if (trim(this%grid%mode) /= 'file' .and. &
            trim(this%grid%gtype) == 'even') then
            allocate(vec(p1,p2,p3,3), val(p1,p2,p3))
            do n=1,np
                call get_grid_index(this%grid, n, i, j, k)
                vec(i,j,k,:)=wv(:,n)
            end do
            call write_vtk_vector_imagedata('vorticity' // trim(sfx) // &
                '.vti', this%grid, vec)
            val=reshape(wb, (/p1,p2,p3/))
            call write_vtk_imagedata('vorticity_b' // trim(sfx) // '.vti', &
                this%grid, val)
            val=reshape(qc, (/p1,p2,p3/))
            call write_vtk_imagedata('qcriterion' // trim(sfx) // '.vti', &
                this%grid, val)
            deallocate(vec, val)
        end if
        deallocate(wv, wb, qc)
    end subroutine

end module

! vim:et:sw=4:ts=4
