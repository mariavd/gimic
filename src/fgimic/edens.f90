!
! calc=edens: the electron density of the unperturbed density matrix on
! the grid,
!
!   rho(r) = sum_ij D_ij chi_i(r) chi_j(r)   (electrons per bohr^3).
!
! All grids can be used. The density is written to edens.txt (all grids),
! edens.vti (evenly spaced grids) and edens.vtu (grids read from a file and
! Gauss grids, if the tetrahedral mesh grid.1.ele is there). On a
! three-dimensional grid the density is also integrated, which gives the
! number of electrons inside the grid: with the quadrature weights of a
! Gauss or Lobatto grid, the trapezoidal rule on an evenly spaced grid, and
! the weights in grid_w.grd for a grid read from a file (the grids of
! gimic-prepare --mode shielding).
!
! Open shells: the total density (edens), alpha (edensalpha), beta
! (edensbeta) and the spin density alpha - beta (edensspindens).
!
! Parallelised with OpenMP only.
!
module edens_class
    use globals_module
    use settings_module
    use dens_class
    use grid_class
    use basis_class
    use edensity_class
    use teletype_module
    implicit none

    type edens_t
        ! in the order of the grid points; beta only for open shells
        real(DP), dimension(:), allocatable :: rhoa, rhob
        type(grid_t), pointer :: grid
    end type

    public edens_t, new_edens, del_edens, calc_edens, edens_plots

    private

contains

    subroutine new_edens(this, g)
        type(edens_t) :: this
        type(grid_t), target :: g

        integer(I4) :: i, j, k

        this%grid=>g
        call get_grid_size(g, i, j, k)
        allocate(this%rhoa(i*j*k))
        this%rhoa=D0
        if (settings%is_uhf) then
            allocate(this%rhob(i*j*k))
            this%rhob=D0
        end if
    end subroutine

    subroutine del_edens(this)
        type(edens_t), intent(inout) :: this

        deallocate(this%rhoa)
        if (allocated(this%rhob)) deallocate(this%rhob)
        nullify(this%grid)
    end subroutine

    subroutine calc_edens(this, mol, xdens)
        type(edens_t) :: this
        type(molecule_t) :: mol
        type(dens_t) :: xdens

        real(DP), dimension(:,:), pointer :: da, db

        call get_dens(xdens, da)
        call density_on_grid(this, mol, da, this%rhoa)
        if (settings%is_uhf) then
            call get_dens(xdens, db, spin_b)
            call density_on_grid(this, mol, db, this%rhob)
        end if
    end subroutine

    subroutine density_on_grid(this, mol, d, rho)
        type(edens_t) :: this
        type(molecule_t) :: mol
        real(DP), dimension(:,:), intent(in) :: d
        real(DP), dimension(:), intent(out) :: rho

        integer(I4) :: n, nn, ip, i, j, k, npts
        real(DP), dimension(:,:), allocatable :: coords
        type(edensity_t) :: ed

        npts=size(rho)

        !$omp parallel default(none) &
        !$omp private(ed,coords,n,nn,ip,i,j,k) &
        !$omp shared(this,mol,d,rho,npts)
        call new_edensity(ed, mol)
        allocate(coords(3,ED_BLOCK))

        !$omp do schedule(dynamic)
        do n=1,npts,ED_BLOCK
            nn=min(ED_BLOCK, npts-n+1)
            do ip=1,nn
                call get_grid_index(this%grid, n+ip-1, i, j, k)
                coords(:,ip)=gridpoint(this%grid, i, j, k)
            end do
            call edensity_batch(ed, d, coords(:,1:nn), rho(n:n+nn-1))
        end do
        !$omp end do

        deallocate(coords)
        call del_edensity(ed)
        !$omp end parallel
    end subroutine

    ! Write the densities and, on three-dimensional grids, the number of
    ! electrons in the grid
    subroutine edens_plots(this)
        type(edens_t), intent(inout) :: this

        real(DP), dimension(:), allocatable :: w
        real(DP) :: na, nb
        logical :: have_w

        call msg_out('Electron density, electrons/bohr^3:')
        call nl

        have_w=integration_weights(this%grid, w)

        if (settings%is_uhf) then
            call write_density(this, this%rhoa+this%rhob, '')
            call write_density(this, this%rhoa, 'alpha')
            call write_density(this, this%rhob, 'beta')
            call write_density(this, this%rhoa-this%rhob, 'spindens')
        else
            call write_density(this, this%rhoa, '')
        end if

        if (have_w) then
            na=sum(w*this%rhoa)
            if (settings%is_uhf) then
                nb=sum(w*this%rhob)
                write(str_g, '(a,f16.8)') 'Electrons in the grid:          ', &
                    na+nb
                call msg_out(str_g)
                write(str_g, '(a,f16.8)') '   alpha:                       ', na
                call msg_out(str_g)
                write(str_g, '(a,f16.8)') '   beta:                        ', nb
                call msg_out(str_g)
            else
                write(str_g, '(a,f16.8)') 'Electrons in the grid:          ', na
                call msg_out(str_g)
            end if
            call msg_out('   (the density integrated over the grid; &
                &compare with tr(DS) above)')
            if (trim(this%grid%mode) /= 'file' .and. &
                .not.is_gauss_grid(this%grid)) then
                call msg_out('   An evenly spaced grid misses the cusps at &
                    &the nuclei: a rough estimate only.')
            end if
            call nl
            deallocate(w)
        end if
    end subroutine

    ! rho to <base>.txt and <base>.vti or <base>.vtu, base = edens<tag>
    subroutine write_density(this, rho, tag)
        use vtkplot_module
        type(edens_t), intent(in) :: this
        real(DP), dimension(:), intent(in) :: rho
        character(*), intent(in) :: tag

        integer(I4) :: i, j, k, p1, p2, p3, n, np, fd
        integer(int32) :: ncells, dummy1, dummy2
        integer(int32), allocatable :: cells(:,:)
        real(DP), allocatable :: val(:,:,:), xyz(:,:)
        real(DP) :: rmax, rmin
        character(BUFLEN) :: base
        logical :: is_regular, elements_exists

        base='edens' // trim(tag)
        call get_grid_size(this%grid, p1, p2, p3)
        np=p1*p2*p3

        call getfd(fd)
        open(fd, file=trim(base) // '.txt', status='unknown')
        do n=1,np
            call get_grid_index(this%grid, n, i, j, k)
            write(fd, '(3f16.10,es20.10)') gridpoint(this%grid, i, j, k), rho(n)
        end do
        call closefd(fd)

        rmax=maxval(rho)
        rmin=minval(rho)
        if (len_trim(tag) > 0) then
            write(str_g, '(a,a,a,es14.6,a,es14.6)') '   ', tag, ': max ', &
                rmax, '   min ', rmin
        else
            write(str_g, '(a,es14.6,a,es14.6)') '   total: max ', rmax, &
                '   min ', rmin
        end if
        call msg_out(str_g)
        call msg_out('      written to ' // trim(base) // '.txt')

        is_regular = trim(this%grid%mode) /= 'file' .and. &
            trim(this%grid%gtype) == 'even'

        if (is_regular) then
            allocate(val(p1,p2,p3))
            val=reshape(rho(1:np), (/p1,p2,p3/))
            call write_vtk_imagedata(trim(base) // '.vti', this%grid, val)
            deallocate(val)
            call msg_out('      written to ' // trim(base) // '.vti')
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
                call write_vtk_scalar_unstructuredgrid(trim(base) // '.vtu', &
                    xyz, rho(1:np), cells)
                deallocate(xyz, cells)
                call msg_out('      written to ' // trim(base) // '.vtu')
            end if
        end if
        call nl
    end subroutine

    ! The volume element of every grid point, in the order of the grid
    ! points. False (and w not allocated) if the grid is not
    ! three-dimensional, or a grid from a file comes without grid_w.grd.
    function integration_weights(g, w) result(ok)
        type(grid_t), intent(in) :: g
        real(DP), dimension(:), allocatable, intent(out) :: w
        logical :: ok

        integer(I4) :: p1, p2, p3, n, i, j, k, fd, nlines, ios
        real(DP), dimension(:), allocatable :: w1, w2, w3
        logical :: exists

        ok=.false.
        call get_grid_size(g, p1, p2, p3)

        if (trim(g%mode) == 'file') then
            inquire(file='grid_w.grd', exist=exists)
            if (.not.exists) return
            call getfd(fd)
            open(fd, file='grid_w.grd', status='old')
            nlines=getnlines(fd)
            if (nlines /= p1) then
                call closefd(fd)
                write(str_g, '(a,i0,a,i0,a)') 'grid_w.grd has ', nlines, &
                    ' weights for ', p1, ' grid points: not integrating'
                call msg_warn(str_g)
                call nl
                return
            end if
            allocate(w(p1))
            read(fd, *, iostat=ios) w
            call closefd(fd)
            if (ios /= 0) then
                call msg_warn('Could not read grid_w.grd: not integrating')
                call nl
                deallocate(w)
                return
            end if
            ok=.true.
            return
        end if

        if (p1 < 2 .or. p2 < 2 .or. p3 < 2) return

        allocate(w1(p1), w2(p2), w3(p3))
        call axis_weights(g, 1, w1)
        call axis_weights(g, 2, w2)
        call axis_weights(g, 3, w3)
        allocate(w(p1*p2*p3))
        do n=1,p1*p2*p3
            call get_grid_index(g, n, i, j, k)
            w(n)=w1(i)*w2(j)*w3(k)
        end do
        deallocate(w1, w2, w3)
        ok=.true.
    end function

    ! quadrature weights along one axis of a base or bond grid (the basis
    ! vectors are orthonormal): those of the Gauss or Lobatto rule, or the
    ! trapezoidal rule for an evenly spaced axis
    subroutine axis_weights(g, d, w)
        type(grid_t), intent(in) :: g
        integer(I4), intent(in) :: d
        real(DP), dimension(:), intent(out) :: w

        integer(I4) :: i, n
        real(DP) :: h

        n=size(w)
        if (is_gauss_grid(g)) then
            do i=1,n
                w(i)=get_weight(g, i, d)
            end do
        else
            h=abs(g%gdata(d)%pts(2)-g%gdata(d)%pts(1))
            w=h
            w(1)=0.5d0*h
            w(n)=0.5d0*h
        end if
    end subroutine

end module

! vim:et:sw=4:ts=4
