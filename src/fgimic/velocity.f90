!
! Essential.velocity=on (with calc=cdens): the velocity field of the
! electrons in the magnetic field,
!
!   v(r) = J(r) / rho(r),
!
! J being the current density susceptibility as GIMIC computes it (the
! flow of the electrons per unit magnetic field, see below for the sign)
! and rho the electron density of the unperturbed molecule. v is the mean
! velocity of the electrons at r to first order in the field. With GIAOs
! it does not depend on the gauge origin, as J and rho do not.
!
! The reference is the closed-shell atom, where the current is purely
! diamagnetic, J = 1/2 rho B x r in atomic units, so that the density
! cancels: v = 1/2 B x r, a rigid rotation about the field with the Larmor
! frequency w_L = e B / 2 m_e = 1/2 au per unit field, whatever the density
! looks like. The speed |v| therefore grows with the distance from the
! centre of a vortex and says little by itself. What is characteristic of
! a molecule is the deviation from that rotation, which is measured here
! by the local angular velocity about the field in units of w_L,
!
!   Omega(r) = (curl v) . B / |B|^2        (1 for Larmor rotation),
!
! because curl (1/2 B x r) = B. Omega > 1 where the electrons circulate
! faster than in an atom, Omega < 0 where they circulate against the
! diatropic sense.
!
! Sign: in GIMIC a diatropic current has (B x r) . J > 0 (see
! tropicity_module), which is the direction in which the electrons move
! (the electric current of the negative charges is opposite). J / rho is
! thus the velocity of the electrons without a change of sign.
!
! The curl is taken by central differences with the step Advanced.divj_step
! around every grid point, as for calc=divj, so it does not depend on the
! kind of grid. J and rho come from the same evaluation of the basis
! functions (ctensor_batch), seven points per grid point.
!
! Where rho is below Advanced.velocity_cutoff, v and Omega are set to
! zero: in the tails v is the ratio of two small numbers and reflects the
! most diffuse basis functions only.
!
! Output: velocity.txt (all grids): x, y, z in bohr, v_x, v_y, v_z in
! m/s per tesla, Omega, rho in electrons per bohr^3. velocity.vti (v),
! velocity_rotation.vti (Omega) and velocity_edens.vti (rho) for evenly
! spaced grids, the same as .vtu for grids read from a file and Gauss
! grids if the tetrahedral mesh grid.1.ele is there.
!
! Open shells: the total current and the total density. Not for xdens4c,
! which does not give the electron density.
!
! Parallelised with OpenMP only.
!
module velocity_class
    use globals_module
    use settings_module
    use jtensor_class
    use dens_class
    use grid_class
    use basis_class
    use teletype_module
    implicit none

    ! 1 au of velocity per au of magnetic field in m/s per tesla:
    ! 2.18769126364e6 m/s / 2.35051756758e5 T
    real(DP), parameter :: AU2MST = 2.18769126364d6/2.35051756758d5

    type velocity_t
        real(DP), dimension(3) :: b
        real(DP) :: step, cutoff
        ! in the order of the grid points; v in au per unit field
        real(DP), dimension(:,:), allocatable :: v
        real(DP), dimension(:), allocatable :: rot, rho
        type(grid_t), pointer :: grid
    end type

    public velocity_t, new_velocity, del_velocity, calc_velocity
    public velocity_plots, AU2MST
    private

contains

    subroutine new_velocity(this, g, magnet)
        type(velocity_t) :: this
        type(grid_t), target :: g
        real(DP), dimension(3), intent(in) :: magnet

        integer(I4) :: i, j, k

        this%b=magnet
        this%grid=>g
        this%step=settings%divj_step
        this%cutoff=settings%velocity_cutoff

        if (this%step <= 0.d0) then
            call msg_error('new_velocity(): Advanced.divj_step must be &
                &positive!')
            stop 1
        end if
        if (this%cutoff <= 0.d0) then
            call msg_error('new_velocity(): Advanced.velocity_cutoff must &
                &be positive!')
            stop 1
        end if

        call get_grid_size(g, i, j, k)
        allocate(this%v(3,i*j*k), this%rot(i*j*k), this%rho(i*j*k))
        this%v=0.d0
        this%rot=0.d0
        this%rho=0.d0
    end subroutine

    subroutine del_velocity(this)
        type(velocity_t), intent(inout) :: this

        deallocate(this%v, this%rot, this%rho)
        nullify(this%grid)
    end subroutine

    subroutine calc_velocity(this, mol, xdens)
        type(velocity_t) :: this
        type(molecule_t) :: mol
        type(dens_t) :: xdens

        integer(I4), parameter :: NS = 7
        integer(I4) :: i, j, k, p1, p2, p3
        integer(I4) :: n, nn, ip, a, c, q, q0, npts
        real(DP) :: h, b2
        real(DP), dimension(3) :: r, vp, vm, w
        real(DP), dimension(3,3) :: g
        real(DP), dimension(:,:), allocatable :: coords, tens
        real(DP), dimension(:), allocatable :: rho
        type(jtensor_t) :: jt

        h=this%step
        b2=sum(this%b**2)
        call get_grid_size(this%grid, p1, p2, p3)
        npts=p1*p2*p3

        !$omp parallel default(none) &
        !$omp private(jt,coords,tens,rho,n,nn,ip,i,j,k,a,c,q,q0,r,vp,vm,w,g) &
        !$omp shared(this,mol,xdens,npts,h,b2)
        call new_jtensor(jt, mol, xdens)
        allocate(coords(3,NS*JT_BLOCK), tens(9,NS*JT_BLOCK), rho(NS*JT_BLOCK))

        !$omp do schedule(dynamic)
        do n=1,npts,JT_BLOCK
            nn=min(JT_BLOCK, npts-n+1)
            ! point ip at column q0+1, then direction a: +h at column
            ! q0+2*a, -h at the next one
            do ip=1,nn
                call get_grid_index(this%grid, n+ip-1, i, j, k)
                r=gridpoint(this%grid, i, j, k)
                q0=NS*(ip-1)
                coords(:,q0+1)=r
                do a=1,3
                    q=q0+2*a
                    coords(:,q)=r
                    coords(a,q)=r(a)+h
                    coords(:,q+1)=r
                    coords(a,q+1)=r(a)-h
                end do
            end do
            call ctensor_batch(jt, coords(:,1:NS*nn), tens(:,1:NS*nn), &
                'total', rho(1:NS*nn))
            do ip=1,nn
                q0=NS*(ip-1)
                this%rho(n+ip-1)=rho(q0+1)
                ! the density falls off slowly on the scale of h, but a
                ! point of the stencil must not be divided by zero
                if (rho(q0+1) < this%cutoff .or. &
                    minval(rho(q0+2:q0+NS)) <= 0.d0) then
                    this%v(:,n+ip-1)=0.d0
                    this%rot(n+ip-1)=0.d0
                    cycle
                end if
                ! J_a = sum_b T(a,b) B_b, T(a,b) = tens(a+3*(b-1))
                do a=1,3
                    this%v(a,n+ip-1)=dot_product(tens(a:9:3,q0+1), this%b) &
                        /rho(q0+1)
                end do
                ! g(a,c) = dv_a/dx_c
                do c=1,3
                    q=q0+2*c
                    do a=1,3
                        vp(a)=dot_product(tens(a:9:3,q), this%b)/rho(q)
                        vm(a)=dot_product(tens(a:9:3,q+1), this%b)/rho(q+1)
                    end do
                    g(:,c)=(vp-vm)/(2.d0*h)
                end do
                w(1)=g(3,2)-g(2,3)
                w(2)=g(1,3)-g(3,1)
                w(3)=g(2,1)-g(1,2)
                this%rot(n+ip-1)=dot_product(w, this%b)/b2
            end do
        end do
        !$omp end do

        deallocate(coords, tens, rho)
        call del_jtensor(jt)
        !$omp end parallel
    end subroutine

    subroutine velocity_plots(this)
        use vtkplot_module
        type(velocity_t), intent(inout) :: this

        integer(I4) :: i, j, k, p1, p2, p3, n, np, fd, nmask, nin
        integer(int32) :: ncells, dummy1, dummy2
        integer(int32), allocatable :: cells(:,:)
        real(DP), allocatable :: vec(:,:,:,:), val(:,:,:), xyz(:,:), vt(:,:)
        real(DP) :: speed, smax
        real(DP), dimension(3) :: rmax
        logical :: is_regular, elements_exists

        call get_grid_size(this%grid, p1, p2, p3)
        np=p1*p2*p3

        call getfd(fd)
        open(fd, file='velocity.txt', status='unknown')
        smax=0.d0
        rmax=0.d0
        do n=1,np
            call get_grid_index(this%grid, n, i, j, k)
            write(fd, '(3f16.10,5es20.10)') gridpoint(this%grid, i, j, k), &
                this%v(:,n)*AU2MST, this%rot(n), this%rho(n)
            speed=sqrt(sum(this%v(:,n)**2))
            if (speed > smax) then
                smax=speed
                rmax=gridpoint(this%grid, i, j, k)
            end if
        end do
        call closefd(fd)

        nmask=count(this%rho < this%cutoff)
        nin=np-nmask
        call nl
        call msg_out('Electron velocity v = J/rho, per unit magnetic field:')
        write(str_g, '(a,es10.3,a,i0,a,i0,a)') '   rho < ', this%cutoff, &
            ' e/bohr^3 at ', nmask, ' of ', np, &
            ' grid points: v set to zero there'
        call msg_out(str_g)
        if (nin > 0) then
            write(str_g, '(a,f12.4,a,f10.4,a)') '   largest speed  ', &
                smax*AU2MST, ' m/s per T (', smax, ' au)'
            call msg_out(str_g)
            write(str_g, '(a,3f12.6,a)') '      at ', rmax, ' bohr'
            call msg_out(str_g)
            write(str_g, '(a,2f12.4)') '   local angular velocity about &
                &B in units of the Larmor frequency, min and max:', &
                minval(this%rot, mask=this%rho >= this%cutoff), &
                maxval(this%rot, mask=this%rho >= this%cutoff)
            call msg_out(str_g)
            write(str_g, '(a,f12.4)') '      mean weighted with rho:  ', &
                sum(this%rot*this%rho, mask=this%rho >= this%cutoff) / &
                sum(this%rho, mask=this%rho >= this%cutoff)
            call msg_out(str_g)
        end if
        call msg_out('   written to velocity.txt (m/s per T)')

        is_regular = trim(this%grid%mode) /= 'file' .and. &
            trim(this%grid%gtype) == 'even'

        if (is_regular) then
            allocate(vec(p1,p2,p3,3), val(p1,p2,p3))
            do n=1,np
                call get_grid_index(this%grid, n, i, j, k)
                vec(i,j,k,:)=this%v(:,n)*AU2MST
            end do
            call write_vtk_vector_imagedata('velocity.vti', this%grid, vec)
            val=reshape(this%rot(1:np), (/p1,p2,p3/))
            call write_vtk_imagedata('velocity_rotation.vti', this%grid, val)
            val=reshape(this%rho(1:np), (/p1,p2,p3/))
            call write_vtk_imagedata('velocity_edens.vti', this%grid, val)
            deallocate(vec, val)
            call msg_out('   written to velocity.vti, velocity_rotation.vti &
                &and velocity_edens.vti')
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
                allocate(xyz(3,np), vt(np,3))
                do n=1,np
                    call get_grid_index(this%grid, n, i, j, k)
                    xyz(:,n)=gridpoint(this%grid, i, j, k)
                    vt(n,:)=this%v(:,n)*AU2MST
                end do
                call write_vtk_vector_unstructuredgrid('velocity.vtu', &
                    xyz, vt, cells)
                call write_vtk_scalar_unstructuredgrid( &
                    'velocity_rotation.vtu', xyz, this%rot(1:np), cells)
                call write_vtk_scalar_unstructuredgrid( &
                    'velocity_edens.vtu', xyz, this%rho(1:np), cells)
                deallocate(xyz, vt, cells)
                call msg_out('   written to velocity.vtu, &
                    &velocity_rotation.vtu and velocity_edens.vtu')
            end if
        end if
        call nl
    end subroutine

end module

! vim:et:sw=4:ts=4
