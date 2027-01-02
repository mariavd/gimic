! This module calulates the current field by looping over gridpoints and
! calling the appropriate routines in jtensor_class
!
! Ok, this is really a mess...
! This modules needs a seriuos clean up. I have been adding, and adding, and
! adding stuff and it's not pretty.
!

module jfield_class
    use globals_module
    use settings_module
    use jtensor_class
    use jtensor_offload
    use timer_module
    use dens_class
    use grid_class
    use basis_class
    use teletype_module
    use tensor_module
    use acid_module
    use tropicity_module
    use nucdata_module

    implicit none

    type jfield_t
        real(DP), dimension(3) :: b
        real(DP), dimension(:,:), pointer :: tens
        real(DP), dimension(:,:), pointer :: vec
        type(grid_t), pointer :: grid
        ! for the rotational properties (get_property): the electron
        ! density at the grid points, and the charges and symbols of the
        ! nuclei in the order of MOL
        real(DP), allocatable :: rho(:), zcharge(:)
        character(2), allocatable :: symbols(:)
        ! isotropic orbital shieldings of get_property (ppm), per atom,
        ! for the total printed by hyperfine_property
        real(DP), allocatable :: sigiso(:)
        logical, allocatable :: have_sigiso(:)
        ! the g tensor of gtensor_property (row = field, column = spin)
        real(DP) :: gtens(3,3)
        logical :: have_g = .false.
        ! orbital (DSO + PSO) reduced coupling tensors of nuclear_property
        ! with the nucleus of the moment, per atom, in 10^19 T^2 J^-1, for
        ! the total printed by nuclear_spin_property
        real(DP), allocatable :: korb(:,:,:)
        logical, allocatable :: have_korb(:)
    end type

    public new_jfield, del_jfield, calc_jtensors, calc_jvectors
    public jfield_t, jvector_plots, jfield_eta, compute_jvectors
    public tropicity_plots, check_property_files, hyperfine_property
    public gtensor_property, nuclear_spin_property, finite_field_property
    private


contains

    subroutine new_jfield(this, g, magnet)
        type(jfield_t) :: this
        type(grid_t), target :: g
        real(DP), dimension(3), intent(in) :: magnet

        integer(I4) :: i, j, k

        this%b=magnet
        this%grid=>g

        call get_grid_size(g,i,j,k)
        allocate(this%tens(9,i*j*k))
        allocate(this%vec(3,i*j*k))
    end subroutine

    subroutine del_jfield(this)
        type(jfield_t), intent(inout) :: this

        this%b=0.d0
        deallocate(this%tens)
        deallocate(this%vec)
        if (allocated(this%rho)) deallocate(this%rho)
        if (allocated(this%zcharge)) deallocate(this%zcharge)
        if (allocated(this%symbols)) deallocate(this%symbols)
        if (allocated(this%sigiso)) deallocate(this%sigiso)
        if (allocated(this%have_sigiso)) deallocate(this%have_sigiso)
    end subroutine

    subroutine calc_jtensors(this, mol, xdens, spin, z)
        type(jfield_t) :: this
        type(molecule_t) :: mol
        type(dens_t) :: xdens
        character(*), optional :: spin
        integer, optional :: z

        integer(I4) :: i, j, k, p1, p2, p3
        integer :: n, m, nn, ip
        real(DP), dimension(:,:), allocatable :: coords
        real(DP), dimension(:,:), pointer :: tens
        character(8) :: spincase
        integer(I4) :: lo, hi, npts
        type(jtensor_t) :: jt
        type(atom_t), pointer :: atm
        logical :: want_rho

        ! the rotational g tensor and the spin-rotation tensors also need
        ! the electron density and the nuclei
        want_rho = settings%prop .and. &
            (settings%rotational_g .or. settings%spin_rotation .or. &
             settings%nucleus /= 0 .or. settings%hyperfine .or. &
             settings%gtensor)
        if (want_rho) then
            if (.not.allocated(this%rho)) then
                allocate(this%rho(size(this%tens,2)))
                allocate(this%zcharge(get_natoms(mol)))
                allocate(this%symbols(get_natoms(mol)))
            end if
            do i=1, get_natoms(mol)
                call get_atom(mol, i, atm)
                this%zcharge(i) = atm%charge
                this%symbols(i) = atm%symbol
            end do
        end if

        call get_grid_size(this%grid, p1, p2, p3)
        if (present(z)) then
            n=z
            m=z
        else
            n=1
            m=p3
        end if

        lo = (n-1)*p1*p2 + 1
        hi = m*p1*p2
        npts = hi - lo + 1

        tens=>this%tens

        if (present(spin)) then
            spincase=spin
        else
            spincase='total'
        end if

        call jfield_eta(this, mol, xdens)

        if (offload_active()) then
            ! whole range in one call; ctensor_offload blocks it internally
            allocate(coords(3,npts))
            do n=lo,hi
                call get_grid_index(this%grid, n, i, j, k)
                coords(:,n-lo+1) = gridpoint(this%grid, i, j, k)
            end do
            if (want_rho) then
                call ctensor_offload(coords, tens(:,1:npts), spincase, this%rho(lo:hi))
            else
                call ctensor_offload(coords, tens(:,1:npts), spincase)
            end if
            deallocate(coords)
        else

        !$omp parallel default(none) &
        !$omp private(jt,coords,n,nn,ip,i,j,k) &
        !$omp shared(this,mol,xdens,spincase,tens,lo,hi,want_rho)
        call new_jtensor(jt, mol, xdens)
        allocate(coords(3,JT_BLOCK))

        ! JT_BLOCK points at a time, see ctensor_batch
        !$omp do schedule(static)
        do n=lo,hi,JT_BLOCK
            nn=min(JT_BLOCK, hi-n+1)
            do ip=1,nn
                call get_grid_index(this%grid, n+ip-1, i, j, k)
                coords(:,ip) = gridpoint(this%grid, i, j, k)
            end do
            ! here the ACID T tensor is calculated and put on tens
            if (want_rho) then
                call ctensor_batch(jt, coords(:,1:nn), tens(:,n-lo+1:n-lo+nn), &
                    spincase, this%rho(n-lo+1:n-lo+nn))
            else
                call ctensor_batch(jt, coords(:,1:nn), tens(:,n-lo+1:n-lo+nn), spincase)
            end if
        end do
        !$omp end do

        deallocate(coords)
        call del_jtensor(jt)
        !$omp end parallel

        end if
    end subroutine

    subroutine calc_jvectors(this, mol, xdens, spin, z)
        type(jfield_t) :: this
        type(molecule_t) :: mol
        type(dens_t) :: xdens
        character(*), optional :: spin
        integer, optional :: z

        character(8) :: spincase

        if (present(spin)) then
            spincase=spin
        else
            spincase='total'
        end if

        if (present(z)) then
            call calc_jtensors(this, mol, xdens, spincase, z)
        else
            call calc_jtensors(this, mol, xdens, spincase)
        end if
        ! until this point our J tensor should be the ACID T tensor !!
        ! here the final contraction with B-field is done!!
        call compute_jvectors(this)
    end subroutine

    subroutine compute_jvectors(this)
        type(jfield_t) :: this

        integer(I4) :: k
        integer(I4), dimension(2) :: dims
        dims = shape(this%vec)
        !$omp parallel default(none) &
        !$omp shared(this,dims) &
        !$omp private(k)

        !$omp do
        do k=1,dims(2)
            this%vec(:,k)=matmul(reshape(this%tens(:,k),(/3,3/)), this%b)
        end do
        !$omp end do

        !$omp end parallel
    end subroutine

! Estimate the run time from the cost of a few blocks of grid points,
! evaluated exactly as in the main loop (ctensor_batch), with the wall clock.
! The blocks are spread evenly over the whole grid: with screening a point
! far from the molecule is much cheaper than one inside it, so the first
! points of the grid (a corner of the box) alone would not be typical. Each
! block is a run of neighbouring points, as in the main loop. The estimate
! itself costs at most a few per cent of the calculation: a small grid is
! sampled with fewer blocks.
    subroutine jfield_eta(this, mol, xdens, fac)
        !$ use omp_lib
        type(jfield_t) :: this
        type(molecule_t) :: mol
        type(dens_t) :: xdens
        real(DP), intent(in), optional :: fac

        integer(I4), parameter :: MAX_BLOCKS=16
        integer(I4) :: i, j, k, ip, nn, p1, p2, p3, nthreads, nblk, ib, rep
        integer(8) :: t0, t1, rate, ntot, first
        real(DP) :: delta_t, cpu_est, best
        real(DP), dimension(:,:), allocatable :: coords, tens
        type(jtensor_t) :: jt

        call get_grid_size(this%grid, p1, p2, p3)
        ntot=int(p1,8)*int(p2,8)*int(p3,8)
        nn=int(min(int(JT_BLOCK,8), ntot))
        if (nn < 1) return
        nblk=int(max(1_8, min(int(MAX_BLOCKS,8), ntot/(64*nn))))

        allocate(coords(3,nn), tens(9,nn))
        call new_jtensor(jt, mol, xdens)
        delta_t=0.d0
        do ib=1,nblk
            first=1
            if (nblk > 1) first=1+(int(ib-1,8)*(ntot-nn))/int(nblk-1,8)
            do ip=1,nn
                call get_grid_index(this%grid, int(first)+ip-1, i, j, k)
                coords(:,ip)=gridpoint(this%grid, i, j, k)
            end do
            ! the shortest of three timings: the samples take milliseconds,
            ! anything else the machine does in between adds to them, and
            ! the very first call also pays for what is set up once
            best=huge(1.d0)
            do rep=1,3
                call system_clock(t0, rate)
                call ctensor_batch(jt, coords, tens, 'total')
                call system_clock(t1)
                best=min(best, real(t1-t0, DP)/real(rate, DP))
            end do
            delta_t=delta_t+best
        end do
        call del_jtensor(jt)
        deallocate(coords, tens)

        if (present(fac)) delta_t=delta_t*fac
        cpu_est=delta_t*real(ntot, DP)/real(nn*nblk, DP)

        call msg_info(time_string('Estimated CPU time for single core calculation: ', cpu_est))
        if (offload_active()) then
            ! the estimate times the CPU code; the run itself uses the GPU
            call msg_info('Current tensors are computed by the offload code path; the estimate above is for the CPU code')
            call nl
            return
        end if
        nthreads=1
        !$ nthreads=omp_get_max_threads()
        if (nthreads > 1) then
            write(str_g, '(a,i0,a)') 'Estimated wall time on ', nthreads, ' threads: '
            call msg_info(time_string(trim(str_g), cpu_est/real(nthreads, DP)))
        end if
        call nl
    end subroutine

    function open_plot(fname) result(fd)
        character(*), intent(in) :: fname

        integer(I4) :: fd

        fd=0
        if (trim(fname) == '') return

        call getfd(fd)
        if (fd == 0) then
            stop 1
        end if
        open(fd,file=trim(fname),status='unknown')
        return
    end function

    subroutine jvector_plots(this,tag)
        use vtkplot_module

        implicit none

        type(jfield_t), intent(inout) :: this
        character(*), optional :: tag
        logical :: circle_log
        logical :: debug

        integer(I4) :: i, j, k, p1, p2, p3
        integer(I4) :: fd2
        real(DP), dimension(3)             :: v, coord
        real(DP), dimension(3)             :: center, normal
        real(DP), dimension(:,:), pointer  :: jv
        real(DP), allocatable              :: jval_regular(:, :, :, :)
        real(real64), allocatable          :: jval_unstructured(:, :)
        integer(int32), allocatable        :: cells(:, :) ! ncells x 4

        real(DP) :: bound, r
        integer(int32) :: dummy, ncells
        logical                            :: fd2_isopen = .false.
        logical                            :: elements_exists

        ! get rid of print out of txt files but keep them for debugging
        ! keep also jmod.txt for 2D case to check integration planes

        debug = .false.
! lnw: outcommented because inactive anyway
!        if (debug) then
!          if (present(tag)) then
!              fd1 = open_plot('jvec' // tag // '.txt')
!              fd2 = open_plot('jmod' // tag // '.txt')
!          else
!              fd1 = open_plot('jvec.txt')
!              fd2 = open_plot('jmod.txt')
!          end if
!        end if

        ! print only jmod.txt for gauss type grid
        if (this%grid%gauss) then
          if (present(tag)) then
              fd2 = open_plot('jmod' // tag // '.txt')
          else
              fd2 = open_plot('jmod.txt')
          end if
          fd2_isopen = .true.
        end if

        ! print out magnetic field
        write(*,*) "magnetic field"
        write(*,*) this%b
        write(*,*) ""

        call get_grid_size(this%grid, p1, p2, p3)

        circle_log = .false.
        bound = 1.d+10
        if(trim(this%grid%mode) == 'bond' .or. trim(this%grid%mode) == 'base' .or. trim(this%grid%mode) == 'std') then ! bond+base only, not file
          ! this is for cdens visualization when radius option is used
          call grid_center(this%grid,center)
          bound=this%grid%radius
          ! this only applies for grid base
          if (grid_is_3d(this%grid)) then
              circle_log = .false.
          else
              if (trim(this%grid%mode) .eq. 'bond') then
                  if (this%grid%radius.gt.0.1d0) then
                      circle_log = .true.
                  end if
              end if
          end if
          ! get grid normal vector n
          normal=get_grid_normal(this%grid)
          normal = normal*AU2A  ! FIXME: normal is never used
        end if

        jv=>this%vec
        if ( ((trim(this%grid%mode)=='std' .or. trim(this%grid%mode)=='base') .and. this%grid%gtype=='even') &
             .or. trim(this%grid%mode)=='bond') then ! (base && even) || bond
          allocate(jval_regular(p1,p2,p3,3))
          do k=1,p3
            do j=1,p2
              do i=1,p1
                coord=gridpoint(this%grid, i,j,k)*AU2A
                if (circle_log) then
                  ! for radius option
                  r = sqrt(sum((coord-center)**2))
                  if (r > bound) then
                    v = 0.0d0
                  else
                    v = jv(:,i+(j-1)*p1+(k-1)*p1*p2)
                  end if
                else
                  v = jv(:,i+(j-1)*p1+(k-1)*p1*p2)
                end if
                ! collect jv vec information to put it on vti file
                jval_regular(i,j,k,1:3) = v
!                if (debug) then
!                  call write_jvec(coord,v,fd1)
!                  call write_jmod(coord,v,fd2)
!                end if
                if (this%grid%gauss) then
                  call write_jmod(coord,v,fd2)
                end if
              end do
!              if (debug) then
!                if (fd1 /= 0) write(fd1, *)
!                if (fd2 /= 0) write(fd2, *)
!              end if
              if (fd2_isopen) write(fd2, *)
            end do
          end do
        else if ( ((trim(this%grid%mode)=='base' .or. trim(this%grid%mode)=='std') .and. this%grid%gauss) &
              .or. trim(this%grid%mode)=='file' ) then ! (base && gauss) || file
          allocate(jval_unstructured(this%grid%npts(1), 3))
          dummy = 0
          do i=1, p1 ! which is the total number of points
            v = jv(:, i)
            if ( (trim(this%grid%mode)=='base' .or. trim(this%grid%mode)=='std') .and. this%grid%gauss) then ! write jmod file for base && gauss
              coord=gridpoint(this%grid, i, dummy, dummy)*AU2A
              call write_jmod(coord,v,fd2)
            end if
            jval_unstructured(i, 1:3) = v
          end do
        end if

!        if (debug) then
!          call closefd(fd1)
!        end if
        if (fd2_isopen) then
          call closefd(fd2)
        end if

        ! the other parts of the tensor of the total current
        if ((settings%lorentz .or. settings%trace) .and. &
            .not.present(tag)) then
          call tensor_parts_plots(this)
        end if

        ! case 3D grid
        if (grid_is_3d(this%grid)) then
          if (settings%acid) then
            call acid_vtkplot(this)
          end if
          ! put modulus info on file
          if (settings%jmod) then
            if (present(tag)) then
              call jmod2_vtkplot(this, tag)
            else
              call jmod2_vtkplot(this)
            end if
          end if
        end if

        ! Property densities belong to the total current. The subsequent
        ! alpha, beta and spin plots must not overwrite those files.
        ! (a finite-field density has its own routine, finite_field_property)
        if (settings%prop .and. .not.present(tag) .and. &
            .not.settings%finite_field) then
          call get_property(this)
        end if

        ! write jvec information to vti file
        if ( (trim(this%grid%mode)=='base' .or. trim(this%grid%mode)=='std' .or. trim(this%grid%mode)=='bond') &
                  .and. this%grid%gtype=='even' ) then
          if (present(tag)) then
            call write_vtk_vector_imagedata('jvec'// tag // '.vti', this%grid, jval_regular)
          else
            call write_vtk_vector_imagedata("jvec.vti", this%grid, jval_regular)
          end if
          deallocate(jval_regular)
        ! write jvec information to vtu file
        else if ( ((trim(this%grid%mode)=='base' .or. trim(this%grid%mode)=='std') .and. this%grid%gauss) &
              .or. trim(this%grid%mode)=='file' ) then

          ! read element file: first number in first line is number of lines
          inquire(FILE='grid.1.ele', EXIST=elements_exists)
          if(elements_exists) then
            open(GRIDELE, file='grid.1.ele')
            ! read(GRIDELE, '(3i4)') ncells, dummy, dummy
            read(GRIDELE, *) ncells, dummy, dummy
            ! write(*,*) "ncells ", ncells
            allocate(cells(4,ncells))
            do i=1,ncells
              ! read(GRIDELE,'(5i7)') dummy, cells(1:4, i)
              read(GRIDELE, *) dummy, cells(1:4, i)
            end do
            close(GRIDELE)

            if (present(tag)) then
              call write_vtk_vector_unstructuredgrid('jvec'//tag//'.vtu', this%grid%xdata, jval_unstructured, cells)
            else
              call write_vtk_vector_unstructuredgrid('jvec.vtu', this%grid%xdata, jval_unstructured, cells)
            end if
            deallocate(cells)
          else
            write(*,*) 'not writing a vtu file, because the file grid.1.ele was not found.'
          endif
          deallocate(jval_unstructured)
        end if

    end subroutine


! Split the current density into its diatropic, paratropic and undefined
! parts by following the streamline through every grid point, and write
! each part to its own vti file (the current is zero where the point does
! not belong to that part). tropicity.vti holds the label itself:
! 1 diatropic, -1 paratropic, 0 undefined.
    subroutine tropicity_plots(this, mol, xdens)
        use vtkplot_module
        type(jfield_t), intent(inout) :: this
        type(molecule_t) :: mol
        type(dens_t) :: xdens

        integer(I4) :: i, j, k, p1, p2, p3, n, nn, ip, npts, l, d
        integer(I4) :: stride, nseed, nblk, ib, m, ntraced, nun
        real(DP) :: radius
        logical :: capture
        integer(I4), dimension(:), allocatable :: label, seed, slab
        logical, dimension(:), allocatable :: assigned
        real(DP), dimension(:,:), allocatable :: coords
        real(DP), dimension(:,:,:,:), allocatable :: jpart
        real(DP), dimension(:,:,:), allocatable :: val
        type(capture_t), dimension(:), allocatable :: caps
        integer(I4), dimension(3), parameter :: &
            part = (/TROP_DIA, TROP_PARA, TROP_UNDEF/)
        character(5), dimension(3), parameter :: &
            pname = (/'dia  ', 'para ', 'undef'/)
        type(jtensor_t) :: jt

        if (this%grid%gtype /= 'even') then
            call msg_warn('tropicity_plots(): needs an even grid, skipped')
            return
        end if

        call get_grid_size(this%grid, p1, p2, p3)
        npts=p1*p2*p3
        allocate(label(npts), assigned(npts), seed(npts), slab(npts))
        label=TROP_UNDEF
        assigned=.false.

        ! grid points within radius of a classified streamline take its label
        radius=huge(1.d0)
        do d=1,3
            if (this%grid%npts(d) > 1) radius=min(radius, this%grid%step(d))
        end do
        radius=settings%trop_capture*radius
        capture=(settings%trop_capture > 0.d0)

        call msg_out('Following streamlines to assign the tropicity')
        write(str_g, '(a,f7.3,a,es9.2,a,f7.3,a,f9.2)') '   max_step', &
            settings%trop_step, '  accuracy', settings%trop_accuracy, &
            '  tolerance', settings%trop_tol, &
            '  max_length', settings%trop_length
        call msg_out(str_g)
        if (capture) then
            write(str_g, '(a,f7.3,a,f7.3,a)') '   capture ', &
                settings%trop_capture, ' of the grid spacing (', radius, &
                ' bohr)'
            call msg_out(str_g)
        end if

        ! The streamlines are followed in rounds. In a round every
        ! stride-th grid point that has no label yet is a starting point;
        ! afterwards the labels are handed to the grid points the
        ! streamlines have passed, in the order of the starting points, so
        ! that the result does not depend on the number of threads. The
        ! last round follows whatever is left.
        stride=64
        if (.not.capture) stride=1
        ntraced=0
        do
            nseed=0
            nun=0
            do n=1,npts
                if (assigned(n)) cycle
                if (mod(nun, stride) == 0) then
                    nseed=nseed+1
                    seed(nseed)=n
                end if
                nun=nun+1
            end do

            if (nseed > 0) then
                nblk=(nseed+JT_BLOCK-1)/JT_BLOCK
                if (offload_streamlines()) nblk=1
                allocate(caps(nblk))
                if (offload_streamlines()) then
                    allocate(coords(3,nseed))
                    do ip=1,nseed
                        call get_grid_index(this%grid, seed(ip), i, j, k)
                        coords(:,ip)=gridpoint(this%grid, i, j, k)
                    end do
                    if (capture) then
                        caps(1)%origin=gridpoint(this%grid, 1, 1, 1)
                        caps(1)%basv=this%grid%basv
                        caps(1)%step=this%grid%step
                        caps(1)%npts=this%grid%npts
                        caps(1)%radius=radius
                        call tropicity_offload(coords, this%b, slab(1:nseed), caps(1))
                    else
                        call tropicity_offload(coords, this%b, slab(1:nseed))
                    end if
                    deallocate(coords)
                else
                    !$omp parallel default(none) &
                    !$omp private(jt,coords,ib,m,nn,ip,i,j,k) &
                    !$omp shared(this,mol,xdens,seed,slab,caps,nseed,nblk) &
                    !$omp shared(capture,radius)
                    call new_jtensor(jt, mol, xdens)
                    allocate(coords(3,JT_BLOCK))
                    ! streamlines differ a lot in length: hand the blocks out
                    ! dynamically
                    !$omp do schedule(dynamic)
                    do ib=1,nblk
                        m=(ib-1)*JT_BLOCK
                        nn=min(JT_BLOCK, nseed-m)
                        do ip=1,nn
                            call get_grid_index(this%grid, seed(m+ip), i, j, k)
                            coords(:,ip)=gridpoint(this%grid, i, j, k)
                        end do
                        if (capture) then
                            caps(ib)%origin=gridpoint(this%grid, 1, 1, 1)
                            caps(ib)%basv=this%grid%basv
                            caps(ib)%step=this%grid%step
                            caps(ib)%npts=this%grid%npts
                            caps(ib)%radius=radius
                            call tropicity_batch(jt, coords(:,1:nn), this%b, &
                                'total', slab(m+1:m+nn), caps(ib))
                        else
                            call tropicity_batch(jt, coords(:,1:nn), this%b, &
                                'total', slab(m+1:m+nn))
                        end if
                    end do
                    !$omp end do
                    deallocate(coords)
                    call del_jtensor(jt)
                    !$omp end parallel
                end if

                ! the starting points keep the label of their own streamline
                do m=1,nseed
                    label(seed(m))=slab(m)
                    assigned(seed(m))=.true.
                end do
                if (capture) then
                    do ib=1,nblk
                        do m=1,caps(ib)%n
                            n=caps(ib)%node(m)
                            if (.not.assigned(n)) then
                                label(n)=caps(ib)%lab(m)
                                assigned(n)=.true.
                            end if
                        end do
                    end do
                end if
                deallocate(caps)
                ntraced=ntraced+nseed
            end if

            if (stride == 1) exit
            stride=stride/2
        end do

        call tropicity_summary(label)
        if (capture) then
            write(str_g, '(a,i0,a,i0,a)') '   ', ntraced, &
                ' streamlines followed for ', npts, ' grid points'
            call msg_out(str_g)
            call nl
        end if

        allocate(jpart(p1,p2,p3,3), val(p1,p2,p3))
        do l=1,3
            do k=1,p3
                do j=1,p2
                    do i=1,p1
                        n=i+(j-1)*p1+(k-1)*p1*p2
                        if (label(n) == part(l)) then
                            jpart(i,j,k,:)=this%vec(:,n)
                        else
                            jpart(i,j,k,:)=0.d0
                        end if
                        val(i,j,k)=real(label(n), DP)
                    end do
                end do
            end do
            call write_vtk_vector_imagedata('jvec_' // trim(pname(l)) // &
                '.vti', this%grid, jpart)
        end do
        call write_vtk_imagedata('tropicity.vti', this%grid, val)
        deallocate(jpart, val, label, assigned, seed, slab)
    end subroutine

    subroutine jmod2_vtkplot(this, tag)
    ! based on jmod_vtkplot
    ! purpose: write all information on one file
        use vtkplot_module
        type(jfield_t) :: this
        character(*), optional :: tag

        integer(I4) :: p1, p2, p3
        integer(I4) :: i, j, k
        real(DP), dimension(3) :: norm, mag, v, coord
        real(DP) :: sgn
        real(DP), dimension(:,:), pointer :: buf
        real(DP), dimension(:,:,:), allocatable :: val


        call get_grid_size(this%grid, p1, p2, p3)
        allocate(val(p1,p2,p3))

        mag = this%b

        buf => this%vec
        do k=1,p3
            do j=1,p2
                do i=1,p1
                    v = buf(:,i+(j-1)*p1+(k-1)*p1*p2)
                    coord=gridpoint(this%grid,i,j,k)
                    val(i,j,k)=(sqrt(sum(v**2)))
                    coord=coord-dot_product(mag,coord)*mag
                    norm=cross_product(mag,coord)
                    sgn=dot_product(norm,v)
                    if (sgn.lt.0.0d0) then
                        val(i,j,k) = -1.0d0*val(i,j,k)
                    end if
                end do
            end do
        end do
        if (present(tag)) then
          call write_vtk_imagedata('jmod'// tag // '.vti', this%grid, val)
        else
          call write_vtk_imagedata('jmod.vti', this%grid, val)
        end if
        deallocate(val)
    end subroutine

    subroutine write_jvec(coord, v, fd)
        real(DP), dimension(:), intent(in) :: coord, v
        integer(I4), intent(in)            :: fd

        if (fd == 0) return

        write(fd, '(6f11.7)')  coord, v
    end subroutine

!    subroutine write_njvec(coord,v,fd)
!        real(DP), dimension(:), intent(in) :: coord, v
!        integer(I4), intent(in) :: fd
!
!        real(DP) :: nfac
!
!        if (fd == 0) return
!
!        nfac=sqrt(sum(v(:)**2))
!        if (nfac < 1.d-15) then
!            write(fd, '(6f11.7)')  coord, 0.d0, 0.d0, 0.d0
!        else
!            write(fd, '(6f11.7)')  coord, v/nfac
!        end if
!    end subroutine

!    subroutine write_jproj(coord,v,grid,fd)
!        real(DP), dimension(:), intent(in) :: coord, v
!        type(grid_t) :: grid
!        integer(I4), intent(in) :: fd
!
!        real(DP) :: jprj
!        real(DP), dimension(3) :: norm
!
!        if (fd == 0) return
!        norm=get_grid_normal(grid)
!
!        jprj=dot_product(norm,v)
!        write(fd, '(3e19.12)') coord, jprj
!    end subroutine

    subroutine write_jmod(coord,v,fd)
        real(DP), dimension(:), intent(in) :: coord, v
        integer(I4), intent(in) :: fd

        real(DP) :: jmod

        if (fd == 0) return

        jmod=sqrt(sum(v**2))
        write(fd, '(6f11.7)')  coord, jmod
    end subroutine

    subroutine print_jt(coord, jt)
        real(DP), dimension(3), intent(in)   :: coord
        real(DP), dimension(3,3), intent(in) :: jt

        integer(I4) :: l
        print *
        print '(a,3f12.8)', 'Current tensor at ', coord
        print *, '======================================='
        print '(3e19.12)', (jt(l,:), l=1,3)
        print *
        print '(a,e19.12)', ' Trace:', jt(1,1)+jt(2,2)+jt(3,3)
    end subroutine

    subroutine acid_vtkplot(this)
        use vtkplot_module
        type(jfield_t) :: this

        integer(I4) :: p1, p2, p3, idx
        integer(I4) :: i, j, k
        real(DP), dimension(:,:), pointer       :: jtens
        real(DP), dimension(:,:,:), allocatable :: val


        call get_grid_size(this%grid, p1, p2, p3)
        allocate(val(p1,p2,p3))

        jtens => this%tens
        idx = 0
        do k=1,p3
            do j=1,p2
                do i=1,p1
                    idx = i+(j-1)*p1 + (k-1)*p1*p2
                    val(i,j,k)= get_acid(jtens(:,idx))
                end do
            end do
        end do
        call write_vtk_imagedata('acid.vti', this%grid, val)
        deallocate(val)
    end subroutine

    ! The two parts of the current density tensor T(a,b) = dJ_a/dB_b that
    ! ACID does not use. ACID is the size of the symmetric traceless part.
    !
    ! Essential.lorentz=on: the isotropically averaged Lorentz force
    ! density per unit of B^2 (G. Monaco and R. Zanasi, J. Chem. Phys. 153,
    ! 104114 (2020)), which is the antisymmetric part,
    !
    !   f_a = 1/12 sum_bc eps_abc Jel_bc,    Jel = -T,
    !
    ! Jel being the tensor of the electric current density (GIMIC's tensor
    ! contracted with -B, as for the magnetizability). 2 (r - r0).f is the
    ! density of the isotropic magnetizability for r measured from r0; f
    ! itself does not depend on r0. For a closed-shell atom f = -rho r/12.
    !
    ! Essential.trace=on: a third of the trace of T, the average over all
    ! field directions of the component of the current density along the
    ! field, with the sign of the current density that GIMIC writes
    ! (jvec). It is a pseudoscalar and vanishes on mirror planes.
    !
    ! lorentz.txt (x, y, z, f_x, f_y, f_z) and jtrace.txt (x, y, z, trace/3)
    ! for every grid, lorentz.vti and jtrace.vti for evenly spaced grids,
    ! lorentz.vtu and jtrace.vtu for file and quadrature grids if the mesh
    ! grid.1.ele is there.
    ! Atomic units. Only for the total current.
    subroutine tensor_parts_plots(this)
        use vtkplot_module
        type(jfield_t) :: this

        integer(I4) :: p1, p2, p3, n, np, i, j, k, fd
        real(DP), dimension(:,:), pointer :: t
        real(DP), allocatable :: f(:,:), tr(:)
        real(DP), allocatable :: vec(:,:,:,:), val(:,:,:)
        real(DP), allocatable :: xyz(:,:)
        integer(int32), allocatable :: cells(:,:)
        real(DP) :: fmax
        logical :: is_regular, has_mesh

        call get_grid_size(this%grid, p1, p2, p3)
        np=p1*p2*p3
        t => this%tens
        is_regular = trim(this%grid%mode) /= 'file' .and. &
            trim(this%grid%gtype) == 'even'
        ! file and quadrature grids: .vtu files on the tetrahedral mesh
        has_mesh=.false.
        if (.not.is_regular) then
            call read_mesh_cells(np, cells, has_mesh)
            if (has_mesh) then
                allocate(xyz(3,np))
                do n=1,np
                    call get_grid_index(this%grid, n, i, j, k)
                    xyz(:,n)=gridpoint(this%grid, i, j, k)
                end do
            end if
        end if

        if (settings%lorentz) then
            allocate(f(3,np))
            do n=1,np
                f(:,n)=lorentz_force_density(t(:,n))
            end do
            call getfd(fd)
            open(fd, file='lorentz.txt', status='unknown')
            do n=1,np
                call get_grid_index(this%grid, n, i, j, k)
                write(fd, '(3f16.10,3es20.10)') gridpoint(this%grid, i, j, k), &
                    f(:,n)
            end do
            call closefd(fd)
            fmax=sqrt(maxval(sum(f**2, dim=1)))
            call msg_out('Isotropically averaged Lorentz force density &
                &per B^2, atomic units:')
            write(str_g, '(a,es14.6)') '   max |f| = ', fmax
            call msg_out(str_g)
            call msg_out('   written to lorentz.txt')
            if (is_regular) then
                allocate(vec(p1,p2,p3,3))
                do n=1,np
                    call get_grid_index(this%grid, n, i, j, k)
                    vec(i,j,k,:)=f(:,n)
                end do
                call write_vtk_vector_imagedata('lorentz.vti', this%grid, vec)
                deallocate(vec)
            else if (has_mesh) then
                call write_vtk_vector_unstructuredgrid('lorentz.vtu', xyz, &
                    transpose(f), cells)
            end if
            deallocate(f)
            call nl
        end if

        if (settings%trace) then
            allocate(tr(np))
            do n=1,np
                tr(n)=(t(1,n)+t(5,n)+t(9,n))/3.d0
            end do
            call getfd(fd)
            open(fd, file='jtrace.txt', status='unknown')
            do n=1,np
                call get_grid_index(this%grid, n, i, j, k)
                write(fd, '(3f16.10,es20.10)') gridpoint(this%grid, i, j, k), &
                    tr(n)
            end do
            call closefd(fd)
            call msg_out('A third of the trace of the current density &
                &tensor, atomic units:')
            write(str_g, '(a,es14.6)') '   max |trace/3| = ', maxval(abs(tr))
            call msg_out(str_g)
            call msg_out('   written to jtrace.txt')
            if (is_regular) then
                allocate(val(p1,p2,p3))
                do n=1,np
                    call get_grid_index(this%grid, n, i, j, k)
                    val(i,j,k)=tr(n)
                end do
                call write_vtk_imagedata('jtrace.vti', this%grid, val)
                deallocate(val)
            else if (has_mesh) then
                call write_vtk_scalar_unstructuredgrid('jtrace.vtu', xyz, &
                    tr, cells)
            end if
            deallocate(tr)
            call nl
        end if
    end subroutine

    ! The tetrahedra of the mesh grid.1.ele, if the file is there and fits a
    ! grid of np points
    subroutine read_mesh_cells(np, cells, ok)
        use iso_fortran_env, only: int32
        integer(I4), intent(in) :: np
        integer(int32), allocatable, intent(out) :: cells(:,:)
        logical, intent(out) :: ok

        integer(int32) :: ncells, dummy1, dummy2, n

        inquire(file='grid.1.ele', exist=ok)
        if (.not.ok) return
        open(GRIDELE, file='grid.1.ele')
        read(GRIDELE, *) ncells, dummy1, dummy2
        allocate(cells(4,ncells))
        do n=1,ncells
            read(GRIDELE, *) dummy1, cells(1:4,n)
        end do
        close(GRIDELE)
        if (ncells > 0) then
            if (maxval(cells) > np .or. minval(cells) < 1) then
                call msg_warn('grid.1.ele does not belong to this grid: &
                    &no .vtu files for lorentz and trace')
                ok=.false.
            end if
        end if
    end subroutine

    ! f_a = -1/12 sum_bc eps_abc T(b,c), with T(b,c) = tens(b+3*(c-1)); see
    ! tensor_parts_plots
    pure function lorentz_force_density(tens) result(f)
        real(DP), dimension(9), intent(in) :: tens
        real(DP), dimension(3) :: f

        f(1)=-(tens(8)-tens(6))/12.d0
        f(2)=-(tens(3)-tens(7))/12.d0
        f(3)=-(tens(4)-tens(2))/12.d0
    end function

    ! With prop=on: stop with a message if the grid is not read from a file,
    ! if one of the files of get_property is missing, if their numbers of
    ! atoms or points do not agree with each other and with the grid, or if
    ! Properties.nuclei names an atom that is not there. Called before the
    ! current density is computed (also in a dry run).
    subroutine check_property_files(grid, mol)
        type(grid_t), intent(in) :: grid
        type(molecule_t) :: mol
        type(atom_t), pointer :: atm
        real(DP) :: xyz(3), centre(3)

        integer :: i, natoms, nlines, npts, nw, nsum, idx, n
        logical :: exists
        character(len=12), dimension(4), parameter :: needed = &
            (/ 'coord.au    ', 'gridfile.grd', 'grid_w.grd  ', 'nelpts.info ' /)

        if (trim(grid%mode) /= 'file') then
            call msg_error('prop=on needs the grid read from a file: &
                &Grid(file) { file=gridfile.grd }')
            stop 1
        end if
        ! with prop=on the properties were asked for: a missing file is an error
        do i=1,size(needed)
            inquire(FILE=trim(needed(i)), EXIST=exists)
            if (.not.exists) then
                call msg_error('prop=on: the file ' // trim(needed(i)) // &
                    ' is missing (gimic-prepare --mode shielding writes it)')
                stop 1
            end if
        end do

        open(unit=15, file="nelpts.info")
        natoms = getnlines(15)
        nsum = 0
        do i=1,natoms
            read(15,*) idx, n
            nsum = nsum + n
        end do
        close(15)
        open(unit=15, file="coord.au")
        nlines = getnlines(15)
        if (nlines /= natoms) then
            write(str_g, '(a,i0,a,i0,a)') 'prop=on: coord.au has ', nlines, &
                ' atoms, nelpts.info ', natoms, ': the files do not belong together'
            call msg_error(str_g)
            stop 1
        end if

        if (natoms /= get_natoms(mol)) then
            call msg_error('prop=on: coord.au and MOL have different atom counts')
            stop 1
        end if
        do i=1,natoms
            read(15,*) xyz
            call get_atom(mol, i, atm)
            call get_coord(atm, centre)
            ! Same tolerance in bohr as gimic-prepare --grid-from.
            if (.not.all(abs(xyz-centre) <= 1.d-6)) then
                write(str_g,'(a,i0)') 'prop=on: coord.au and MOL differ at atom ', i
                call msg_error(str_g)
                stop 1
            end if
        end do
        close(15)

        ! the property routine assumes the same points in the same order in
        ! all files and in the grid the current density is computed on
        open(unit=15, file="grid_w.grd")
        nw = getnlines(15)
        close(15)
        open(unit=15, file="gridfile.grd")
        npts = getnlines(15)
        if (nw /= npts .or. nsum /= npts .or. product(grid%npts) /= npts) then
            write(str_g, '(a,4(a,i0))') 'prop=on: the numbers of points differ: ', &
                'gridfile.grd ', npts, ', grid_w.grd ', nw, &
                ', nelpts.info ', nsum, ', grid ', product(grid%npts)
            call msg_error(str_g)
            stop 1
        end if

        ! Grid.file may point to a different file of the same length.
        do i=1,npts
            read(15,*) xyz
            if (.not.all(abs(xyz-grid%xdata(:,i)) <= 1.d-12)) then
                write(str_g,'(a,i0)') 'prop=on: Grid.file and gridfile.grd differ at point ', i
                call msg_error(str_g)
                stop 1
            end if
        end do
        close(15)

        ! one number per atom for the rotational properties
        if (settings%rotational_g .or. settings%spin_rotation) then
            if (allocated(settings%isotope_masses)) then
                if (size(settings%isotope_masses) /= natoms) then
                    write(str_g, '(a,i0,a,i0,a)') 'Properties.isotope_masses: ', &
                        size(settings%isotope_masses), ' numbers for ', natoms, &
                        ' atoms (one per atom, 0 = default)'
                    call msg_error(str_g)
                    stop 1
                end if
            end if
        end if
        if (settings%spin_rotation .or. settings%rotational_g .or. &
            settings%nucleus /= 0 .or. settings%hyperfine) then
            if (allocated(settings%nuclear_g)) then
                if (size(settings%nuclear_g) /= natoms) then
                    write(str_g, '(a,i0,a,i0,a)') 'Properties.nuclear_g: ', &
                        size(settings%nuclear_g), ' numbers for ', natoms, &
                        ' atoms (one per atom, 0 = default)'
                    call msg_error(str_g)
                    stop 1
                end if
            end if
        end if

        if (allocated(settings%nuclei)) then
            do i=1,size(settings%nuclei)
                if (settings%nuclei(i) < 1 .or. settings%nuclei(i) > natoms) then
                    write(str_g, '(a,i0,a,i0)') 'Properties.nuclei: ', &
                        settings%nuclei(i), ' is not an atom number from 1 to ', natoms
                    call msg_error(str_g)
                    stop 1
                end if
            end do
        end if
    end subroutine

    ! xdensff with Essential.prop=on: what the current of a calculation in
    ! a finite magnetic field B does, by the same integrals over the
    ! molecular grid as get_property, but for the current itself instead of
    ! its derivative with respect to the field.
    !
    ! With the particle current j of GIMIC (minus the charge current), in
    ! atomic units (SI based, mu_0/4 pi = alpha^2):
    !
    !   B_ind(R_K) = -alpha^2 int (r - R_K) x j / |r - R_K|^3 d^3r
    !
    ! is the magnetic field of the current at nucleus K (Biot-Savart), and
    !
    !   m = -1/2 int r x j d^3r
    !
    ! the magnetic moment of the current about the origin of the
    ! coordinates. Both are expectation values of the state in the field,
    ! nothing is expanded in B. Divided by the field they are a secant, not
    ! a derivative:
    !
    !   -B_ind.B/B^2 -> sigma(B along the field),   m.B/B^2 -> xi,
    !
    ! the shielding and the magnetizability for the direction of the field,
    ! as |B| -> 0 for a closed shell.
    !
    ! The orbital current and the spin current (1/2 curl s, when the file
    ! has the spin matrices) are integrated separately. The field of the
    ! spin current at a nucleus is the hyperfine field of the spin density:
    ! the contact term comes out of the integral, whose integrand near the
    ! nucleus is the radial derivative of the spin density. The moment of
    ! the spin current is -1/2 int s d^3r.
    !
    ! The tensor in this%tens is overwritten when another part of the
    ! current has to be computed: call this last.
    subroutine finite_field_property(this, mol, xdens)
        use vtkplot_module
        type(jfield_t) :: this
        type(molecule_t) :: mol
        type(dens_t) :: xdens

        ! the atomic unit of the magnetic dipole moment, e hbar/m_e = 2 mu_B
        real(DP), parameter :: AU2JT = 1.85480201566d-23
        ! as in get_property
        real(DP), parameter :: fac_au2simag = 7.89104d-29
        real(DP), parameter :: a2 = 1.d0/137.0359998d0**2
        character(len=8), dimension(3), parameter :: &
            pname = (/ 'orbital ', 'spin    ', 'total   ' /)
        character(len=18), dimension(3), parameter :: &
            signames = (/ 'sigma_par         ', 'sigma_par_orbital ', &
                          'sigma_par_spin    ' /), &
            chinames = (/ 'intchi_par        ', 'intchi_par_orbital', &
                          'intchi_par_spin   ' /)
        real(DP), allocatable :: wg(:), coord(:,:), jp(:,:,:), vdata(:,:)
        real(DP), allocatable :: bind(:,:,:)
        integer(int32), allocatable :: cells(:,:)
        integer, allocatable :: nuclei(:)
        character(2), allocatable :: symbols(:)
        real(DP), dimension(3) :: field, bhat, d, c, v
        real(DP), dimension(3,3) :: mom, jint
        real(DP) :: b, dd, f, along
        integer :: i, k, n, p, npts, natoms, ncells, dummy, np, nv, fd
        logical :: elements_exists, have_spin
        character(16) :: saved, held
        character(len=70) :: filename
        type(atom_t), pointer :: atm

        natoms = get_natoms(mol)
        npts = size(this%tens, 2)
        field = xdens%ff_field
        b = norm2(field)
        bhat = field/b
        have_spin = (xdens%nff == 4)
        np = 1
        if (have_spin) np = 3

        allocate(coord(natoms,3), wg(npts), symbols(natoms))
        open(unit=15, file="coord.au")
        do i=1, natoms
            read(15,*) coord(i,1:3)
            call get_atom(mol, i, atm)
            symbols(i) = atm%symbol
        end do
        close(15)
        open(unit=15, file="grid_w.grd")
        do i=1, npts
            read(15,*) wg(i)
        end do
        close(15)

        if (allocated(settings%nuclei)) then
            allocate(nuclei(size(settings%nuclei)))
            nuclei = settings%nuclei
        else
            allocate(nuclei(natoms))
            nuclei = (/ (i, i=1,natoms) /)
        end if
        if (.not.settings%shielding) then
            deallocate(nuclei)
            allocate(nuclei(0))
        end if

        inquire(FILE='grid.1.ele', EXIST=elements_exists)
        if (elements_exists) then
            open(GRIDELE, file='grid.1.ele')
            read(GRIDELE, *) ncells, dummy, dummy
            allocate(cells(4,ncells))
            do i=1, ncells
                read(GRIDELE, *) dummy, cells(1:4,i)
            end do
            close(GRIDELE)
        end if

        ! the current itself (atomic units) at the grid points:
        ! jp(:,:,1) orbital, jp(:,:,2) spin, jp(:,:,3) total
        allocate(jp(3,npts,3))
        jp = 0.d0
        saved = settings%xdensff_current
        held = saved
        if (.not.have_spin) held = 'orbital'
        select case (trim(held))
        case ('orbital')
            call take(1)
            if (have_spin) then
                call compute('spin')
                call take(2)
            end if
            jp(:,:,3) = jp(:,:,1) + jp(:,:,2)
        case ('spin')
            call take(2)
            call compute('orbital')
            call take(1)
            jp(:,:,3) = jp(:,:,1) + jp(:,:,2)
        case default
            call take(3)
            call compute('orbital')
            call take(1)
            jp(:,:,2) = jp(:,:,3) - jp(:,:,1)
        end select
        settings%xdensff_current = saved

        ! the field at the nuclei
        allocate(bind(3,3,size(nuclei)))
        bind = 0.d0
        do n=1, size(nuclei)
            k = nuclei(n)
            do p=1, 3
                v = 0.d0
                !$omp parallel do default(shared) private(i,d,dd,f,c) &
                !$omp reduction(+:v)
                do i=1, npts
                    d = this%grid%xdata(:,i) - coord(k,:)
                    dd = sum(d**2)
                    if (dd < 1.d-24) cycle
                    f = -a2*wg(i)/(dd*sqrt(dd))
                    c = cross3(d, jp(:,i,p))
                    v = v + f*c
                end do
                !$omp end parallel do
                bind(:,p,n) = v
            end do
        end do

        ! the moment and the integral of the current
        mom = 0.d0
        jint = 0.d0
        do p=1, 3
            do i=1, npts
                mom(:,p) = mom(:,p) - 0.5d0*wg(i)* &
                    cross3(this%grid%xdata(:,i), jp(:,i,p))
                jint(:,p) = jint(:,p) + wg(i)*jp(:,i,p)
            end do
        end do

        write(*,*) ""
        write(*,*) "****************************************************"
        write(*,*) "Properties of the current in the finite field (xdensff)"
        write(*,"(A,3ES16.8)") " field (au)          ", field
        write(*,"(A,ES16.8,A,ES16.8,A)") " |B| =", b, " au =", b*AU2TESLA, " T"
        write(*,*) "Expectation values of the state in this field. Divided by"
        write(*,*) "the field they are a secant, not a derivative."
        if (have_spin) then
            write(*,*) "spin: the part of the spin current 1/2 curl s, for the"
            write(*,*) "spin as it is in the file (no thermal average)"
        end if

        if (size(nuclei) > 0) then
            write(*,*) ""
            write(*,*) "Magnetic field of the current at the nuclei"
            write(*,*) "B_ind/|B| in ppm (x, y, z, and along the field);"
            write(*,*) "shielding along the field = -B_ind.B/B^2"
        end if
        do n=1, size(nuclei)
            k = nuclei(n)
            write(*,*) ""
            write(*,"(A,I0,2X,A)") " finite-field atom ", k, trim(symbols(k))
            do p=1, 3
                if (.not.have_spin .and. p /= 3) cycle
                write(*,"(1X,A,A8,4F16.6)") "B_ind/|B| ", pname(p), &
                    1.d6*bind(:,p,n)/b, 1.d6*dot_product(bind(:,p,n), bhat)/b
            end do
            do p=1, 3
                if (.not.have_spin .and. p /= 3) cycle
                write(*,"(1X,A,A8,F16.6)") "shielding along the field (ppm) ", &
                    pname(p), -1.d6*dot_product(bind(:,p,n), bhat)/b
            end do
            write(*,"(1X,A,3ES16.8)") "B_ind total (T)   ", &
                bind(:,3,n)*AU2TESLA
        end do

        if (settings%magnetizability) then
            write(*,*) ""
            write(*,*) "Magnetic moment of the current about the origin of the"
            write(*,*) "coordinates (x, y, z, and along the field)"
            do p=1, 3
                if (.not.have_spin .and. p /= 3) cycle
                write(*,"(1X,A,A8,4ES18.10)") "moment (au) ", pname(p), &
                    mom(:,p), dot_product(mom(:,p), bhat)
            end do
            do p=1, 3
                if (.not.have_spin .and. p /= 3) cycle
                write(*,"(1X,A,A8,4F16.8)") "moment (Bohr magnetons) ", &
                    pname(p), 2.d0*mom(:,p), 2.d0*dot_product(mom(:,p), bhat)
            end do
            write(*,"(1X,A,4ES16.8)") "moment total (J/T) ", mom(:,3)*AU2JT, &
                dot_product(mom(:,3), bhat)*AU2JT
            do p=1, 3
                if (.not.have_spin .and. p /= 3) cycle
                along = dot_product(mom(:,p), bhat)/b
                write(*,"(1X,A,A8,F18.8,ES16.6)") &
                    "moment along the field / |B| (au, J/T^2) ", pname(p), &
                    along, along*fac_au2simag
            end do
            write(*,*) "(the magnetizability for this direction when |B| -> 0,"
            write(*,*) " closed shells)"
            write(*,*) ""
            write(*,*) "Integral of the current / |B| (au); it vanishes for a"
            write(*,*) "current without sources. About the point a instead of"
            write(*,*) "the origin, the moment / |B| is larger by 1/2 a x this"
            write(*,*) "vector."
            do p=1, 3
                if (.not.have_spin .and. p /= 3) cycle
                write(*,"(1X,A,A8,3ES16.6)") "integral of j/|B| ", pname(p), &
                    jint(:,p)/b
            end do
        end if
        write(*,*) "****************************************************"

        ! the same numbers for scripts
        open(newunit=fd, file='ff_properties.json', status='replace')
        write(fd,'(a)') '{'
        write(fd,'(a)') ' "units": "atomic units (B_ind and field: 2.35051757e5 T; moment: 2 Bohr magnetons)",'
        write(fd,'(a,3(es24.16,a))') ' "field": [', field(1), ',', field(2), &
            ',', field(3), '],'
        write(fd,'(a,es24.16,a)') ' "field_strength": ', b, ','
        write(fd,'(a,es24.16,a)') ' "field_strength_tesla": ', b*AU2TESLA, ','
        if (xdens%londonff) then
            write(fd,'(a)') ' "london": true,'
        else
            write(fd,'(a)') ' "london": false,'
        end if
        if (have_spin) then
            write(fd,'(a)') ' "spin_matrices": true,'
        else
            write(fd,'(a)') ' "spin_matrices": false,'
        end if
        write(fd,'(a)') ' "nuclei": ['
        do n=1, size(nuclei)
            k = nuclei(n)
            write(fd,'(a,i0,a,a,a)') '  {"atom": ', k, ', "element": "', &
                trim(symbols(k)), '",'
            do p=1, 3
                write(fd,'(a,a,a,3(es24.16,a))') '   "induced_field_', &
                    trim(pname(p)), '": [', bind(1,p,n), ',', bind(2,p,n), &
                    ',', bind(3,p,n), '],'
            end do
            do p=1, 3
                write(fd,'(a,a,a,es24.16,a)') '   "shielding_along_field_ppm_', &
                    trim(pname(p)), '": ', &
                    -1.d6*dot_product(bind(:,p,n), bhat)/b, &
                    merge(' ', ',', p == 3)
            end do
            write(fd,'(a,a)') '  }', merge(' ', ',', n == size(nuclei))
        end do
        write(fd,'(a)') ' ],'
        if (settings%magnetizability) then
            do p=1, 3
                write(fd,'(a,a,a,3(es24.16,a))') ' "moment_', trim(pname(p)), &
                    '": [', mom(1,p), ',', mom(2,p), ',', mom(3,p), '],'
                write(fd,'(a,a,a,es24.16,a)') ' "moment_along_field_', &
                    trim(pname(p)), '": ', dot_product(mom(:,p), bhat), ','
                write(fd,'(a,a,a,3(es24.16,a))') ' "current_integral_', &
                    trim(pname(p)), '": [', jint(1,p), ',', jint(2,p), ',', &
                    jint(3,p), '],'
            end do
        end if
        write(fd,'(a)') ' "experimental": true'
        write(fd,'(a)') '}'
        close(fd)
        write(*,*) 'written ff_properties.json'

        ! the integrands of the components along the field, per unit field
        if (elements_exists) then
            nv = 1
            if (have_spin) nv = 3
            allocate(vdata(npts,nv))
            do n=1, size(nuclei)
                k = nuclei(n)
                do i=1, npts
                    d = this%grid%xdata(:,i) - coord(k,:)
                    dd = sum(d**2)
                    f = 0.d0
                    if (dd >= 1.d-24) f = 1.d6*a2/(dd*sqrt(dd))/b
                    vdata(i,1) = f*dot_product(cross3(d, jp(:,i,3)), bhat)
                    if (have_spin) then
                        vdata(i,2) = f*dot_product(cross3(d, jp(:,i,1)), bhat)
                        vdata(i,3) = f*dot_product(cross3(d, jp(:,i,2)), bhat)
                    end if
                end do
                write (filename,'(a,i0,a)') "sigma_", k, ".vtu"
                call write_vtk_scalars_unstructuredgrid(trim(filename), &
                    this%grid%xdata, signames(1:nv), vdata, cells)
                write(*,*) 'written ', trim(filename)
            end do
            if (settings%magnetizability) then
                do i=1, npts
                    c = this%grid%xdata(:,i)
                    vdata(i,1) = -0.5d0*dot_product(cross3(c, jp(:,i,3)), bhat)/b
                    if (have_spin) then
                        vdata(i,2) = -0.5d0*dot_product(cross3(c, jp(:,i,1)), bhat)/b
                        vdata(i,3) = -0.5d0*dot_product(cross3(c, jp(:,i,2)), bhat)/b
                    end if
                end do
                call write_vtk_scalars_unstructuredgrid("intchi.vtu", &
                    this%grid%xdata, chinames(1:nv), vdata, cells)
                write(*,*) 'written intchi.vtu'
            end if
            deallocate(vdata, cells)
        end if

        deallocate(coord, wg, symbols, nuclei, jp, bind)

    contains
        ! the current of the tensor in this%tens: T_ab = j_a B_b/B^2
        subroutine take(p)
            integer, intent(in) :: p
            integer :: i

            do i=1, npts
                jp(:,i,p) = matmul(reshape(this%tens(:,i),(/3,3/)), field)
            end do
        end subroutine

        subroutine compute(part)
            character(*), intent(in) :: part

            settings%xdensff_current = part
            call calc_jtensors(this, mol, xdens)
        end subroutine

        pure function cross3(p, q) result(c)
            real(DP), dimension(3), intent(in) :: p, q
            real(DP), dimension(3) :: c

            c(1) = p(2)*q(3) - p(3)*q(2)
            c(2) = p(3)*q(1) - p(1)*q(3)
            c(3) = p(1)*q(2) - p(2)*q(1)
        end function
    end subroutine

    ! Effective nuclear charge of the one-electron spin-orbit operator that
    ! stands in for the two-electron spin-orbit terms: Koseki, Schmidt and
    ! Gordon, J. Phys. Chem. 96, 10768 (1992) for H to Ar. Heavier elements
    ! keep the nuclear charge (the published values there belong to
    ! effective core potentials).
    function so_effective_charge(z) result(zeff)
        real(DP), intent(in) :: z
        real(DP) :: zeff

        if (z <= 2.5d0) then
            zeff = z
        else if (z <= 10.5d0) then
            zeff = z*(0.3d0 + 0.05d0*z)
        else if (z <= 18.5d0) then
            zeff = z*(1.05d0 - 0.0125d0*z)
        else
            zeff = z
        end if
    end function

    ! The EPR g tensor of an open-shell molecule from the spin current
    ! j_s = j_alpha - j_beta that the field induces (atomic units):
    !
    !   Delta g(b,a) = alpha^2/(2S) sum_N Z_N
    !                  int [r_N x T_s(:,b)]_a / r_N^3 d^3r
    !                  - alpha^2/S (<T>_alpha - <T>_beta) delta_ab
    !
    ! with T_s(:,b) the spin current density of the field component b as
    ! GIMIC stores it and r_N from nucleus N. The first term is the
    ! one-electron spin-orbit/orbital-Zeeman cross term together with its
    ! one-electron gauge correction (the diamagnetic part of the current);
    ! Z_N is an effective charge by default, which stands in for the
    ! two-electron spin-orbit terms. The second is the relativistic mass
    ! correction. g = g_e + Delta g, row = component of the field, column =
    ! component of the spin. Called after the spin-density current.
    subroutine gtensor_property(this, mol, xdens)
        use vtkplot_module
        type(jfield_t) :: this
        type(molecule_t) :: mol
        type(dens_t) :: xdens

        real(DP), parameter :: G_ELECTRON = 2.00231930436256d0
        character(len=9), dimension(4), parameter :: names = &
            (/ 'gshift_xx', 'gshift_yy', 'gshift_zz', 'gshift_mc' /)
        real(DP), allocatable :: wg(:), coord(:,:), zso(:), tau(:), &
            vdata(:,:), dgat(:,:,:)
        integer(int32), allocatable :: cells(:,:)
        real(DP), dimension(3,3) :: dg, t
        real(DP), dimension(3) :: r, c
        real(DP) :: nspin, s, fac, r3, rmc, f
        integer :: i, k, a, b, npts, natoms, ncells, dummy
        logical :: elements_exists, user_charges
        type(jtensor_t) :: jt

        natoms = get_natoms(mol)
        npts = size(this%tens, 2)
        if (.not.allocated(this%rho)) then
            call msg_error('gtensor_property(): the spin density on the &
                &grid is missing')
            stop 1
        end if
        allocate(coord(natoms,3), wg(npts))
        open(unit=15, file="coord.au")
        do i=1, natoms
            read(15,*) coord(i,1:3)
        end do
        close(15)
        open(unit=15, file="grid_w.grd")
        do i=1, npts
            read(15,*) wg(i)
        end do
        close(15)
        inquire(FILE='grid.1.ele', EXIST=elements_exists)
        if (elements_exists) then
            open(GRIDELE, file='grid.1.ele')
            read(GRIDELE, *) ncells, dummy, dummy
            allocate(cells(4,ncells))
            do i=1, ncells
                read(GRIDELE, *) dummy, cells(1:4,i)
            end do
            close(GRIDELE)
        end if

        ! the charges of the spin-orbit operator
        allocate(zso(natoms))
        do k=1, natoms
            if (settings%so_effective_charges) then
                zso(k) = so_effective_charge(this%zcharge(k))
            else
                zso(k) = this%zcharge(k)
            end if
        end do
        user_charges = .false.
        if (allocated(settings%so_charges)) then
            if (size(settings%so_charges) /= natoms) then
                call msg_error('Properties.so_charges needs one number per &
                    &atom (0 for the default)')
                stop 1
            end if
            do k=1, natoms
                if (settings%so_charges(k) /= 0.d0) then
                    zso(k) = settings%so_charges(k)
                    user_charges = .true.
                end if
            end do
        end if

        nspin = sum(wg*this%rho)
        s = 0.5d0*real(nint(nspin), DP)
        write(*,*) ""
        write(*,*) "EPR g tensor from the spin current"
        write(*,"(X,A,F14.8)") "unpaired electrons on the grid: ", nspin
        write(*,"(X,A,F6.1)") "S = ", s
        if (nint(nspin) < 1 .or. abs(nspin - nint(nspin)) > 1.d-2) then
            call msg_error('gtensor: the spin density does not integrate &
                &to a whole, positive number of unpaired electrons')
            stop 1
        end if
        if (settings%so_effective_charges) then
            write(*,*) "one-electron spin-orbit operator with effective &
                &nuclear charges (H to Ar)"
        else
            write(*,*) "one-electron spin-orbit operator with the nuclear &
                &charges (no two-electron terms)"
        end if
        do k=1, natoms
            write(*,"(X,A,I0,X,A2,A,F10.4)") "spin-orbit charge of atom ", k, &
                this%symbols(k), " = ", zso(k)
        end do

        ! relativistic mass correction
        allocate(tau(npts))
        call new_jtensor(jt, mol, xdens)
        call spin_kinetic_batch(jt, this%grid%xdata, tau)
        call del_jtensor(jt)
        rmc = -ALPHA_FS**2/s*sum(wg*tau)

        fac = 1.d6*ALPHA_FS**2/(2.d0*s)
        allocate(vdata(npts,4), dgat(3,3,natoms))
        vdata = 0.d0
        dgat = 0.d0
        do i=1, npts
            t = reshape(this%tens(:,i), (/3,3/))
            do k=1, natoms
                r = this%grid%xdata(:,i) - coord(k,:)
                r3 = sum(r*r)**1.5d0
                f = fac*zso(k)/r3
                do b=1, 3
                    c(1) = r(2)*t(3,b) - r(3)*t(2,b)
                    c(2) = r(3)*t(1,b) - r(1)*t(3,b)
                    c(3) = r(1)*t(2,b) - r(2)*t(1,b)
                    dgat(b,:,k) = dgat(b,:,k) + wg(i)*f*c
                    vdata(i,b) = vdata(i,b) + f*c(b)
                end do
            end do
            vdata(i,4) = -1.d6*ALPHA_FS**2/s*tau(i)
        end do
        dg = sum(dgat, dim=3)

        write(*,*) ""
        write(*,*) "g shifts in ppm; tensors: row = component of the field,"
        write(*,*) "column = component of the spin"
        do a=1, 3
            write(*,"(X,A,I1,3F16.4)") "Delta g spin-orbit row ", a, dg(a,:)
        end do
        write(*,"(X,A,F16.4)") "Delta g mass correction (isotropic) = ", &
            1.d6*rmc
        do a=1, 3
            dg(a,a) = dg(a,a) + 1.d6*rmc
            write(*,"(X,A,I1,3F16.4)") "Delta g row ", a, dg(a,:)
        end do
        write(*,"(X,A,F16.4)") "Delta g isotropic = ", &
            (dg(1,1) + dg(2,2) + dg(3,3))/3.d0
        this%gtens = 1.d-6*dg
        do a=1, 3
            this%gtens(a,a) = this%gtens(a,a) + G_ELECTRON
            write(*,"(X,A,I1,3F16.8)") "g row ", a, this%gtens(a,:)
        end do
        write(*,"(X,A,F16.8)") "g isotropic = ", (this%gtens(1,1) + &
            this%gtens(2,2) + this%gtens(3,3))/3.d0
        this%have_g = .true.
        write(*,*) "spin-orbit part by the nucleus of the spin-orbit &
            &operator (isotropic, ppm)"
        do k=1, natoms
            write(*,"(X,A,I0,X,A2,F16.4)") "Delta g of atom ", k, &
                this%symbols(k), (dgat(1,1,k) + dgat(2,2,k) + dgat(3,3,k))/3.d0
        end do

        if (elements_exists) then
            call write_vtk_scalars_unstructuredgrid('gshift.vtu', &
                this%grid%xdata, names, vdata, cells)
            write(*,*) 'written gshift.vtu'
        end if
        write(*,*) "****************************************************"
        deallocate(wg, coord, zso, tau, vdata, dgat)
        if (allocated(cells)) deallocate(cells)
    end subroutine

    ! Hyperfine coupling tensors and the spin part of the shielding of an
    ! open-shell molecule from the spin density rho_s = rho_alpha - rho_beta
    ! (first order, non-relativistic), in atomic units:
    !
    !   A_K(a,b) = alpha^2 g_e g_K / (8 S m_p)
    !              * [ 8 pi/3 rho_s(R_K) delta_ab
    !                  + int rho_s(r) (3 r_a r_b - r^2 delta_ab)/r^5 d^3r ]
    !
    ! with r from nucleus K: the Fermi-contact term, which is the spin
    ! density at the nucleus, and the spin-dipole term, which is integrated
    ! on the grid of get_property. S = (N_alpha - N_beta)/2 and rho_s is
    ! that of the component M_S = S. The spin-orbit correction is not
    ! included.
    !
    ! The spin (Curie) part of the shielding at the temperature T, for an
    ! isotropic g = g_e and without zero-field splitting, is
    !
    !   sigma_K^S = - g_e mu_B S(S+1) / (3 k T) * A_K / (g_K mu_N)
    !
    ! which does not depend on g_K. Called after the spin-density current:
    ! this%rho then holds rho_s on the grid.
    subroutine hyperfine_property(this, mol, xdens)
        use vtkplot_module
        type(jfield_t) :: this
        type(molecule_t) :: mol
        type(dens_t) :: xdens

        real(DP), parameter :: G_ELECTRON = 2.00231930436256d0
        real(DP), parameter :: KBOLTZ_AU = 3.166811563d-6
        real(DP), parameter :: PI_C = 3.14159265358979324d0
        character(len=12), dimension(4), parameter :: names = &
            (/ 'spin_density', 'hfc_dip_xx  ', 'hfc_dip_yy  ', 'hfc_dip_zz  ' /)
        real(DP), parameter :: fac_au2si = 1.26726063d9
        real(DP), allocatable :: wg(:), coord(:,:), rnuc(:,:), tnuc(:,:), &
            rhonuc(:), gnuc(:), vdata(:,:), tspin(:,:,:)
        integer(int32), allocatable :: cells(:,:)
        integer, allocatable :: nuclei(:)
        logical, allocatable :: nmr_default(:)
        real(DP), dimension(3,3) :: sd, a, sig, kten
        real(DP) :: kfac, kiso, jfac
        integer :: n2, k2
        real(DP), dimension(3) :: r
        real(DP) :: nspin, s, pk, fc, r2, r5, to_mhz, sfac, siso, gfc
        integer :: i, k, n, l, m, npts, natoms, ncells, dummy, z
        logical :: elements_exists
        type(jtensor_t) :: jt
        character(len=70) :: filename

        natoms = get_natoms(mol)
        npts = size(this%tens, 2)
        if (.not.allocated(this%rho)) then
            call msg_error('hyperfine_property(): the spin density on the &
                &grid is missing')
            stop 1
        end if

        allocate(coord(natoms,3), wg(npts))
        open(unit=15, file="coord.au")
        do i=1, natoms
            read(15,*) coord(i,1:3)
        end do
        close(15)
        open(unit=15, file="grid_w.grd")
        do i=1, npts
            read(15,*) wg(i)
        end do
        close(15)

        if (allocated(settings%nuclei)) then
            allocate(nuclei(size(settings%nuclei)))
            nuclei = settings%nuclei
        else
            allocate(nuclei(natoms))
            nuclei = (/ (i, i=1,natoms) /)
        end if

        inquire(FILE='grid.1.ele', EXIST=elements_exists)
        if (elements_exists) then
            open(GRIDELE, file='grid.1.ele')
            read(GRIDELE, *) ncells, dummy, dummy
            allocate(cells(4,ncells))
            do i=1, ncells
                read(GRIDELE, *) dummy, cells(1:4,i)
            end do
            close(GRIDELE)
        end if

        ! nuclear g factors
        allocate(gnuc(natoms), nmr_default(natoms))
        nmr_default = .true.
        do k=1, natoms
            z = element_number(this%symbols(k))
            if (z == 0) z = nint(this%zcharge(k))
            if (z >= 1 .and. z <= NUCDATA_MAX) then
                gnuc(k) = nuc_g(z)
            else
                gnuc(k) = 0.d0
            end if
        end do
        if (allocated(settings%nuclear_g)) then
            where (settings%nuclear_g /= 0.d0)
                gnuc = settings%nuclear_g
                nmr_default = .false.
            end where
        end if

        ! the spin density at the nuclei
        allocate(rnuc(3,natoms), tnuc(9,natoms), rhonuc(natoms))
        rnuc = transpose(coord)
        call new_jtensor(jt, mol, xdens)
        call ctensor_batch(jt, rnuc, tnuc, 'spindens', rhonuc)
        call del_jtensor(jt)

        nspin = sum(wg*this%rho)
        s = 0.5d0*real(nint(nspin), DP)
        to_mhz = HARTREE_KHZ*1.d-3

        write(*,*) ""
        write(*,*) "hyperfine coupling (first order, non-relativistic)"
        write(*,"(X,A,F14.8)") "unpaired electrons on the grid: ", nspin
        write(*,"(X,A,F6.1)") "S = ", s
        if (nint(nspin) < 1 .or. abs(nspin - nint(nspin)) > 1.d-2) then
            call msg_error('hyperfine: the spin density does not integrate &
                &to a whole, positive number of unpaired electrons')
            stop 1
        end if
        write(*,"(X,A,F10.2,A)") "temperature of the spin part of the &
            &shielding: ", settings%temperature, " K"
        write(*,*) "tensors: row = component of the nuclear spin, column ="
        write(*,*) "component of the electron spin (A) or of the field (sigma)"

        allocate(vdata(npts,4), tspin(3,3,size(nuclei)))
        do n=1, size(nuclei)
            k = nuclei(n)
            sd = 0.d0
            vdata(:,1) = this%rho
            do i=1, npts
                r = this%grid%xdata(:,i) - coord(k,:)
                r2 = sum(r*r)
                r5 = r2*r2*sqrt(r2)
                do l=1, 3
                    do m=1, 3
                        sd(l,m) = sd(l,m) + wg(i)*this%rho(i)*3.d0*r(l)*r(m)/r5
                    end do
                    sd(l,l) = sd(l,l) - wg(i)*this%rho(i)*r2/r5
                    vdata(i,l+1) = this%rho(i)*(3.d0*r(l)*r(l) - r2)/r5
                end do
            end do
            fc = 8.d0*PI_C/3.d0*rhonuc(k)
            ! contact and dipolar field of the spin density at the nucleus
            tspin(:,:,n) = sd
            do l=1, 3
                tspin(l,l,n) = tspin(l,l,n) + fc
            end do

            write(*,*) ""
            write(*,"(X,A,I0,X,A2)") "hyperfine coupling of atom ", k, &
                this%symbols(k)
            write(*,"(X,A,F18.8)") "spin density at the nucleus (a.u.) = ", &
                rhonuc(k)
            if (gnuc(k) == 0.d0) then
                write(*,*) "no nuclear g factor: give Properties.nuclear_g &
                    &for the coupling in MHz"
            else
                pk = ALPHA_FS**2*G_ELECTRON*gnuc(k)/(8.d0*s*PROTON_MASS_AU)
                a = pk*sd*to_mhz
                if (nmr_default(k)) then
                    write(*,"(X,A,F12.8,A,I0,A)") "nuclear g factor = ", &
                        gnuc(k), " (", nuc_nmr_isotope(element_number( &
                        this%symbols(k))), trim(this%symbols(k))//")"
                else
                    write(*,"(X,A,F12.8)") "nuclear g factor = ", gnuc(k)
                end if
                write(*,"(X,A,F16.6)") "A Fermi contact (MHz) = ", &
                    pk*fc*to_mhz
                do l=1, 3
                    write(*,"(X,A,I1,3F16.6)") "A dipolar row ", l, a(l,:)
                end do
                do l=1, 3
                    a(l,l) = a(l,l) + pk*fc*to_mhz
                    write(*,"(X,A,I1,3F16.6)") "A total row ", l, a(l,:)
                end do
                vdata(:,2:4) = vdata(:,2:4)*pk*to_mhz
            end if

            ! spin part of the shielding
            sfac = -1.d6*G_ELECTRON**2*ALPHA_FS**2*(s + 1.d0) &
                /(24.d0*KBOLTZ_AU*settings%temperature)
            sig = sfac*sd
            do l=1, 3
                sig(l,l) = sig(l,l) + sfac*fc
            end do
            siso = (sig(1,1) + sig(2,2) + sig(3,3))/3.d0
            write(*,*) "spin part of the shielding (ppm)"
            do l=1, 3
                write(*,"(X,A,I1,3F16.4)") "sigma spin row ", l, sig(l,:)
            end do
            write(*,"(X,A,F16.4)") "sigma spin (isotropic)          = ", siso
            if (this%have_g) then
                ! sigma(nuclear moment, field) = factor * A g^T with the g
                ! tensor of gtensor_property in place of g_e
                sig = sfac/G_ELECTRON*sd
                do l=1, 3
                    sig(l,l) = sig(l,l) + sfac/G_ELECTRON*fc
                end do
                sig = matmul(sig, transpose(this%gtens))
                write(*,*) "spin part of the shielding with the g tensor (ppm)"
                do l=1, 3
                    write(*,"(X,A,I1,3F16.4)") "sigma spin (g) row ", l, sig(l,:)
                end do
                gfc = sfac/G_ELECTRON*fc*(this%gtens(1,1) + this%gtens(2,2) &
                    + this%gtens(3,3))/3.d0
                siso = (sig(1,1) + sig(2,2) + sig(3,3))/3.d0
                write(*,"(X,A,F16.4)") "sigma contact (g isotropic)     = ", gfc
                write(*,"(X,A,F16.4)") "sigma pseudocontact (g, dipolar)= ", &
                    siso - gfc
                write(*,"(X,A,F16.4)") "sigma spin with g (isotropic)   = ", siso
            end if
            if (allocated(this%have_sigiso)) then
                if (this%have_sigiso(k)) then
                    write(*,"(X,A,F16.4)") "sigma orbital (isotropic)       = ", &
                        this%sigiso(k)
                    write(*,"(X,A,F16.4)") "sigma orbital + spin            = ", &
                        this%sigiso(k) + siso
                end if
            end if

            if (elements_exists) then
                write (filename,'(a,i0,a)') "hfc_", k, ".vtu"
                call write_vtk_scalars_unstructuredgrid(trim(filename), &
                    this%grid%xdata, names, vdata, cells)
                if (gnuc(k) == 0.d0) then
                    write(*,*) 'written ', trim(filename), &
                        ' (dipolar densities in a.u., no g factor)'
                else
                    write(*,*) 'written ', trim(filename)
                end if
            end if
            write(*,*) "****************************************************"
        end do

        ! Spin-spin coupling through the electron spin. With the hyperfine
        ! Hamiltonian S.A_K.I_K + S.A_L.I_L and the electron spin in thermal
        ! equilibrium (kT far above the hyperfine and zero-field
        ! splittings), the free energy has the term
        !   -S(S+1)/(3kT) (I_L.A_L^T)(A_K.I_K)
        ! (Cherry, Rouf and Vaara, J. Chem. Theory Comput. 13, 1275 (2017),
        ! eq. 6 with eq. 8; the analogue of the Kurland-McGarvey
        ! shielding). In reduced form, with A_K = alpha^2 g_e g_K /
        ! (8 S m_p) T_K and M_K = g_K I_K / (2 m_p):
        !   K(a at L, b at K) = -alpha^4 g_e^2 (S+1)/(48 S kT)
        !                       sum_c T_L(a,c) T_K(b,c)
        if (size(nuclei) > 1) then
            kfac = -ALPHA_FS**4*G_ELECTRON**2*(s + 1.d0) &
                /(48.d0*s*KBOLTZ_AU*settings%temperature)*fac_au2si
            write(*,*) ""
            write(*,*) "spin-spin coupling through the electron spin"
            write(*,*) "-S(S+1)/(3kT) A_L A_K^T: the two hyperfine couplings &
                &and the"
            write(*,*) "thermal average of the electron spin; add it to the &
                &direct"
            write(*,*) "coupling (nucleus=K). tensors: row = component at &
                &the first"
            write(*,*) "nucleus, column = component of the second"
            write(*,"(X,A,F10.2,A)") "temperature: ", settings%temperature, &
                " K"
            do n=1, size(nuclei)
                do n2=n+1, size(nuclei)
                    k = nuclei(n)
                    k2 = nuclei(n2)
                    kten = kfac*matmul(tspin(:,:,n), transpose(tspin(:,:,n2)))
                    kiso = (kten(1,1) + kten(2,2) + kten(3,3))/3.d0
                    write(*,*) ""
                    write(*,"(X,A,I0,3A,I0,3A)") "electron-spin coupling ", &
                        k, " (", trim(this%symbols(k)), ") - ", k2, " (", &
                        trim(this%symbols(k2)), ")"
                    write(*,*) "reduced coupling tensor K in 10^19 T^2 J^-1"
                    do l=1, 3
                        write(*,"(X,A,I1,3F16.6)") "K spin row ", l, kten(l,:)
                    end do
                    write(*,"(X,A,F16.6)") "K spin (isotropic)    = ", kiso
                    write(*,"(X,A,F16.6)") "K spin, contact only  = ", &
                        kfac*(8.d0*PI_C/3.d0)**2*rhonuc(k)*rhonuc(k2)
                    if (gnuc(k) /= 0.d0 .and. gnuc(k2) /= 0.d0) then
                        jfac = gnuc(k)*gnuc(k2)*(0.5d0/PROTON_MASS_AU)**2 &
                            *HARTREE_KHZ*1.d3/fac_au2si
                        write(*,"(X,A,F16.6)") "J spin (isotropic, Hz)= ", &
                            kiso*jfac
                    end if
                end do
            end do
            write(*,*) "****************************************************"
        end if

        deallocate(wg, coord, nuclei, gnuc, nmr_default, rnuc, tnuc, rhonuc, &
            vdata, tspin)
        if (allocated(cells)) deallocate(cells)
    end subroutine

    ! Shielding constants and magnetizability by integrating the current
    ! density tensor over a molecular grid (numgrid, written by
    ! gimic-prepare --mode shielding). Needs, next to the input:
    !   gridfile.grd  the points (bohr), in the order of the grid GIMIC read
    !   grid_w.grd    their integration weights
    !   nelpts.info   per atom: atom number, number of points of its grid
    !   coord.au      the nuclei (bohr), in the order of MOL
    ! and, for the .vtu files only, the tetrahedral mesh grid.1.ele.
    ! Properties.nuclei chooses the nuclei, Properties.shielding and
    ! Properties.magnetizability switch the two parts.
    ! sigma_33 - (sigma_11 + sigma_22)/2 of the principal values of the
    ! symmetric part of the tensor, sigma_33 the one furthest from the mean
    function shielding_anisotropy(t) result(aniso)
        real(DP), dimension(3,3), intent(in) :: t
        real(DP) :: aniso

        real(DP), dimension(3,3) :: a
        real(DP), dimension(3) :: e
        real(DP) :: q, p, r, phi, p1
        real(DP), parameter :: PI_C=3.14159265358979324d0
        integer(I4) :: i, k

        a=0.5d0*(t + transpose(t))
        q=(a(1,1) + a(2,2) + a(3,3))/3.d0
        p1=a(1,2)**2 + a(1,3)**2 + a(2,3)**2
        p=sqrt(((a(1,1)-q)**2 + (a(2,2)-q)**2 + (a(3,3)-q)**2 + 2.d0*p1)/6.d0)
        if (p < tiny(1.d0)) then
            aniso=0.d0
            return
        end if
        do i=1,3
            a(i,i)=a(i,i) - q
        end do
        a=a/p
        r=0.5d0*(a(1,1)*(a(2,2)*a(3,3) - a(2,3)*a(3,2)) &
               - a(1,2)*(a(2,1)*a(3,3) - a(2,3)*a(3,1)) &
               + a(1,3)*(a(2,1)*a(3,2) - a(2,2)*a(3,1)))
        r=max(-1.d0, min(1.d0, r))
        phi=acos(r)/3.d0
        do i=1,3
            e(i)=q + 2.d0*p*cos(phi + 2.d0*PI_C*real(i-1,DP)/3.d0)
        end do
        k=1
        do i=2,3
            if (abs(e(i) - q) > abs(e(k) - q)) k=i
        end do
        aniso=1.5d0*(e(k) - q)
    end function

    subroutine get_property(this)
      use vtkplot_module
        type(jfield_t) :: this
        real(DP), dimension(:,:), pointer :: jtens
        real(DP), allocatable :: wg(:), coord(:,:), grd(:,:), grd_tmp(:,:)
        real(DP), allocatable :: intchi(:,:), pdata(:), intsigma(:,:)
        real(DP), allocatable :: scont(:,:)
        real(DP), dimension(3) :: d, bb, jvec, sigma, chi, csum
        real(DP), dimension(3) :: tmpscont, R0
        real(DP), dimension(3,3) :: sigtens
        real(DP) :: f, tmp, si_tmp, spos, sneg
        integer :: i, j, k, n, npts, natoms, dummy, ncells
        integer :: iatom, iatom_npts, l
        integer(int32), allocatable :: cells(:,:) ! for vtu file
        integer(int32), allocatable :: nelpts(:,:)
        integer, allocatable :: nuclei(:)
        logical :: elements_exists
        logical :: testflag
        real(DP), parameter :: fac_au2simag = 7.89104d-29
        character(len=70) :: filename
        character(len=12), dimension(3), parameter :: &
            sigma_names = (/ 'sigma_xx    ', 'sigma_yy    ', 'sigma_zz    ' /), &
            chi_names = (/ 'intchi_xx   ', 'intchi_yy   ', 'intchi_zz   ' /)

        ! testflag to check if int J d^3 is indeed zero
        testflag = .false.

        jtens => this%tens

        ! get atom number X and generated grid points for X
        ! needed for atom decomposition of contributions
        open(unit=15, file="nelpts.info")
        natoms = getnlines(15)
        allocate(nelpts(natoms,2))
        do i = 1, natoms
          read(15,*) nelpts(i,1:2)
        end do
        close(15)

        ! get atom coordinates in bohr
        open(unit=15, file="coord.au")
        allocate(coord(natoms,3))
        do i=1, natoms
          read(15,*) coord(i,1:3)
        end do
        close(15)

        ! get weights from numgrid files (external)
        open(unit=15, file="grid_w.grd")
        npts = getnlines(15)
        write(*,*) "npts", npts
        allocate(wg(npts),grd(npts,3))

        do i=1, npts
          read(15,*) wg(i)
          grd(i,:) = this%grid%xdata(:,i)
        end do
        close(15)

        ! the nuclei whose shieldings are computed
        if (allocated(settings%nuclei)) then
            allocate(nuclei(size(settings%nuclei)))
            nuclei = settings%nuclei
        else
            allocate(nuclei(natoms))
            nuclei = (/ (i, i=1,natoms) /)
        end if

        ! test if int J d^3 eq. zero
        if (testflag) then
          allocate(grd_tmp(npts,3))
          ! hardcode here gauge origin
          R0(1) = 100.0d0
          R0(2) = 100.0d0
          R0(3) = 100.0d0
          grd_tmp(:,1) = grd(:,1) - R0(1)
          grd_tmp(:,2) = grd(:,2) - R0(2)
          grd_tmp(:,3) = grd(:,3) - R0(3)
          grd = grd_tmp
          deallocate(grd_tmp)
        end if

        ! get cell information for printing vtu file
        inquire(FILE='grid.1.ele', EXIST=elements_exists)
        if(elements_exists) then
          open(GRIDELE, file='grid.1.ele')
          read(GRIDELE, *) ncells, dummy, dummy
          allocate(cells(4,ncells))
          do i=1,ncells
            read(GRIDELE, *) dummy, cells(1:4, i)
          end do
          close(GRIDELE)
        end if

        ! the tensor is the current induced by a nuclear magnetic moment:
        ! the integrals have another meaning
        if (settings%nucleus /= 0) then
          call nuclear_property(this, grd, wg, coord, nelpts, nuclei, &
                                elements_exists, cells)
          deallocate(wg, coord, nelpts, nuclei, grd)
          if (elements_exists) deallocate(cells)
          return
        end if

        ! assume jtens has been calculated in the same order
        ! calculate shielding tensor diagonal elements
        allocate(intsigma(npts,3),pdata(npts))
        allocate(scont(natoms,3))
        ! loop  atoms
        do n=1, size(nuclei)
          if (.not.settings%shielding) exit
          k = nuclei(n)
          ! loop grid points
          sigma = 0.0d0
          spos  = 0.0d0
          sneg  = 0.0d0
          iatom = 1
          scont = 0.0d0
          sigtens = 0.0d0
          iatom_npts = nelpts(iatom,2)
          do i=1, npts
            ! loop xyz
            do j = 1, 3
              d(j) = grd(i,j) - coord(k,j)
            end do
            f = -1.0d0/((d(1)*d(1) + d(2)*d(2) + d(3)*d(3))**1.5d0)/(137.0359998d0**2.0d0)
            ! contract with Bx
            bb(1) = -1.0d0
            bb(2) = 0.0d0
            bb(3) = 0.0d0
            jvec = matmul(reshape(jtens(:,i),(/3,3/)),bb)
            ! sigma_xx
            intsigma(i,1) =  1.0d6*f*(d(2)*jvec(3) - d(3)*jvec(2))
            sigma(1) = sigma(1) + 1.0d6*wg(i)*f*(d(2)*jvec(3) - d(3)*jvec(2))
            ! contract with By
            bb(1) = 0.0d0
            bb(2) = -1.0d0
            bb(3) = 0.0d0
            jvec = matmul(reshape(jtens(:,i),(/3,3/)),bb)
            ! sigma_yy
            intsigma(i,2) =  1.0d6*f*(d(3)*jvec(1) - d(1)*jvec(3))
            sigma(2) = sigma(2) + 1.0d6*wg(i)*f*(d(3)*jvec(1) - d(1)*jvec(3))
            ! contract with Bz
            bb(1) = 0.0d0
            bb(2) = 0.0d0
            bb(3) = -1.0d0
            jvec = matmul(reshape(jtens(:,i),(/3,3/)),bb)
            ! sigma_zz
            intsigma(i,3) = 1.0d6*f*(d(1)*jvec(2) - d(2)*jvec(1))
            sigma(3) = sigma(3) + 1.0d6*wg(i)*f*(d(1)*jvec(2) - d(2)*jvec(1))
            ! the full tensor: row = component of the nuclear moment,
            ! column = component of the field
            do j = 1, 3
              jvec = -jtens(3*j-2:3*j,i)
              sigtens(1,j) = sigtens(1,j) + 1.0d6*wg(i)*f*(d(2)*jvec(3) - d(3)*jvec(2))
              sigtens(2,j) = sigtens(2,j) + 1.0d6*wg(i)*f*(d(3)*jvec(1) - d(1)*jvec(3))
              sigtens(3,j) = sigtens(3,j) + 1.0d6*wg(i)*f*(d(1)*jvec(2) - d(2)*jvec(1))
            end do
            pdata(i) = (intsigma(i,1) + intsigma(i,2) + intsigma(i,3))
            ! collect positive and negative contributions
            if (pdata(i).ge.0.0d0) then
                spos = spos + pdata(i)*wg(i)
            else
                sneg = sneg + pdata(i)*wg(i)
            end if
            ! collect atom contributions
            if (i == iatom_npts) then
                scont(iatom,1) = (sigma(1)+sigma(2)+sigma(3))/3.0d0
                scont(iatom,2) = (spos)/3.0d0
                scont(iatom,3) = (sneg)/3.0d0
                iatom = iatom + 1
                if (iatom.le.natoms) then
                  iatom_npts = iatom_npts + nelpts(iatom,2)
                end if
            end if
            !
          end do ! loop npts
          !
          write(*,*) "atom ",k
          write(*,*) "in ppm"
          write(*,"(X,A10,2X,F14.6)") "sigma_xx ", sigma(1)
          write(*,"(X,A10,2X,F14.6)") "sigma_yy ", sigma(2)
          write(*,"(X,A10,2X,F14.6)") "sigma_zz ", sigma(3)
          tmp = (sigma(1) + sigma(2) + sigma(3))/3.0d0
          write(*,"(A30,2X,F14.6)") "shielding constant    = ", tmp
          if (.not.allocated(this%sigiso)) then
            allocate(this%sigiso(natoms), this%have_sigiso(natoms))
            this%have_sigiso = .false.
          end if
          this%sigiso(k) = tmp
          this%have_sigiso(k) = .true.
          write(*,"(A30,2X,F14.6)") "positive contribution = ", spos/3.0d0
          write(*,"(A30,2X,F14.6)") "negative contribution = ", sneg/3.0d0
          write(*,"(A30,2X,F14.6)") "sum = ", (spos + sneg)/3.0d0
          write(*,*) " "
          write(*,*) "shielding tensor (row: component of the nuclear moment,"
          write(*,*) "column: component of the field)"
          write(*,"(14X,3(A2,12X))") "Bx", "By", "Bz"
          do j = 1, 3
            write(*,"(X,A2,3F14.6)") 'xyz'(j:j)//' ', sigtens(j,:)
          end do
          write(*,"(A30,2X,F14.6)") "anisotropy            = ", &
              shielding_anisotropy(sigtens)
          write(*,*) " "
          write(*,*) "atom contributions, total, positive, negative"
          csum = 0.0d0
          tmpscont = 0.0d0
          do l=1, natoms
            if (l==1) then
              write(*,"(A5,I5,3F14.6)") "atom ", l, scont(l,1),scont(l,2),scont(l,3)
              csum(1) = csum(1) + scont(l,1)
              csum(2) = csum(2) + scont(l,2)
              csum(3) = csum(3) + scont(l,3)
            else
              tmpscont(1) = scont(l,1) - scont(l-1,1)
              tmpscont(2) = scont(l,2) - scont(l-1,2)
              tmpscont(3) = scont(l,3) - scont(l-1,3)
              write(*,"(A5,I5,3F14.6)") "atom ", l, tmpscont(1), tmpscont(2), tmpscont(3)
              csum(1) = csum(1) + tmpscont(1)
              csum(2) = csum(2) + tmpscont(2)
              csum(3) = csum(3) + tmpscont(3)
            end if
          end do
          write(*,"(A10, 3F14.6)") "sum ", csum(1), csum(2), csum(3)
          write(*,*) "****************************************************"

          ! the integrand: sigma_<N>.vtu with sigma_xx, sigma_yy and sigma_zz;
          ! their sum is pdata, three times the integrand of the constant
          if(elements_exists) then
            write (filename,'(a,i0,a)') "sigma_", k, ".vtu"
            call write_vtk_scalars_unstructuredgrid(trim(filename), this%grid%xdata, &
                sigma_names, intsigma, cells)
            write(*,*) 'written ', trim(filename)
          end if
        end do !loop atoms
        write(*,*) ""

        ! calculate diagonal elements of magnetizabilitz tensor
        ! for magnetizability no loop over coords is needed
        if (settings%magnetizability) then
        allocate(intchi(npts,3))
        chi = 0.0d0
        spos = 0.0d0
        sneg = 0.0d0
        iatom = 1
        scont = 0.0d0
        iatom_npts = nelpts(iatom,2)
        do i=1, npts
          ! loop xyz
          ! contract with Bx
          bb(1) = -1.0d0
          bb(2) = 0.0d0
          bb(3) = 0.0d0
          jvec = matmul(reshape(jtens(:,i),(/3,3/)),bb)
          ! chi_xx
          intchi(i,1) = 0.5d0*(grd(i,2)*jvec(3) - grd(i,3)*jvec(2))
          chi(1) = chi(1) + wg(i)*0.5d0*(grd(i,2)*jvec(3) - grd(i,3)*jvec(2))
          ! contract with By
          bb(1) = 0.0d0
          bb(2) = -1.0d0
          bb(3) = 0.0d0
          jvec = matmul(reshape(jtens(:,i),(/3,3/)),bb)
          ! chi_yy
          intchi(i,2) = 0.5d0*(grd(i,3)*jvec(1) - grd(i,1)*jvec(3))
          chi(2) = chi(2) + wg(i)*0.5d0*(grd(i,3)*jvec(1) - grd(i,1)*jvec(3))
          ! contract with Bz
          bb(1) = 0.0d0
          bb(2) = 0.0d0
          bb(3) = -1.0d0
          jvec = matmul(reshape(jtens(:,i),(/3,3/)),bb)
          ! chi_zz
          intchi(i,3) = 0.5d0*(grd(i,1)*jvec(2) - grd(i,2)*jvec(1))
          chi(3) = chi(3) + wg(i)*0.5d0*(grd(i,1)*jvec(2) - grd(i,2)*jvec(1))
          ! calculate sum of integrands
          pdata(i) = (intchi(i,1) + intchi(i,2) + intchi(i,3))
          ! collect positive and negative contributions
          if (pdata(i).ge.0.0d0) then
              spos = spos + pdata(i)*wg(i)
          else
              sneg = sneg + pdata(i)*wg(i)
          end if
          ! collect atom contributions
          if (i == iatom_npts) then
              scont(iatom,1) = (chi(1)+chi(2)+chi(3))/3.0d0
              scont(iatom,2) = (spos)/3.0d0
              scont(iatom,3) = (sneg)/3.0d0
              iatom = iatom + 1
              if (iatom.le.natoms) then
                iatom_npts = iatom_npts + nelpts(iatom,2)
              end if
          end if
          !
        end do !npts
        !
        write(*,*) ""
        write(*,"(X,A7,2X,F14.8)") "chi_xx ", chi(1)
        write(*,"(X,A7,2X,F14.8)") "chi_yy ", chi(2)
        write(*,"(X,A7,2X,F14.8)") "chi_zz ", chi(3)
        tmp = (chi(1) + chi(2) + chi(3))/3.0d0
        write(*,*) "in au"
        write(*,"(X,A30,2X,F14.6)") "isotropic magnetizability chi = ", tmp
        write(*,"(X,A30,2X,F14.6)") "positive contribution         = ", spos/3.0d0
        write(*,"(X,A30,2X,F14.6)") "negative contribution         = ", sneg/3.0d0
        write(*,"(X,A30,2X,F14.6)") "sum ", (spos + sneg)/3.0d0
        write(*,*) ""
        si_tmp = tmp*fac_au2simag
        write(*,*) "in SI units J/T^2 "
        write(*,*) "conversion factor: 7.89104*10^-29 J/T^2 "
        write(*,*) ""
        write(*,"(A30,2X,E14.6)") "isotropic magnetizability = ", si_tmp
        write(*,"(A30,2X,E14.6)") "positive contribution     = ", (spos/3.0d0)*fac_au2simag
        write(*,"(A30,2X,E14.6)") "negative contribution     = ", (sneg/3.0d0)*fac_au2simag
        write(*,"(A30,2X,E14.6)") "sum ", ((spos + sneg)/3.0d0)*fac_au2simag
        write(*,*) "****************************************************"
        write(*,*) ""
        write(*,*) "atom contributions, total, positive, negative"
        csum = 0.0d0
        tmpscont = 0.0d0
        do l=1, natoms
          if (l==1) then
            write(*,"(A5,I5,3F14.6)") "atom ", l, scont(l,1),scont(l,2),scont(l,3)
            csum(1) = csum(1) + scont(l,1)
            csum(2) = csum(2) + scont(l,2)
            csum(3) = csum(3) + scont(l,3)
          else
            tmpscont(1) = scont(l,1) - scont(l-1,1)
            tmpscont(2) = scont(l,2) - scont(l-1,2)
            tmpscont(3) = scont(l,3) - scont(l-1,3)
            write(*,"(A5,I5,3F14.6)") "atom ", l, tmpscont(1), tmpscont(2), tmpscont(3)
            csum(1) = csum(1) + tmpscont(1)
            csum(2) = csum(2) + tmpscont(2)
            csum(3) = csum(3) + tmpscont(3)
          end if
        end do
        write(*,"(A10, 3F14.6)") "sum ", csum(1), csum(2), csum(3)
        write(*,*) "****************************************************"

        ! the integrand: intchi.vtu with intchi_xx, intchi_yy and intchi_zz
        if(elements_exists) then
          call write_vtk_scalars_unstructuredgrid("intchi.vtu", this%grid%xdata, &
              chi_names, intchi, cells)
          write(*,*) 'written intchi.vtu'
        end if
        deallocate(intchi)
        end if ! magnetizability

        if (settings%anapole) then
          call anapole_property(this, grd, wg, coord, nelpts, &
                                elements_exists, cells)
        end if

        if (settings%rotational_g .or. settings%spin_rotation) then
          call rotational_property(this, grd, wg, coord, nelpts, nuclei, &
                                   elements_exists, cells)
        end if

        ! clean up
        deallocate(wg, coord, nelpts, nuclei, grd)
        deallocate(pdata, intsigma, scont)
        if(elements_exists) then
          deallocate(cells)
        end if

    end subroutine

    ! The anapole magnetizability a, the anapole (toroidal) moment induced
    ! by a uniform magnetic field: a_ind = a B, with
    !
    !    a(alpha,beta) = 1/6 int [ r x (r x J^B_beta(r)) ]_alpha d^3r
    !
    ! r is taken from the origin Properties.anapole_origin (default: the
    ! centre of the nuclei). The same tensor gives the magnetic moment
    ! induced by a field with a curl. See doc/anapole.rst.
    !
    ! The sign convention of the current is that of the magnetizability
    ! above (the tensor is contracted with -B).
    !
    ! The isotropic value, tr(a)/3, does not depend on the origin when the
    ! current is conserved, and is zero for achiral molecules. It is
    ! evaluated a second time with the origin moved by (1,1,1) bohr; the
    ! difference measures how well the current is conserved on this grid
    ! and in this basis set.
    subroutine anapole_property(this, grd, wg, coord, nelpts, &
            elements_exists, cells)
        use vtkplot_module
        type(jfield_t) :: this
        real(DP), dimension(:,:), intent(in) :: grd, coord
        real(DP), dimension(:), intent(in) :: wg
        integer(int32), dimension(:,:), intent(in) :: nelpts
        logical, intent(in) :: elements_exists
        integer(int32), allocatable, intent(in) :: cells(:,:)

        real(DP), dimension(:,:), pointer :: jtens
        real(DP), allocatable :: dens(:,:), iso(:), acont(:,:), vdata(:,:)
        character(len=12), dimension(4), parameter :: anapole_names = &
            (/ 'anapole     ', 'anapole_xx  ', 'anapole_yy  ', 'anapole_zz  ' /)
        real(DP), dimension(3,3) :: a, ashift, t
        real(DP), dimension(3) :: r0, r, jv, v
        real(DP) :: aiso, aiso_shift, apos, aneg, x
        integer :: i, b, npts, natoms, iatom, last
        ! e^2 a0^3 / m_e in J T^-2 m
        real(DP), parameter :: fac_au2si = 7.89104d-29*5.29177210903d-11
        real(DP), dimension(3), parameter :: shift = (/1.d0, 1.d0, 1.d0/)

        jtens => this%tens
        npts = size(wg)
        natoms = size(coord, 1)

        if (settings%anapole_origin_set) then
          r0 = settings%anapole_origin
        else
          r0 = sum(coord, 1)/dble(natoms)
        end if

        allocate(dens(npts,3), iso(npts), acont(natoms,3))
        a = 0.d0
        ashift = 0.d0
        apos = 0.d0
        aneg = 0.d0
        acont = 0.d0
        iatom = 1
        last = nelpts(1,2)
        do i=1, npts
          do while (i > last .and. iatom < natoms)
            iatom = iatom + 1
            last = last + nelpts(iatom,2)
          end do
          t = reshape(jtens(:,i), (/3,3/))
          do b=1, 3
            jv = -t(:,b)
            r = grd(i,:) - r0
            v = cross3(r, cross3(r, jv))/6.d0
            a(:,b) = a(:,b) + wg(i)*v
            dens(i,b) = v(b)
            r = r - shift
            ashift(:,b) = ashift(:,b) + wg(i)*cross3(r, cross3(r, jv))/6.d0
          end do
          iso(i) = (dens(i,1) + dens(i,2) + dens(i,3))/3.d0
          x = wg(i)*iso(i)
          acont(iatom,1) = acont(iatom,1) + x
          if (x >= 0.d0) then
            apos = apos + x
            acont(iatom,2) = acont(iatom,2) + x
          else
            aneg = aneg + x
            acont(iatom,3) = acont(iatom,3) + x
          end if
        end do
        aiso = (a(1,1) + a(2,2) + a(3,3))/3.d0
        aiso_shift = (ashift(1,1) + ashift(2,2) + ashift(3,3))/3.d0

        write(*,*) ""
        write(*,*) "anapole magnetizability in au"
        write(*,"(X,A,3F14.8)") "origin (bohr): ", r0
        write(*,*) "tensor a(alpha,beta): row = component of the anapole,"
        write(*,*) "column = direction of the magnetic field"
        do i=1, 3
          write(*,"(X,A9,I1,3ES18.8)") "a row ", i, a(i,:)
        end do
        write(*,*) ""
        write(*,"(X,A38,2X,ES16.8)") "isotropic anapole magnetizability = ", aiso
        write(*,"(X,A38,2X,ES16.8)") "positive contribution             = ", apos
        write(*,"(X,A38,2X,ES16.8)") "negative contribution             = ", aneg
        write(*,"(X,A38,2X,ES16.8)") "origin moved by (1,1,1) bohr      = ", aiso_shift
        write(*,"(X,A38,2X,ES16.8)") "change with the origin            = ", &
            aiso_shift - aiso
        write(*,*) ""
        write(*,*) "in SI units J T^-2 m"
        write(*,*) "conversion factor: 4.17576*10^-39 J T^-2 m "
        write(*,"(X,A38,2X,E16.8)") "isotropic anapole magnetizability = ", &
            aiso*fac_au2si
        write(*,*) ""
        write(*,*) "anapole atom contributions, total, positive, negative"
        do i=1, natoms
          write(*,"(A5,I5,3ES16.6)") "atom ", i, acont(i,:)
        end do
        write(*,"(A10,3ES16.6)") "sum ", sum(acont(:,1)), sum(acont(:,2)), &
            sum(acont(:,3))
        write(*,*) "****************************************************"

        ! the integrand: anapole.vtu with the isotropic density and the
        ! densities of the diagonal elements
        if (elements_exists) then
          allocate(vdata(npts,4))
          vdata(:,1) = iso
          vdata(:,2:4) = dens
          call write_vtk_scalars_unstructuredgrid("anapole.vtu", &
              this%grid%xdata, anapole_names, vdata, cells)
          deallocate(vdata)
          write(*,*) 'written anapole.vtu'
        end if
        deallocate(dens, iso, acont)
    contains
        pure function cross3(p, q) result(c)
            real(DP), dimension(3), intent(in) :: p, q
            real(DP), dimension(3) :: c
            c(1) = p(2)*q(3) - p(3)*q(2)
            c(2) = p(3)*q(1) - p(1)*q(3)
            c(3) = p(1)*q(2) - p(2)*q(1)
        end function
    end subroutine
    ! The spin part of the spin-spin coupling with nucleus K (nucleus=K),
    ! from the spin densities that the moment of K induces in the
    ! closed-shell molecule (file settings%xdens_nuc_spin, written by
    ! pyscf2gimic --coupling). Each is n(r) = rho_alpha - rho_beta, the
    ! response to an operator O s_z of K per unit of alpha^2 (g_e/2) m_K:
    ! the contact operator (8 pi/3) delta(r_K) (response 1, n^FC) and, if
    ! the file has seven responses, the spin-dipole operators
    ! T_ab = (3 r_a r_b - r^2 delta_ab)/r^5, r from K (responses 2 to 7:
    ! xx, xy, xz, yy, yz, zz; n^T_ab). For the moment component b of K the
    ! spin density polarised along c is n_cb = n^FC delta_cb + n^T_cb. The
    ! same operators of another nucleus L act on it as they act on the
    ! spin density of a radical in hyperfine_property:
    !
    !   K_LK(a,b) = alpha^4 (g_e/2)^2 [ 8 pi/3 n_ab(R_L)
    !               + sum_c int T_ac(r - R_L) n_cb(r) d^3r ]
    !
    ! which are the four terms of Ramsey's theory:
    !   FC-FC  8 pi/3 n^FC(R_L) delta_ab     isotropic, a point value
    !   SD-FC  int T_ab(r_L) n^FC            no trace
    !   FC-SD  8 pi/3 n^T_ab(R_L)            no trace
    !   SD-SD  sum_c int T_ac(r_L) n^T_cb
    ! Called after get_property, which leaves the orbital tensors in
    ! this%korb.
    subroutine nuclear_spin_property(this, mol, xdens)
        use vtkplot_module
        type(jfield_t) :: this
        type(molecule_t), target :: mol
        type(dens_t) :: xdens

        real(DP), parameter :: G_ELECTRON = 2.00231930436256d0
        real(DP), parameter :: PI_C = 3.14159265358979324d0
        ! reduced coupling: au in 10^19 T^2 J^-1
        real(DP), parameter :: fac_au2si = 1.26726063d9
        ! allowed difference between the density matrices of the two files
        real(DP), parameter :: DENS_TOL = 1.d-5
        ! the response that holds n^T_ab
        integer, dimension(3,3), parameter :: comp = &
            reshape((/ 2, 3, 4, 3, 5, 6, 4, 6, 7 /), (/3,3/))
        character(len=12), dimension(1), parameter :: spin_names = &
            (/ 'spin_fc     ' /)
        character(len=12), dimension(8), parameter :: int_names = &
            (/ 'spin_fc     ', 'sdfc_xx     ', 'sdfc_yy     ', &
               'sdfc_zz     ', 'sd          ', 'sd_xx       ', &
               'sd_yy       ', 'sd_zz       ' /)
        real(DP), allocatable :: wg(:), coord(:,:), rnuc(:,:), tnuc(:,:), &
            rhonuc(:,:), gnuc(:), rho(:,:), vdata(:,:), tblk(:,:)
        integer(int32), allocatable :: cells(:,:)
        integer, allocatable :: nuclei(:)
        real(DP), dimension(3,3) :: sdfc, fcsd, sdsd, ktot, t
        real(DP), dimension(3) :: r
        real(DP) :: fac, kfc, ksd, r2, r5, jfac, diff, gk, gl, korb_iso, x
        integer :: i, i0, nn, k, l, n, a, b, c, npts, natoms, ncells, dummy, z
        integer :: ir, nv
        integer(I4) :: nresp
        logical :: have_file, elements_exists, full, have_orb
        type(dens_t) :: sdens
        type(jtensor_t) :: jt
        character(len=70) :: filename

        inquire(file=trim(settings%xdens_nuc_spin), exist=have_file)
        if (.not.have_file) return

        k = settings%nucleus
        natoms = get_natoms(mol)
        npts = size(this%tens, 2)

        allocate(coord(natoms,3), wg(npts))
        open(unit=15, file="coord.au")
        do i=1, natoms
            read(15,*) coord(i,1:3)
        end do
        close(15)
        open(unit=15, file="grid_w.grd")
        do i=1, npts
            read(15,*) wg(i)
        end do
        close(15)

        if (allocated(settings%nuclei)) then
            allocate(nuclei(size(settings%nuclei)))
            nuclei = settings%nuclei
        else
            allocate(nuclei(natoms))
            nuclei = (/ (i, i=1,natoms) /)
        end if

        inquire(FILE='grid.1.ele', EXIST=elements_exists)
        if (elements_exists) then
            open(GRIDELE, file='grid.1.ele')
            read(GRIDELE, *) ncells, dummy, dummy
            allocate(cells(4,ncells))
            do i=1, ncells
                read(GRIDELE, *) dummy, cells(1:4,i)
            end do
            close(GRIDELE)
        end if

        allocate(gnuc(natoms))
        gnuc = 0.d0
        do l=1, natoms
            z = element_number(this%symbols(l))
            if (z == 0) z = nint(this%zcharge(l))
            if (z >= 1 .and. z <= NUCDATA_MAX) gnuc(l) = nuc_g(z)
        end do
        if (allocated(settings%nuclear_g)) then
            where (settings%nuclear_g /= 0.d0) gnuc = settings%nuclear_g
        end if
        gk = gnuc(k)

        ! the induced spin densities at the nuclei and on the grid. Each is
        ! put in place of the electron density of a density object of its
        ! own: the density that comes with the tensor of a closed-shell
        ! molecule is then the spin density
        allocate(rnuc(3,natoms), tnuc(9,natoms))
        rnuc = transpose(coord)
        call new_dens(sdens, mol)
        ir = 1
        nresp = 1
        do while (ir <= nresp)
            call read_dens(sdens, settings%xdens_nuc_spin, settings%nucleus, &
                ir, nresp)
            if (ir == 1) then
                if (nresp /= 1 .and. nresp /= 7) then
                    write(str_g, '(a,i0,a)') 'nuclear_spin_property(): ', &
                        nresp, ' responses per nucleus; 1 or 7 expected'
                    call msg_error(str_g)
                    stop 1
                end if
                diff = maxval(abs(sdens%da(:,:,0) - xdens%da(:,:,0)))
                if (diff > DENS_TOL) then
                    call msg_error('nuclear_spin_property(): ' // &
                        trim(settings%xdens_nuc_spin) // ' and the densities &
                        &of the current are not of the same calculation')
                    write(str_g, '(a,es9.2)') 'their density matrices differ &
                        &by up to', diff
                    call msg_out(str_g)
                    stop 1
                end if
                allocate(rhonuc(natoms,nresp), rho(npts,nresp))
            end if
            sdens%da(:,:,0) = sdens%da(:,:,1)
            sdens%da(:,:,1:3) = 0.d0

            call new_jtensor(jt, mol, sdens)
            call ctensor_batch(jt, rnuc, tnuc, 'total', rhonuc(:,ir))
            call del_jtensor(jt)

            !$omp parallel default(none) private(jt,tblk,i0,nn) &
            !$omp shared(this,mol,sdens,rho,npts,ir)
            call new_jtensor(jt, mol, sdens)
            allocate(tblk(9,JT_BLOCK))
            !$omp do schedule(static)
            do i0=1, npts, JT_BLOCK
                nn = min(JT_BLOCK, npts-i0+1)
                call ctensor_batch(jt, this%grid%xdata(:,i0:i0+nn-1), &
                    tblk(:,1:nn), 'total', rho(i0:i0+nn-1,ir))
            end do
            !$omp end do
            deallocate(tblk)
            call del_jtensor(jt)
            !$omp end parallel
            ir = ir + 1
        end do
        call del_dens(sdens)
        full = (nresp == 7)

        ! one factor g_e/2 for the moment of K, one for that of L
        fac = ALPHA_FS**4*(0.5d0*G_ELECTRON)**2*fac_au2si

        write(*,*) ""
        write(*,"(X,A,I0,3A)") "Spin density induced by the magnetic moment &
            &of nucleus ", k, " (", trim(this%symbols(k)), ")"
        write(*,"(X,2A)") "from ", trim(settings%xdens_nuc_spin)
        write(*,*) "tensors: row = component at the other nucleus, column ="
        write(*,*) "component of the moment; K in 10^19 T^2 J^-1"
        if (full) then
            write(*,*) "Fermi-contact and spin-dipole responses: all four &
                &spin terms."
        else
            write(*,*) "The spin-dipole response is not in the file: the &
                &FC-SD and SD-SD"
            write(*,*) "terms are missing from the totals below."
        end if

        ! the picture: the spin density of the contact response per unit
        ! of alpha^2 m_K
        if (elements_exists) then
            allocate(vdata(npts,1))
            vdata(:,1) = 0.5d0*G_ELECTRON*rho(:,1)
            write(filename, '(a,i0,a)') "sscspin_", k, ".vtu"
            call write_vtk_scalars_unstructuredgrid(trim(filename), &
                this%grid%xdata, spin_names, vdata, cells)
            write(*,*) 'written ', trim(filename)
            deallocate(vdata)
        end if

        nv = 4
        if (full) nv = 8
        allocate(vdata(npts,nv))
        do n=1, size(nuclei)
            l = nuclei(n)
            if (l == k) cycle
            gl = gnuc(l)
            sdfc = 0.d0
            sdsd = 0.d0
            fcsd = 0.d0
            vdata(:,1) = 0.5d0*G_ELECTRON*rho(:,1)
            do i=1, npts
                r = this%grid%xdata(:,i) - coord(l,:)
                r2 = sum(r*r)
                r5 = r2*r2*sqrt(r2)
                ! the dipole operator of L at this point
                do a=1, 3
                    do b=1, 3
                        t(a,b) = 3.d0*r(a)*r(b)/r5
                    end do
                    t(a,a) = t(a,a) - r2/r5
                end do
                sdfc = sdfc + wg(i)*rho(i,1)*t
                do a=1, 3
                    vdata(i,a+1) = fac*rho(i,1)*t(a,a)
                end do
                if (full) then
                    do b=1, 3
                        do a=1, 3
                            x = 0.d0
                            do c=1, 3
                                x = x + t(a,c)*rho(i,comp(c,b))
                            end do
                            sdsd(a,b) = sdsd(a,b) + wg(i)*x
                            if (a == b) vdata(i,5+a) = fac*x
                        end do
                    end do
                    vdata(i,5) = (vdata(i,6) + vdata(i,7) + vdata(i,8))/3.d0
                end if
            end do
            sdfc = fac*sdfc
            sdsd = fac*sdsd
            kfc = fac*8.d0*PI_C/3.d0*rhonuc(l,1)
            if (full) then
                do b=1, 3
                    do a=1, 3
                        fcsd(a,b) = fac*8.d0*PI_C/3.d0*rhonuc(l,comp(a,b))
                    end do
                end do
            end if
            ksd = (sdsd(1,1) + sdsd(2,2) + sdsd(3,3))/3.d0
            jfac = gk*gl*(0.5d0/PROTON_MASS_AU)**2*HARTREE_KHZ*1.d3/fac_au2si

            write(*,*) ""
            write(*,"(X,A,I0,3A,I0,3A)") "spin-spin coupling ", l, " (", &
                trim(this%symbols(l)), ") - ", k, " (", &
                trim(this%symbols(k)), "), spin part"
            write(*,"(X,A,ES20.10)") "induced spin density at the nucleus &
                &(a.u.) = ", rhonuc(l,1)
            write(*,"(X,A30,F16.6)") "K Fermi contact (FC-FC) = ", kfc
            write(*,*) "K spin dipole - Fermi contact (SD-FC), traceless"
            do a=1, 3
                write(*,"(X,A10,I1,3F16.6)") "SD-FC row ", a, sdfc(a,:)
            end do
            write(*,"(X,A30,F16.6)") "trace of SD-FC        = ", &
                sdfc(1,1) + sdfc(2,2) + sdfc(3,3)
            if (full) then
                write(*,*) "K Fermi contact - spin dipole (FC-SD), traceless"
                do a=1, 3
                    write(*,"(X,A10,I1,3F16.6)") "FC-SD row ", a, fcsd(a,:)
                end do
                write(*,"(X,A30,F16.6)") "trace of FC-SD        = ", &
                    fcsd(1,1) + fcsd(2,2) + fcsd(3,3)
                write(*,*) "K spin dipole (SD-SD)"
                do a=1, 3
                    write(*,"(X,A10,I1,3F16.6)") "SD-SD row ", a, sdsd(a,:)
                end do
            end if

            have_orb = .false.
            if (allocated(this%have_korb)) have_orb = this%have_korb(l)
            korb_iso = 0.d0
            if (have_orb) then
                ktot = this%korb(:,:,l) + sdfc + fcsd + sdsd
                do a=1, 3
                    ktot(a,a) = ktot(a,a) + kfc
                end do
                korb_iso = (this%korb(1,1,l) + this%korb(2,2,l) + &
                    this%korb(3,3,l))/3.d0
                if (full) then
                    write(*,*) "K total: orbital + FC-FC + SD-FC + FC-SD + &
                        &SD-SD"
                else
                    write(*,*) "K orbital + FC-FC + SD-FC"
                end if
                do a=1, 3
                    write(*,"(X,A10,I1,3F16.6)") "total row ", a, ktot(a,:)
                end do
                write(*,"(X,A30,F16.6)") "K orbital, isotropic  = ", korb_iso
                write(*,"(X,A30,F16.6)") "K contact, isotropic  = ", kfc
                if (full) write(*,"(X,A30,F16.6)") &
                    "K spin dipole, isotr. = ", ksd
                write(*,"(X,A30,F16.6)") "K sum, isotropic      = ", &
                    (ktot(1,1) + ktot(2,2) + ktot(3,3))/3.d0
            end if
            if (gk /= 0.d0 .and. gl /= 0.d0) then
                write(*,"(X,A30,F16.6)") "J Fermi contact (Hz)  = ", kfc*jfac
                if (full) write(*,"(X,A30,F16.6)") &
                    "J spin dipole (Hz)    = ", ksd*jfac
                if (have_orb) then
                    write(*,"(X,A30,F16.6)") "J orbital (Hz)        = ", &
                        korb_iso*jfac
                    x = (ktot(1,1) + ktot(2,2) + ktot(3,3))/3.d0*jfac
                    if (full) then
                        write(*,"(X,A30,F16.6,A,F10.6,A,F10.6)") &
                            "J total (Hz)          = ", x, &
                            "   nuclear g factors:", gl, ",", gk
                    else
                        write(*,"(X,A30,F16.6,A,F10.6,A,F10.6)") &
                            "J orbital + contact (Hz) = ", x, &
                            "   nuclear g factors:", gl, ",", gk
                    end if
                end if
            else
                write(*,*) "no nuclear g factor for one of the nuclei &
                    &(Properties.nuclear_g sets one): J not printed"
            end if

            ! the integrands of the diagonal of SD-FC and of SD-SD, with
            ! the mean of the latter, 10^19 T^2 J^-1 bohr^-3
            if (elements_exists) then
                write(filename, '(a,i0,a,i0,a)') "sscspin_", l, "_", k, ".vtu"
                call write_vtk_scalars_unstructuredgrid(trim(filename), &
                    this%grid%xdata, int_names(1:nv), vdata, cells)
                write(*,*) 'written ', trim(filename)
            end if
            write(*,*) "****************************************************"
        end do

        deallocate(wg, coord, nuclei, gnuc, rnuc, tnuc, rhonuc, rho, vdata)
        if (allocated(cells)) deallocate(cells)
    end subroutine

    ! Properties of the current induced by the magnetic moment of nucleus
    ! K (nucleus=K): T(:,b) is the current per unit of alpha^2 m_Kb, in the
    ! sign convention of GIMIC's tensor (minus the electronic current).
    !
    ! - The magnetic field that this current makes at another nucleus L
    !   couples the two moments: E = m_L K_LK m_K with the reduced indirect
    !   spin-spin coupling tensor
    !       K_LK(a,b) = alpha^4 int [r_L x T(:,b)]_a / r_L^3 d^3r,
    !   r_L = r - R_L. It holds the orbital part of the coupling, the
    !   diamagnetic and paramagnetic spin-orbit terms (DSO + PSO); the
    !   Fermi-contact and spin-dipole terms are spin densities, not
    !   currents, and are not included. J = h gamma_K gamma_L K / (4 pi^2).
    ! - The magnetic moment of this current, mu = 1/2 int r x J, is minus
    !   m_K times the shielding tensor of K for a common gauge origin at
    !   the coordinate origin (reciprocity):
    !       sigma_K(a,b) = alpha^2 / 2 int [r x T(:,a)]_b d^3r
    !   with a the component of the moment and b that of the field.
    subroutine nuclear_property(this, grd, wg, coord, nelpts, nuclei, &
            elements_exists, cells)
        use vtkplot_module
        type(jfield_t) :: this
        real(DP), dimension(:,:), intent(in) :: grd, coord
        real(DP), dimension(:), intent(in) :: wg
        integer(int32), dimension(:,:), intent(in) :: nelpts
        integer, dimension(:), intent(in) :: nuclei
        logical, intent(in) :: elements_exists
        integer(int32), allocatable, intent(in) :: cells(:,:)

        real(DP), dimension(:,:), pointer :: jtens
        real(DP), allocatable :: vdata(:,:), acont(:,:), gnuc(:)
        integer, allocatable :: owner(:)
        character(len=12), dimension(4), parameter :: ssc_names = &
            (/ 'ssc         ', 'ssc_xx      ', 'ssc_yy      ', 'ssc_zz      ' /)
        real(DP), dimension(3,3) :: t, s, sig
        real(DP), dimension(3) :: r, c
        real(DP) :: r3, x, kiso, kpos, kneg, gk, gl, jfac
        integer :: i, k, l, n, a, b, z, npts, natoms, iatom, last
        character(len=70) :: filename
        ! reduced coupling: au (E_h / (e hbar / m_e)^2) in 10^19 T^2 J^-1
        real(DP), parameter :: fac_au2si = 1.26726063d9
        real(DP), parameter :: af2 = ALPHA_FS**2

        jtens => this%tens
        npts = size(wg)
        natoms = size(coord, 1)
        k = settings%nucleus
        if (size(this%symbols) /= natoms) then
            call msg_error('nuclear_property(): coord.au and MOL differ')
            stop 1
        end if

        ! nuclear g factors of the usual NMR isotopes, or Properties.nuclear_g
        allocate(gnuc(natoms))
        gnuc = 0.d0
        do l=1, natoms
            z = element_number(this%symbols(l))
            if (z == 0) z = nint(this%zcharge(l))
            if (z >= 1 .and. z <= NUCDATA_MAX) gnuc(l) = nuc_g(z)
        end do
        if (allocated(settings%nuclear_g)) then
            where (settings%nuclear_g /= 0.d0) gnuc = settings%nuclear_g
        end if
        gk = gnuc(k)

        ! the atom whose grid a point belongs to
        allocate(owner(npts))
        iatom = 1
        last = nelpts(1,2)
        do i=1, npts
            do while (i > last .and. iatom < natoms)
                iatom = iatom + 1
                last = last + nelpts(iatom,2)
            end do
            owner(i) = iatom
        end do

        write(*,*) ""
        write(*,"(X,A,I0,3A)") "Current induced by the magnetic moment of &
            &nucleus ", k, " (", trim(this%symbols(k)), ")"
        write(*,*) "tensors: row = component at the other nucleus (of the"
        write(*,*) "field for the shielding), column = component of the moment"

        ! shielding of nucleus K by reciprocity. Not with a four-component
        ! current: the field would enter with kinetic balance and a common
        ! gauge origin, which is not what the shielding runs use.
        if (.not.settings%four_c) then
            sig = 0.d0
            do i=1, npts
                t = reshape(jtens(:,i), (/3,3/))
                r = grd(i,:)
                do a=1, 3
                    c = cross3(r, t(:,a))
                    sig(:,a) = sig(:,a) + wg(i)*c
                end do
            end do
            sig = 0.5d0*af2*1.d6*sig
            write(*,*) ""
            write(*,"(X,A,I0,A)") "shielding of nucleus ", k, " (ppm), common &
                &gauge origin at the coordinate origin"
            do a=1, 3
                write(*,"(X,A10,I1,3F16.6)") "sigma row ", a, sig(a,:)
            end do
            write(*,"(X,A36,F16.6)") "shielding constant (reciprocity) = ", &
                (sig(1,1) + sig(2,2) + sig(3,3))/3.d0
            write(*,*) "****************************************************"

        end if

        ! coupling with the other nuclei
        allocate(vdata(npts,4), acont(natoms,3))
        do n=1, size(nuclei)
            l = nuclei(n)
            if (l == k) cycle
            gl = gnuc(l)
            s = 0.d0
            kpos = 0.d0
            kneg = 0.d0
            acont = 0.d0
            do i=1, npts
                t = reshape(jtens(:,i), (/3,3/))
                r = grd(i,:) - coord(l,:)
                r3 = sqrt(sum(r**2))**3
                do b=1, 3
                    c = cross3(r, t(:,b))/r3
                    s(:,b) = s(:,b) + wg(i)*c
                    vdata(i,b+1) = c(b)
                end do
                vdata(i,1) = (vdata(i,2) + vdata(i,3) + vdata(i,4))/3.d0
                x = wg(i)*vdata(i,1)
                acont(owner(i),1) = acont(owner(i),1) + x
                if (x >= 0.d0) then
                    kpos = kpos + x
                    acont(owner(i),2) = acont(owner(i),2) + x
                else
                    kneg = kneg + x
                    acont(owner(i),3) = acont(owner(i),3) + x
                end if
            end do
            ! reduced coupling in 10^19 T^2 J^-1
            x = af2**2*fac_au2si
            s = s*x
            vdata = vdata*x
            acont = acont*x
            kpos = kpos*x
            kneg = kneg*x
            kiso = (s(1,1) + s(2,2) + s(3,3))/3.d0
            if (.not.allocated(this%korb)) then
                allocate(this%korb(3,3,natoms), this%have_korb(natoms))
                this%have_korb = .false.
            end if
            this%korb(:,:,l) = s
            this%have_korb(l) = .true.
            ! J (Hz) = g_K g_L mu_N^2 E_h/h K(au)
            jfac = gk*gl*(0.5d0/PROTON_MASS_AU)**2*HARTREE_KHZ*1.d3/fac_au2si

            write(*,*) ""
            if (settings%four_c) then
                write(*,"(X,A,I0,3A,I0,3A)") "spin-spin coupling ", l, " (", &
                    trim(this%symbols(l)), ") - ", k, " (", &
                    trim(this%symbols(k)), "), four-component (all terms)"
            else
                write(*,"(X,A,I0,3A,I0,3A)") "spin-spin coupling ", l, &
                    " (", trim(this%symbols(l)), ") - ", k, " (", &
                    trim(this%symbols(k)), "), orbital part (DSO + PSO)"
            end if
            write(*,*) "reduced coupling tensor K in 10^19 T^2 J^-1"
            do a=1, 3
                write(*,"(X,A6,I1,3F16.6)") "K row ", a, s(a,:)
            end do
            write(*,"(X,A30,F16.6)") "isotropic K           = ", kiso
            write(*,"(X,A30,F16.6)") "positive contribution = ", kpos
            write(*,"(X,A30,F16.6)") "negative contribution = ", kneg
            if (gk /= 0.d0 .and. gl /= 0.d0) then
                write(*,"(X,A30,F16.6,A,F10.6,A,F10.6)") &
                    "isotropic J (Hz)      = ", kiso*jfac, &
                    "   nuclear g factors:", gl, ",", gk
            else
                write(*,*) "no nuclear g factor for one of the nuclei &
                    &(Properties.nuclear_g sets one): J not printed"
            end if
            write(*,*) "K atom contributions, total, positive, negative"
            do i=1, natoms
                write(*,"(A5,I5,3F16.6)") "atom ", i, acont(i,:)
            end do
            write(*,"(A10,3F16.6)") "sum ", sum(acont(:,1)), &
                sum(acont(:,2)), sum(acont(:,3))
            write(*,*) "****************************************************"

            ! the integrand: the isotropic coupling density and those of
            ! the diagonal elements, in 10^19 T^2 J^-1 bohr^-3
            if (elements_exists) then
                write(filename, '(a,i0,a,i0,a)') "ssc_", l, "_", k, ".vtu"
                call write_vtk_scalars_unstructuredgrid(trim(filename), &
                    this%grid%xdata, ssc_names, vdata, cells)
                write(*,*) 'written ', trim(filename)
            end if
        end do
        deallocate(vdata, acont, gnuc, owner)
    contains
        pure function cross3(p, q) result(c)
            real(DP), dimension(3), intent(in) :: p, q
            real(DP), dimension(3) :: c
            c(1) = p(2)*q(3) - p(3)*q(2)
            c(2) = p(3)*q(1) - p(1)*q(3)
            c(3) = p(1)*q(2) - p(2)*q(1)
        end function
    end subroutine

    ! The rotational g tensor and the nuclear spin-rotation tensors from
    ! the current density tensor and the electron density rho. In atomic
    ! units, with J^B_beta the current induced by a unit field along beta
    ! (GIMIC's tensor contracted with -B, as for the magnetizability),
    ! I the inertia tensor and r_K = r - R_K:
    !
    !   g   = [ g_nuc + m_p int D(r) d^3r ] I^-1
    !   D(alpha,beta) = -2 [r x J^B_beta]_alpha
    !                   - rho (r^2 delta_ab - r_alpha r_beta),  r from the
    !                   centre of mass
    !   g_nuc = m_p sum_K Z_K (R_K^2 1 - R_K R_K^T)
    !
    !   M_K = g_K mu_N [ M_nuc + alpha^2 int D_K(r)/r_K^3 d^3r ] I^-1
    !   D_K: the same with r_K in place of r
    !   M_nuc = alpha^2 sum_{L/=K} Z_L (R_LK^2 1 - R_LK R_LK^T)/R_LK^3
    !
    ! The integrals are 4 (xi - xi_dia(R_CM)) and 2 (sigma_K -
    ! sigma_K_dia(R_K)), Eqs. (34) and (35) of J. Gauss, K. Ruud and
    ! T. Helgaker, J. Chem. Phys. 105, 2804 (1996); the sign of M_K is that
    ! of their Eq. (1), E = -I_K M_K J. See doc/rotational.rst.
    !
    ! The first index of a tensor is the component of the magnetic moment
    ! (of the molecule or of the nuclear spin), the second the component of
    ! the rotational angular momentum.
    subroutine rotational_property(this, grd, wg, coord, nelpts, nuclei, &
            elements_exists, cells)
        use vtkplot_module
        type(jfield_t) :: this
        real(DP), dimension(:,:), intent(in) :: grd, coord
        real(DP), dimension(:), intent(in) :: wg
        integer(int32), dimension(:,:), intent(in) :: nelpts
        integer, dimension(:), intent(in) :: nuclei
        logical, intent(in) :: elements_exists
        integer(int32), allocatable, intent(in) :: cells(:,:)

        real(DP), dimension(:,:), pointer :: jtens
        real(DP), allocatable :: mass(:), gnuc(:), vdata(:,:), acont(:,:), &
            apos(:,:), aneg(:,:), edata(:,:)
        integer, allocatable :: znum(:), owner(:)
        logical, allocatable :: nmr_default(:)
        character(len=12), dimension(4), parameter :: g_names = &
            (/ 'rotg        ', 'rotg_aa     ', 'rotg_bb     ', 'rotg_cc     ' /), &
            m_names = &
            (/ 'nsr         ', 'nsr_aa      ', 'nsr_bb      ', 'nsr_cc      ' /), &
            xi_names = &
            (/ 'xi_p        ', 'xi_p_aa     ', 'xi_p_bb     ', 'xi_p_cc     ' /), &
            sigma_names = &
            (/ 'sigma_p     ', 'sigma_p_aa  ', 'sigma_p_bb  ', 'sigma_p_cc  ' /)
        character(len=1), dimension(3), parameter :: axis = (/ 'A', 'B', 'C' /)
        real(DP), dimension(3,3) :: inertia, u, iinv, t, jb, dcur, dden, &
            tnuc, tcur, tden, ttot, d, dn
        real(DP), dimension(3) :: cm, w, winv, r, rl
        real(DP) :: nel, r2, r3, fac, x, escale
        logical :: electronic
        integer :: i, k, n, a, b, npts, natoms, iatom, last
        character(len=70) :: filename

        jtens => this%tens
        npts = size(wg)
        natoms = size(coord, 1)

        if (.not.allocated(this%rho) .or. size(this%zcharge) /= natoms) then
            call msg_error('rotational_property(): the electron density on &
                &the grid is missing, or coord.au and MOL differ')
            stop 1
        end if

        ! masses and nuclear g factors
        allocate(mass(natoms), gnuc(natoms), znum(natoms), nmr_default(natoms))
        do k=1, natoms
            znum(k) = element_number(this%symbols(k))
            if (znum(k) == 0) znum(k) = nint(this%zcharge(k))
            if (znum(k) < 1 .or. znum(k) > NUCDATA_MAX) then
                write(str_g, '(a,i0,a)') 'rotational_property(): no nuclear &
                    &data for atom ', k, '; give Properties.isotope_masses &
                    &and nuclear_g for a lighter stand-in or extend nucdata.f90'
                call msg_error(str_g)
                stop 1
            end if
            mass(k) = nuc_mass(znum(k))
            gnuc(k) = nuc_g(znum(k))
        end do
        nmr_default = .true.
        if (allocated(settings%isotope_masses)) then
            where (settings%isotope_masses > 0.d0) mass = settings%isotope_masses
        end if
        if (allocated(settings%nuclear_g)) then
            where (settings%nuclear_g /= 0.d0)
                gnuc = settings%nuclear_g
                nmr_default = .false.
            end where
        end if

        ! centre of mass, inertia tensor (m_e bohr^2), its principal axes
        ! (columns of u, A the smallest moment) and its inverse; an axis
        ! without a moment of inertia (linear molecules) is left out
        cm = matmul(mass, coord)/sum(mass)
        inertia = 0.d0
        do k=1, natoms
            r = coord(k,:) - cm
            inertia = inertia + mass(k)*AMU_AU*second_moment(r)
        end do
        call jacobi3(inertia, w, u)
        do a=1, 3
            if (w(a) > 1.d-8*maxval(w)) then
                winv(a) = 1.d0/w(a)
            else
                winv(a) = 0.d0
            end if
        end do
        do a=1, 3
            do b=1, 3
                iinv(a,b) = sum(u(a,:)*winv*u(b,:))
            end do
        end do

        ! the atom each grid point belongs to
        allocate(owner(npts), acont(natoms,4), apos(natoms,4), aneg(natoms,4))
        iatom = 1
        last = nelpts(1,2)
        do i=1, npts
            do while (i > last .and. iatom < natoms)
                iatom = iatom + 1
                last = last + nelpts(iatom,2)
            end do
            owner(i) = iatom
        end do

        nel = sum(wg*this%rho)

        write(*,*) ""
        write(*,*) "rotational properties"
        write(*,"(X,A,F16.8)") "electrons on the grid: ", nel
        write(*,*) "atom, isotope mass (u), nuclear g factor"
        do k=1, natoms
            if (nmr_default(k) .and. gnuc(k) /= 0.d0) then
                write(*,"(X,I5,X,A2,F14.6,F14.8,A,I0,A)") k, this%symbols(k), &
                    mass(k), gnuc(k), '   (g of the isotope ', &
                    nuc_nmr_isotope(znum(k)), ')'
            else
                write(*,"(X,I5,X,A2,F14.6,F14.8)") k, this%symbols(k), &
                    mass(k), gnuc(k)
            end if
        end do
        write(*,"(X,A,3F16.8)") "centre of mass (bohr): ", cm
        write(*,*) "principal moments of inertia (u bohr^2) and axes"
        do a=1, 3
            write(*,"(X,A,A1,F16.6,3F12.6)") "I", axis(a), w(a)/AMU_AU, u(:,a)
        end do
        write(*,*) "tensors: row = component of the magnetic moment,"
        write(*,*) "column = component of the rotational angular momentum"

        allocate(vdata(npts,4))
        ! Properties.rotational_density=electronic: the .vtu files get the
        ! integrands without I^-1 and the nuclear factors (xi - xi_dia(CM)
        ! in au, sigma - sigma_dia(R_K) in ppm) instead of those of g and M
        electronic = settings%rotational_density_electronic
        if (electronic) then
            allocate(edata(npts,4))
        else
            allocate(edata(1,4))
        end if

        if (settings%rotational_g) then
            dcur = 0.d0
            dden = 0.d0
            call clear_contributions()
            do i=1, npts
                t = reshape(jtens(:,i), (/3,3/))
                jb = -t
                r = grd(i,:) - cm
                do b=1, 3
                    d(:,b) = -2.d0*cross3(r, jb(:,b))
                end do
                dn = -this%rho(i)*second_moment(r)
                dcur = dcur + wg(i)*d
                dden = dden + wg(i)*dn
                ! the density of the diagonal elements in the principal axes
                d = matmul(transpose(u), matmul(d + dn, u))
                do a=1, 3
                    vdata(i,a+1) = PROTON_MASS_AU*d(a,a)*winv(a)
                end do
                vdata(i,1) = sum(vdata(i,2:4))/3.d0
                call add_point(i)
                if (electronic) call add_electronic(i, d, -0.25d0)
            end do
            tnuc = 0.d0
            do k=1, natoms
                tnuc = tnuc + this%zcharge(k)*second_moment(coord(k,:) - cm)
            end do
            tnuc = PROTON_MASS_AU*matmul(tnuc, iinv)
            tcur = PROTON_MASS_AU*matmul(dcur, iinv)
            tden = PROTON_MASS_AU*matmul(dden, iinv)
            ttot = tnuc + tcur + tden

            write(*,*) ""
            write(*,*) "rotational g tensor"
            write(*,*) "(as accurate as the integrated magnetizability: needs"
            write(*,*) "a large basis set with diffuse functions)"
            call print_tensor('g', 'F16.8')
            call print_electronic('xi - xi_dia(centre of mass), au', &
                'xi_p', -0.25d0, 'F16.8')
            if (elements_exists .and. electronic) then
                call write_vtk_scalars_unstructuredgrid("rotg.vtu", &
                    this%grid%xdata, xi_names, edata, cells)
                write(*,*) 'written rotg.vtu (xi - xi_dia densities)'
            else if (elements_exists) then
                call write_vtk_scalars_unstructuredgrid("rotg.vtu", &
                    this%grid%xdata, g_names, vdata, cells)
                write(*,*) 'written rotg.vtu'
            end if
            write(*,*) "****************************************************"
        end if

        if (settings%spin_rotation) then
            do n=1, size(nuclei)
                k = nuclei(n)
                write(*,*) ""
                write(*,"(X,A,I0,X,A2,A)") "spin-rotation tensor of atom ", k, &
                    this%symbols(k), " in kHz"
                if (gnuc(k) == 0.d0) then
                    write(*,*) "no nuclear magnetic moment: skipped &
                        &(Properties.nuclear_g sets one)"
                    cycle
                end if
                ! g_K mu_N alpha^2 in kHz
                fac = gnuc(k)/(2.d0*PROTON_MASS_AU)*ALPHA_FS**2*HARTREE_KHZ
                ! sigma - sigma_dia(R_K) in ppm per unit of the integrand
                escale = 0.5d0*ALPHA_FS**2*1.d6
                dcur = 0.d0
                dden = 0.d0
                call clear_contributions()
                do i=1, npts
                    t = reshape(jtens(:,i), (/3,3/))
                    jb = -t
                    r = grd(i,:) - coord(k,:)
                    r2 = sum(r*r)
                    r3 = r2*sqrt(r2)
                    do b=1, 3
                        d(:,b) = -2.d0*cross3(r, jb(:,b))/r3
                    end do
                    dn = -this%rho(i)*second_moment(r)/r3
                    dcur = dcur + wg(i)*d
                    dden = dden + wg(i)*dn
                    d = matmul(transpose(u), matmul(d + dn, u))
                    do a=1, 3
                        vdata(i,a+1) = fac*d(a,a)*winv(a)
                    end do
                    vdata(i,1) = sum(vdata(i,2:4))/3.d0
                    call add_point(i)
                    if (electronic) call add_electronic(i, d, escale)
                end do
                tnuc = 0.d0
                do i=1, natoms
                    if (i == k) cycle
                    rl = coord(i,:) - coord(k,:)
                    x = sqrt(sum(rl*rl))**3
                    tnuc = tnuc + this%zcharge(i)*second_moment(rl)/x
                end do
                tnuc = fac*matmul(tnuc, iinv)
                tcur = fac*matmul(dcur, iinv)
                tden = fac*matmul(dden, iinv)
                ttot = tnuc + tcur + tden

                call print_tensor('M', 'F16.6')
                call print_electronic('sigma - sigma_dia(nucleus), ppm', &
                    'sigma_p', escale, 'F16.6')
                call print_constants(k)
                write (filename,'(a,i0,a)') "nsr_", k, ".vtu"
                if (elements_exists .and. electronic) then
                    call write_vtk_scalars_unstructuredgrid(trim(filename), &
                        this%grid%xdata, sigma_names, edata, cells)
                    write(*,*) 'written ', trim(filename), &
                        ' (sigma - sigma_dia densities)'
                else if (elements_exists) then
                    call write_vtk_scalars_unstructuredgrid(trim(filename), &
                        this%grid%xdata, m_names, vdata, cells)
                    write(*,*) 'written ', trim(filename)
                end if
                write(*,*) "****************************************************"
            end do
        end if

        deallocate(mass, gnuc, znum, nmr_default, owner, acont, apos, aneg, &
            vdata, edata)
    contains
        ! ttot, tnuc, tcur, tden in the input frame and in the principal
        ! axes, and the atomic contributions to the electronic part
        subroutine print_tensor(name, fmt)
            character(*), intent(in) :: name, fmt

            real(DP), dimension(3,3) :: p, pn, pc, pd
            integer :: l, k
            character(len=4), dimension(4), parameter :: comp = &
                (/ 'mean', 'AA  ', 'BB  ', 'CC  ' /)

            do l=1, 3
                write(*,"(X,A,A,I1,3"//fmt//")") name, " row ", l, ttot(l,:)
            end do
            p = matmul(transpose(u), matmul(ttot, u))
            pn = matmul(transpose(u), matmul(tnuc, u))
            pc = matmul(transpose(u), matmul(tcur, u))
            pd = matmul(transpose(u), matmul(tden, u))
            write(*,*) "in the principal axes of inertia"
            do l=1, 3
                write(*,"(X,A,A,A1,3"//fmt//")") name, " principal row ", &
                    axis(l), p(l,:)
            end do
            write(*,*) "diagonal: total, nuclei, current, density"
            do l=1, 3
                write(*,"(X,A,A1,A1,4"//fmt//")") name, axis(l), axis(l), &
                    p(l,l), pn(l,l), pc(l,l), pd(l,l)
            end do
            write(*,"(X,A,A,"//fmt//")") name, " one third of the trace = ", &
                (p(1,1) + p(2,2) + p(3,3))/3.d0
            write(*,*) "electronic part of the diagonal in the principal axes"
            write(*,*) "and of one third of its trace (mean):"
            write(*,*) "total, positive and negative contributions"
            do l=1, 4
                write(*,"(X,A8,3"//fmt//")") name//'_'//trim(comp(l)), &
                    sum(acont(:,l)), sum(apos(:,l)), sum(aneg(:,l))
            end do
            write(*,*) "atom contributions to the electronic part:"
            write(*,"(X,A9,4A16)") "atom", (name//'_'//trim(comp(l)), l=1, 4)
            do l=1, natoms
                write(*,"(A5,I5,4"//fmt//")") "atom ", l, acont(l,:)
            end do
            write(*,"(A10,4"//fmt//")") "sum ", (sum(acont(:,k)), k=1, 4)
            write(*,*) "atom contributions to the mean: total, positive, negative"
            do l=1, natoms
                write(*,"(A5,I5,3"//fmt//")") "atom ", l, acont(l,1), &
                    apos(l,1), aneg(l,1)
            end do
            write(*,"(A10,3"//fmt//")") "sum ", sum(acont(:,1)), &
                sum(apos(:,1)), sum(aneg(:,1))
        end subroutine

        ! The spin-rotation constants as they are usually tabulated:
        ! C = -M, for the energy +I.C.J, in the principal axes of inertia.
        ! Equal moments of inertia leave these axes open; they are then
        ! chosen for the nucleus k, see nucleus_axes.
        subroutine print_constants(k)
            integer, intent(in) :: k

            real(DP), dimension(3,3) :: uk, c
            integer :: l, how

            call nucleus_axes(k, uk, how)
            c = -matmul(transpose(uk), matmul(ttot, uk))
            write(*,*) "spin-rotation constants C = -M in kHz (energy +I.C.J)"
            select case (how)
            case (1)
                write(*,*) "IB = IC: B points from the axis A to this &
                    &nucleus, C is perpendicular to both"
            case (2)
                write(*,*) "IA = IB: A points from the axis C to this &
                    &nucleus, B is perpendicular to both"
            case (3)
                write(*,*) "IA = IB = IC: A points from the centre of mass &
                    &to this nucleus"
            case default
                write(*,*) "in the principal axes of inertia"
            end select
            if (how /= 0) then
                do l=1, 3
                    write(*,"(X,A,A1,3F12.6)") "C axis ", axis(l), uk(:,l)
                end do
            end if
            do l=1, 3
                write(*,"(X,A,A1,3F16.6)") "C row ", axis(l), c(l,:)
            end do
            write(*,"(X,A,4F16.6)") "CAA, CBB, CCC, mean: ", &
                (c(l,l), l=1, 3), (c(1,1) + c(2,2) + c(3,3))/3.d0
        end subroutine

        ! The principal axes of inertia for the constants of nucleus k.
        ! With two equal moments of inertia (symmetric top) the two axes
        ! are any pair perpendicular to the third; the first of them is
        ! taken from the third axis to the nucleus. With three equal
        ! moments (spherical top) the first axis is taken from the centre
        ! of mass to the nucleus. A nucleus on the axis or at the centre
        ! keeps the axes u. how: 0 = u, 1 = B and C chosen, 2 = A and B
        ! chosen, 3 = all three chosen.
        subroutine nucleus_axes(k, uk, how)
            integer, intent(in) :: k
            real(DP), dimension(3,3), intent(out) :: uk
            integer, intent(out) :: how

            real(DP), parameter :: same = 1.d-5, off_axis = 1.d-4
            real(DP), dimension(3) :: d, p
            logical :: ab, bc
            integer :: l

            uk = u
            how = 0
            d = coord(k,:) - cm
            ab = abs(w(2) - w(1)) <= same*maxval(w)
            bc = abs(w(3) - w(2)) <= same*maxval(w)
            if (ab .and. bc) then
                if (sqrt(sum(d*d)) <= off_axis) return
                uk(:,1) = d/sqrt(sum(d*d))
                ! the old axis that is least parallel to the new A
                l = minloc(abs(matmul(uk(:,1), u)), 1)
                p = u(:,l) - sum(u(:,l)*uk(:,1))*uk(:,1)
                uk(:,2) = p/sqrt(sum(p*p))
                uk(:,3) = cross3(uk(:,1), uk(:,2))
                how = 3
            else if (bc) then
                p = d - sum(d*u(:,1))*u(:,1)
                if (sqrt(sum(p*p)) <= off_axis) return
                uk(:,2) = p/sqrt(sum(p*p))
                uk(:,3) = cross3(u(:,1), uk(:,2))
                how = 1
            else if (ab) then
                p = d - sum(d*u(:,3))*u(:,3)
                if (sqrt(sum(p*p)) <= off_axis) return
                uk(:,1) = p/sqrt(sum(p*p))
                uk(:,2) = cross3(u(:,3), uk(:,1))
                how = 2
            end if
        end subroutine

        ! dcur + dden without I^-1 and the nuclear factors, times scale, in
        ! the principal axes: the integral of what electronic mode writes
        subroutine print_electronic(title, label, scale, fmt)
            character(*), intent(in) :: title, label, fmt
            real(DP), intent(in) :: scale

            real(DP), dimension(3,3) :: p
            integer :: l

            p = scale*matmul(transpose(u), matmul(dcur + dden, u))
            write(*,*) "electronic part without I^-1 and nuclear factors:"
            write(*,*) title, ", diagonal in the principal axes and mean"
            write(*,"(X,A10,4"//fmt//")") label, (p(l,l), l=1, 3), &
                (p(1,1) + p(2,2) + p(3,3))/3.d0
        end subroutine

        ! integrand of print_electronic at grid point i, from the matrix dm
        ! already in the principal axes
        subroutine add_electronic(i, dm, scale)
            integer, intent(in) :: i
            real(DP), dimension(3,3), intent(in) :: dm
            real(DP), intent(in) :: scale
            integer :: c

            do c=1, 3
                edata(i,c+1) = scale*dm(c,c)
            end do
            edata(i,1) = sum(edata(i,2:4))/3.d0
        end subroutine

        subroutine clear_contributions()
            acont = 0.d0
            apos = 0.d0
            aneg = 0.d0
        end subroutine

        ! add grid point i of vdata (mean, AA, BB, CC) to the atom
        ! contributions, split by sign
        subroutine add_point(i)
            integer, intent(in) :: i
            integer :: c
            real(DP) :: v

            do c=1, 4
                v = wg(i)*vdata(i,c)
                acont(owner(i),c) = acont(owner(i),c) + v
                if (v > 0.d0) then
                    apos(owner(i),c) = apos(owner(i),c) + v
                else
                    aneg(owner(i),c) = aneg(owner(i),c) + v
                end if
            end do
        end subroutine

        ! v^2 1 - v v^T
        pure function second_moment(v) result(m)
            real(DP), dimension(3), intent(in) :: v
            real(DP), dimension(3,3) :: m
            integer :: p, q

            do p=1, 3
                do q=1, 3
                    m(p,q) = -v(p)*v(q)
                end do
                m(p,p) = m(p,p) + sum(v*v)
            end do
        end function

        pure function cross3(p, q) result(c)
            real(DP), dimension(3), intent(in) :: p, q
            real(DP), dimension(3) :: c
            c(1) = p(2)*q(3) - p(3)*q(2)
            c(2) = p(3)*q(1) - p(1)*q(3)
            c(3) = p(1)*q(2) - p(2)*q(1)
        end function
    end subroutine

    ! eigenvalues (ascending) and eigenvectors (columns of v) of a symmetric
    ! 3x3 matrix by Jacobi rotations
    subroutine jacobi3(m, w, v)
        real(DP), dimension(3,3), intent(in) :: m
        real(DP), dimension(3), intent(out) :: w
        real(DP), dimension(3,3), intent(out) :: v

        real(DP), dimension(3,3) :: a, g
        real(DP) :: theta, c, s, off, x
        integer :: sweep, p, q, i, j

        a = m
        v = 0.d0
        do i=1, 3
            v(i,i) = 1.d0
        end do
        do sweep=1, 100
            off = abs(a(1,2)) + abs(a(1,3)) + abs(a(2,3))
            if (off <= 1.d-15*(abs(a(1,1)) + abs(a(2,2)) + abs(a(3,3)))) exit
            do p=1, 2
                do q=p+1, 3
                    if (a(p,q) == 0.d0) cycle
                    theta = 0.5d0*atan2(2.d0*a(p,q), a(q,q) - a(p,p))
                    c = cos(theta)
                    s = sin(theta)
                    g = 0.d0
                    do i=1, 3
                        g(i,i) = 1.d0
                    end do
                    g(p,p) = c
                    g(q,q) = c
                    g(p,q) = s
                    g(q,p) = -s
                    a = matmul(transpose(g), matmul(a, g))
                    v = matmul(v, g)
                end do
            end do
        end do
        do i=1, 3
            w(i) = a(i,i)
        end do
        ! sort
        do i=1, 2
            do j=i+1, 3
                if (w(j) < w(i)) then
                    x = w(i); w(i) = w(j); w(j) = x
                    a(:,1) = v(:,i); v(:,i) = v(:,j); v(:,j) = a(:,1)
                end if
            end do
        end do
        ! a right-handed set, each axis pointing along its largest component
        do i=1, 2
            j = maxloc(abs(v(:,i)), 1)
            if (v(j,i) < 0.d0) v(:,i) = -v(:,i)
        end do
        v(1,3) = v(2,1)*v(3,2) - v(3,1)*v(2,2)
        v(2,3) = v(3,1)*v(1,2) - v(1,1)*v(3,2)
        v(3,3) = v(1,1)*v(2,2) - v(2,1)*v(1,2)
    end subroutine
end module


! vim:et:sw=4:ts=4
