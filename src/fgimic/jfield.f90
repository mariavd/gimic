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
    use timer_module
    use dens_class
    use grid_class
    use basis_class
    use teletype_module
    use parallel_module
    use tensor_module
    use acid_module
    use tropicity_module

    implicit none

    type jfield_t
        real(DP), dimension(3) :: b
        real(DP), dimension(:,:), pointer :: tens
        real(DP), dimension(:,:), pointer :: vec
        type(grid_t), pointer :: grid
    end type

    public new_jfield, del_jfield, calc_jtensors, calc_jvectors
    public jfield_t, jvector_plots, jfield_eta, compute_jvectors
    public tropicity_plots, check_property_files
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
        integer(I4) :: lo, hi, npts, first, last
        type(jtensor_t) :: jt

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

        call schedule(npts, lo, hi)
        npts = hi - lo + 1

        first = 1
        last = npts
        ! rank 0 handles any leftover nodes, located at the beginning
        if (mpi_world_size > 1 .and. mpi_rank == 0) then
            first=lo
            last = hi
            lo = 1
            npts = hi - lo + 1
            allocate(tens(9,npts))
        else
            tens=>this%tens
        end if

        if (present(spin)) then
            spincase=spin
        else
            spincase='total'
        end if

        call jfield_eta(this, mol, xdens)

        !$omp parallel default(none) &
        !$omp private(jt,coords,n,nn,ip,i,j,k) &
        !$omp shared(this,mol,xdens,spincase,tens,lo,hi)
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
            call ctensor_batch(jt, coords(:,1:nn), tens(:,n-lo+1:n-lo+nn), spincase)
        end do
        !$omp end do

        deallocate(coords)
        call del_jtensor(jt)
        !$omp end parallel

        if (mpi_world_size > 1) then
            call gather_data(tens(:,first:last), this%tens(:,first:))
            if (mpi_rank == 0) then
                this%tens(:,1:first) = tens(:,1:first)
                deallocate(tens)
            end if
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
        if (mpi_rank == 0) then
            ! here the final contraction with B-field is done!!
            call compute_jvectors(this)
        end if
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
        if (mpi_rank > 0) return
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

        if (mpi_rank > 0) return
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

        ! case external 3D grid - numgrid
        if (settings%prop) then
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

            call write_vtk_vector_unstructuredgrid("jvec.vtu", this%grid%xdata, jval_unstructured, cells)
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

        if (mpi_rank > 0) return
        if (mpi_world_size > 1) then
            call msg_warn('tropicity_plots(): not available with MPI, skipped')
            return
        end if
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
                allocate(caps(nblk))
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

        if (mpi_rank > 0) return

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

        if (mpi_rank > 0) return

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

    ! With prop=on: stop with a message if the grid is not read from a file,
    ! if one of the files of get_property is missing, if their numbers of
    ! atoms or points do not agree with each other and with the grid, or if
    ! Properties.nuclei names an atom that is not there. Called before the
    ! current density is computed (also in a dry run) and by get_property.
    subroutine check_property_files(grid)
        type(grid_t), intent(in) :: grid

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
        close(15)
        if (nlines /= natoms) then
            write(str_g, '(a,i0,a,i0,a)') 'prop=on: coord.au has ', nlines, &
                ' atoms, nelpts.info ', natoms, ': the files do not belong together'
            call msg_error(str_g)
            stop 1
        end if

        ! the property routine assumes the same points in the same order in
        ! all files and in the grid the current density is computed on
        open(unit=15, file="grid_w.grd")
        nw = getnlines(15)
        close(15)
        open(unit=15, file="gridfile.grd")
        npts = getnlines(15)
        close(15)
        if (nw /= npts .or. nsum /= npts .or. product(grid%npts) /= npts) then
            write(str_g, '(a,4(a,i0))') 'prop=on: the numbers of points differ: ', &
                'gridfile.grd ', npts, ', grid_w.grd ', nw, &
                ', nelpts.info ', nsum, ', grid ', product(grid%npts)
            call msg_error(str_g)
            stop 1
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
    subroutine get_property(this)
      use vtkplot_module
        type(jfield_t) :: this
        real(DP), dimension(:,:), pointer :: jtens
        real(DP), allocatable :: wg(:), coord(:,:), grd(:,:), grd_tmp(:,:)
        real(DP), allocatable :: intchi(:,:), pdata(:), intsigma(:,:)
        real(DP), allocatable :: scont(:,:)
        real(DP), dimension(3) :: d, bb, jvec, sigma, chi, csum
        real(DP), dimension(3) :: tmpscont, R0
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

        ! stops if a file is missing or the files do not belong together
        call check_property_files(this%grid)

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
        open(unit=16, file="gridfile.grd")
        npts = getnlines(15)
        write(*,*) "npts", npts
        allocate(wg(npts),grd(npts,3))

        do i=1, npts
          read(15,*) wg(i)
          read(16,*) grd(i, 1:3)
        end do
        close(15)
        close(16)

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
          write(*,"(A30,2X,F14.6)") "positive contribution = ", spos/3.0d0
          write(*,"(A30,2X,F14.6)") "negative contribution = ", sneg/3.0d0
          write(*,"(A30,2X,F14.6)") "sum = ", (spos + sneg)/3.0d0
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

          ! the integrand: sigma<N>.vtu with sigma_xx, sigma_yy and sigma_zz;
          ! their sum is pdata, three times the integrand of the constant
          if(elements_exists) then
            write (filename,'(a,i0,a)') "sigma", k, ".vtu"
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
end module

! vim:et:sw=4:ts=4
