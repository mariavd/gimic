!
! Current tensor evaluation on a GPU.
!
! The basis set and the density matrices are flattened into plain arrays
! and kept on the device for the whole run. Grid points are processed in
! super-blocks of up to npb points. There are two back ends:
!
! OpenMP target offload, in this file:
!
!   1. one kernel evaluates basis values, gradients and (with GIAOs) the
!      magnetic derivatives for every point of the block,
!   2. each density matrix is applied with one matrix-matrix product,
!   3. one kernel per magnetic-field component forms the dot products and
!      assembles the tensor.
!
!   The arithmetic mirrors jtensor_class (cgto_dr, d2fdrdb, contract_batch)
!   term by term, so results agree with the CPU path up to summation order
!   in the matrix products.
!
! CUDA with cuBLAS, in jtensor_cuda.cu (build with ./setup --cuda): the
! same three steps, with the matrix products done by cublasDgemm and the
! magnetic derivatives folded into the last kernel. See that file.
!
! Both back ends can also run on the host, which is what the tests use: the
! OpenMP target regions run on the host when there is no device, and a
! build without CUDA compiles the CUDA kernels for the host.
! Selection at run time:
!   GIMIC_OFFLOAD=auto (default)  use a GPU if one is present: CUDA in a
!                                 CUDA build, else an OpenMP device
!   GIMIC_OFFLOAD=cuda            use the CUDA code; in a build without
!                                 CUDA it runs on the host
!   GIMIC_OFFLOAD=host            run the OpenMP offload code on the host
!   GIMIC_OFFLOAD=off             use the CPU path in jtensor_class
! GIMIC_OFFLOAD_BLOCK=<n> sets the points per super-block of the CUDA code.
!
module jtensor_offload
    use, intrinsic :: iso_c_binding
    use globals_module
    use settings_module
    use basis_class
    use dens_class
    use jtensor_class, only: dia_vector
    use gtodefs_module
    use teletype_module
#ifdef HAVE_OPENMP
    use omp_lib
#endif
    implicit none

    public offload_init, offload_finalize, offload_active, ctensor_offload
    public offload_streamlines, offload_set_field, offload_block, current_offload
    private

    integer(I4), parameter :: MAXCOMP=21      ! Cartesian components for l=MAX_L
    integer(I4), parameter :: OFFLOAD_NPB=4096 ! max points per super-block
    integer(I4), parameter :: BACKEND_OMP=1, BACKEND_CUDA=2

    logical, save :: active=.false.
    logical, save :: initialized=.false.
    logical, save :: giao=.true.
    integer(I4), save :: backend=0
    integer(I4), save :: nv=0, natoms=0, nctr=0, npf=0, nspin=1, npb=0

    ! flattened basis
    real(DP), allocatable, save :: at_coord(:,:)                 ! (3,natoms)
    integer(I4), allocatable, save :: ctr_atom(:), ctr_l(:), ctr_ncomp(:)
    integer(I4), allocatable, save :: ctr_pos(:), ctr_pf0(:), ctr_npf(:)
    real(DP), allocatable, save :: ctr_thrs(:)                   ! screening radius
    real(DP), allocatable, save :: pf_xp(:), pf_ncc(:)           ! primitives
    integer(I4), save :: nlm(3,MAXCOMP,0:MAX_L)                  ! Cartesian powers

    ! densities: dmat0 = D, pt(:,:,b,:) = transpose(P_b), per spin
    real(DP), allocatable, save :: dmat0(:,:,:), pt(:,:,:,:)

    ! per-super-block work arrays
    real(DP), allocatable, save :: rr(:,:)                       ! (3,npb) points
    real(DP), allocatable, save :: dia(:,:)                      ! (3,npb) dia_vector(rr)
    real(DP), allocatable, save :: bf(:,:)                       ! (nv,npb)
    real(DP), allocatable, save :: dr(:,:,:)                     ! (nv,3,npb)
    real(DP), allocatable, save :: db(:,:,:)                     ! (nv,npb,3)
    real(DP), allocatable, save :: d2m(:,:,:)                     ! (nv,9,npb)
    real(DP), allocatable, save :: denbf(:,:), pdbf(:,:), dendb(:,:)
    real(DP), allocatable, save :: diapam(:)
    real(DP), allocatable, save :: ct(:,:)                       ! (9,npb)

    ! jtensor_cuda.cu, or its host build jtensor_cuda_host.c
    interface
        function gimic_cuda_ndevices() bind(C) result(n)
            import :: c_int
            integer(c_int) :: n
        end function

        function gimic_cuda_emulated() bind(C) result(n)
            import :: c_int
            integer(c_int) :: n
        end function

        subroutine gimic_cuda_errmsg(buf, len) bind(C)
            import :: c_int, c_char
            character(kind=c_char), intent(out) :: buf(*)
            integer(c_int), value :: len
        end subroutine

        subroutine gimic_cuda_finalize() bind(C)
        end subroutine

        function gimic_cuda_init(device, nv, natoms, nctr, npf, nspin, giao, &
                max_l, maxcomp, npb_request, at_coord, ctr_atom, ctr_l, &
                ctr_ncomp, ctr_pos, ctr_pf0, ctr_npf, ctr_thrs, pf_xp, pf_ncc, &
                nlm, dmat, pmat, npb, mem, name, name_len) bind(C) result(ierr)
            import :: c_int, c_double, c_char
            integer(c_int), value :: device, nv, natoms, nctr, npf, nspin, giao
            integer(c_int), value :: max_l, maxcomp, npb_request, name_len
            real(c_double), intent(in) :: at_coord(*), ctr_thrs(*), pf_xp(*)
            real(c_double), intent(in) :: pf_ncc(*), dmat(*), pmat(*)
            integer(c_int), intent(in) :: ctr_atom(*), ctr_l(*), ctr_ncomp(*)
            integer(c_int), intent(in) :: ctr_pos(*), ctr_pf0(*), ctr_npf(*), nlm(*)
            integer(c_int), intent(out) :: npb
            real(c_double), intent(out) :: mem
            character(kind=c_char), intent(out) :: name(*)
            integer(c_int) :: ierr
        end function

        function gimic_cuda_block(np, r, dia, nterm, spin, sgn, use_para, use_dia, &
                ct, rho) bind(C) result(ierr)
            import :: c_int, c_double
            integer(c_int), value :: np, nterm, use_para, use_dia
            real(c_double), intent(in) :: r(*), dia(*), sgn(*)
            integer(c_int), intent(in) :: spin(*)
            real(c_double), intent(out) :: ct(*)
            real(c_double), intent(out), optional :: rho(*)
            integer(c_int) :: ierr
        end function
        function gimic_cuda_set_field(b) bind(C) result(ierr)
            import :: c_int, c_double
            real(c_double), intent(in) :: b(*)
            integer(c_int) :: ierr
        end function
        function gimic_cuda_current(np, r, dia, use_para, use_dia, jv) &
                bind(C) result(ierr)
            import :: c_int, c_double
            integer(c_int), value :: np, use_para, use_dia
            real(c_double), intent(in) :: r(*), dia(*)
            real(c_double), intent(out) :: jv(*)
            integer(c_int) :: ierr
        end function
    end interface

contains

    function offload_active() result(r)
        logical :: r
        r=active
    end function

    subroutine offload_init(mol, xdens)
        type(molecule_t), target :: mol
        type(dens_t), target :: xdens

        character(16) :: mode
        integer(I4) :: ndev, ncuda, i, j, k, c, l, s, b, idx2, status
        type(atom_t), pointer :: atom
        type(basis_t), pointer :: basis
        type(contraction_t), pointer :: ctr
        real(DP), dimension(:,:), pointer :: dmat, gt
        real(DP) :: mem

        active=.false.
        backend=0
        mode='auto'
        call get_environment_variable('GIMIC_OFFLOAD', mode, status=status)
        if (status /= 0) mode='auto'

        ndev=0
#ifdef HAVE_OPENMP
        ndev=omp_get_num_devices()
#endif
        select case (trim(mode))
            case ('off', 'OFF', '0', 'no', 'NO', 'false', 'FALSE')
                return
            case ('host', 'HOST')
                backend=BACKEND_OMP
                call msg_info('Offload: running the offload code path on the host')
            case ('cuda', 'CUDA')
                if (gimic_cuda_emulated() /= 0) then
                    backend=BACKEND_CUDA
                    call msg_info('Offload: built without CUDA, running the CUDA code path on the host')
                else if (gimic_cuda_ndevices() > 0) then
                    backend=BACKEND_CUDA
                else
                    call msg_warn('Offload: no CUDA device found, using the CPU path')
                end if
            case default
                ncuda=gimic_cuda_ndevices()
                if (ncuda > 0) then
                    backend=BACKEND_CUDA
                else if (ndev > 0) then
                    backend=BACKEND_OMP
                    write(str_g, '(a,i2,a)') 'Offload: ', ndev, ' device(s) found'
                    call msg_info(str_g)
                end if
        end select
        if (backend == 0) return

        if (settings%use_spherical) then
            call msg_info('Offload: spherical basis not supported, using the CPU path')
            backend=0
            return
        end if

        giao=settings%use_giao
        nv=get_ncgto(mol)
        natoms=get_natoms(mol)

        ! count contractions and primitives
        nctr=0
        npf=0
        do i=1,natoms
            call get_atom(mol, i, atom)
            call get_basis(atom, basis)
            do j=1,get_nctr(basis)
                call get_contraction(atom, j, ctr)
                nctr=nctr+1
                npf=npf+ctr%npf
            end do
        end do

        allocate(at_coord(3,natoms))
        allocate(ctr_atom(nctr), ctr_l(nctr), ctr_ncomp(nctr), ctr_pos(nctr))
        allocate(ctr_pf0(nctr), ctr_npf(nctr), ctr_thrs(nctr))
        allocate(pf_xp(npf), pf_ncc(npf))

        ! same ordering and offsets as bfeval_dr
        c=0
        k=0
        idx2=0
        do i=1,natoms
            call get_atom(mol, i, atom)
            call get_coord(atom, at_coord(:,i))
            call get_basis(atom, basis)
            do j=1,get_nctr(basis)
                call get_contraction(atom, j, ctr)
                c=c+1
                ctr_atom(c)=i
                ctr_l(c)=ctr%l
                ctr_ncomp(c)=ctr%nccomp
                ctr_pos(c)=idx2+get_ctridx(basis, j)
                ctr_thrs(c)=basis%thrs(j)
                ctr_pf0(c)=k+1
                ctr_npf(c)=ctr%npf
                pf_xp(k+1:k+ctr%npf)=ctr%xp(1:ctr%npf)
                pf_ncc(k+1:k+ctr%npf)=ctr%ncc(1:ctr%npf)
                k=k+ctr%npf
            end do
            idx2=idx2+get_ncgto(basis)
        end do

        nlm=0
        do l=0,MAX_L
            call get_gto_nlm(l, gt)
            do i=1,size(gt,2)
                nlm(:,i,l)=nint(gt(:,i))
            end do
        end do

        ! density matrices (spin index 1 = alpha, 2 = beta)
        nspin=1
        if (settings%is_uhf) nspin=2
        allocate(dmat0(nv,nv,nspin), pt(nv,nv,3,nspin))
        do s=1,nspin
            call get_dens(xdens, dmat, s)
            dmat0(:,:,s)=dmat(1:nv,1:nv)
            do b=1,3
                call get_pdens(xdens, b, dmat, s)
                if (backend == BACKEND_CUDA) then
                    pt(:,:,b,s)=dmat(1:nv,1:nv) ! the CUDA code takes P_b itself
                else
                    pt(:,:,b,s)=transpose(dmat(1:nv,1:nv))
                end if
            end do
        end do

        if (backend == BACKEND_CUDA) then
            call cuda_setup()
            if (backend == 0) return
        else
            ! block size: about 1.5 GB of work arrays at most
            npb=int(1.5d9/(real(nv,DP)*19.0d0*8.0d0))
            npb=max(64, min(OFFLOAD_NPB, npb))
            allocate(rr(3,npb), dia(3,npb), bf(nv,npb), dr(nv,3,npb), db(nv,npb,3), d2m(nv,9,npb))
            allocate(denbf(nv,npb), pdbf(nv,npb), dendb(nv,npb), diapam(npb), ct(9,npb))

            mem=real(nv,DP)*real(nv,DP)*8.0d0*4.0d0*nspin + real(nv,DP)*19.0d0*8.0d0*npb
            write(str_g, '(a,i6,a,f8.1,a)') 'Offload: block size ', npb, &
                ' points, device memory ', mem/1.0d6, ' MB'
            call msg_info(str_g)
            call nl

            !$omp target enter data map(to: at_coord, ctr_atom, ctr_l, ctr_ncomp, ctr_pos, &
            !$omp&  ctr_pf0, ctr_npf, ctr_thrs, pf_xp, pf_ncc, nlm, dmat0, pt) &
            !$omp&  map(alloc: rr, dia, bf, dr, db, d2m, denbf, pdbf, dendb, diapam, ct)
        end if
        active=.true.
        initialized=.true.
    end subroutine

    ! Hand the flattened basis and the densities to the CUDA code. On a
    ! failure the CPU path is used: backend is set to 0.
    subroutine cuda_setup()
        integer(I4) :: device, ncuda, request, status, ierr
        character(16) :: val
        character(kind=c_char) :: name(64)
        character(64) :: devname
        real(DP) :: mem

        ! one device per MPI rank
        device=0
        ncuda=gimic_cuda_ndevices()
        if (ncuda > 1) device=mod(max(mpi_rank, 0), ncuda)

        request=0
        call get_environment_variable('GIMIC_OFFLOAD_BLOCK', val, status=status)
        if (status == 0) then
            read(val, *, iostat=status) request
            if (status /= 0 .or. request < 1) then
                call msg_warn('Offload: ignoring GIMIC_OFFLOAD_BLOCK=' // trim(val))
                request=0
            end if
        end if

        giao_flag: block
            integer(I4) :: ig
            ig=0
            if (giao) ig=1
            ierr=gimic_cuda_init(device, nv, natoms, nctr, npf, nspin, ig, &
                MAX_L, MAXCOMP, request, at_coord, ctr_atom, ctr_l, ctr_ncomp, &
                ctr_pos, ctr_pf0, ctr_npf, ctr_thrs, pf_xp, pf_ncc, nlm, dmat0, &
                pt, npb, mem, name, size(name))
        end block giao_flag

        ! the CUDA code keeps its own copies
        deallocate(dmat0, pt)
        if (ierr /= 0) then
            call msg_warn('Offload: ' // trim(cuda_error()))
            call msg_warn('Offload: CUDA setup failed, using the CPU path')
            deallocate(at_coord, ctr_atom, ctr_l, ctr_ncomp, ctr_pos, ctr_pf0, ctr_npf, ctr_thrs)
            deallocate(pf_xp, pf_ncc)
            backend=0
            return
        end if
        allocate(rr(3,npb), dia(3,npb), ct(9,npb))

        devname=transfer(name, devname)
        if (gimic_cuda_emulated() == 0) then
            write(str_g, '(a,i2,2a)') 'Offload: CUDA device ', device, ': ', trim(devname)
            call msg_info(str_g)
        end if
        write(str_g, '(a,i6,a,f8.1,a)') 'Offload: block size ', npb, &
            ' points, device memory ', mem/1.0d6, ' MB'
        call msg_info(str_g)
        call nl
    end subroutine

    function cuda_error() result(msg)
        character(256) :: msg
        character(kind=c_char) :: buf(256)

        call gimic_cuda_errmsg(buf, size(buf))
        msg=transfer(buf, msg)
    end function

    subroutine offload_finalize()
        if (.not. initialized) return
        if (backend == BACKEND_CUDA) then
            call gimic_cuda_finalize()
            deallocate(at_coord, ctr_atom, ctr_l, ctr_ncomp, ctr_pos, ctr_pf0, ctr_npf, ctr_thrs)
            deallocate(pf_xp, pf_ncc, rr, dia, ct)
        else
            !$omp target exit data map(delete: at_coord, ctr_atom, ctr_l, ctr_ncomp, ctr_pos, &
            !$omp&  ctr_pf0, ctr_npf, ctr_thrs, pf_xp, pf_ncc, nlm, dmat0, pt, &
            !$omp&  rr, dia, bf, dr, db, d2m, denbf, pdbf, dendb, diapam, ct)
            deallocate(at_coord, ctr_atom, ctr_l, ctr_ncomp, ctr_pos, ctr_pf0, ctr_npf, ctr_thrs)
            deallocate(pf_xp, pf_ncc, dmat0, pt)
            deallocate(rr, dia, bf, dr, db, d2m, denbf, pdbf, dendb, diapam, ct)
        end if
        initialized=.false.
        active=.false.
        backend=0
    end subroutine

!
! Same as ctensor_batch: r(3,npts) -> j(9,npts) for the spin case op, and
! the electron density rho(npts).
!
    subroutine ctensor_offload(r, j, op, rho)
        real(DP), dimension(:,:), intent(in) :: r
        real(DP), dimension(:,:), intent(out) :: j
        character(*), intent(in) :: op
        real(DP), dimension(:), intent(out), optional :: rho

        integer(I4) :: i0, i1, n, npts

        if (.not. initialized) then
            call msg_error('ctensor_offload(): not initialized')
            stop
        end if
        if ((op == 'beta' .or. op == 'spindens') .and. .not.settings%is_uhf) then
            call msg_error('ctensor_offload(): ' // trim(op) // &
                ' requested, but not open-shell system!')
            stop
        end if

        if (backend == BACKEND_CUDA) then
            call ctensor_cuda(r, j, op, rho)
            return
        end if

        npts=size(r,2)
        do i0=1,npts,npb
            n=min(npb, npts-i0+1)
            i1=i0+n-1
            rr(:,1:n)=r(:,i0:i1)
            call dia_vectors(n)
            !$omp target update to(rr(:,1:n), dia(:,1:n))
            call eval_block(n)
            select case (op)
                case ('alpha')
                    call contract_block(n, 1)
                    !$omp target update from(ct(:,1:n))
                    !$omp target update from(diapam(1:n)) if(present(rho))
                    j(:,i0:i1)=ct(:,1:n)
                    if (present(rho)) rho(i0:i1)=diapam(1:n)
                case ('beta')
                    call contract_block(n, 2)
                    !$omp target update from(ct(:,1:n))
                    !$omp target update from(diapam(1:n)) if(present(rho))
                    j(:,i0:i1)=ct(:,1:n)
                    if (present(rho)) rho(i0:i1)=diapam(1:n)
                case ('total')
                    call contract_block(n, 1)
                    !$omp target update from(ct(:,1:n))
                    !$omp target update from(diapam(1:n)) if(present(rho))
                    j(:,i0:i1)=ct(:,1:n)
                    if (present(rho)) rho(i0:i1)=diapam(1:n)
                    if (settings%is_uhf) then
                        call contract_block(n, 2)
                        !$omp target update from(ct(:,1:n))
                    !$omp target update from(diapam(1:n)) if(present(rho))
                        j(:,i0:i1)=j(:,i0:i1)+ct(:,1:n)
                        if (present(rho)) rho(i0:i1)=rho(i0:i1)+diapam(1:n)
                    end if
                case ('spindens')
                    call contract_block(n, 1)
                    !$omp target update from(ct(:,1:n))
                    !$omp target update from(diapam(1:n)) if(present(rho))
                    j(:,i0:i1)=ct(:,1:n)
                    if (present(rho)) rho(i0:i1)=diapam(1:n)
                    call contract_block(n, 2)
                    !$omp target update from(ct(:,1:n))
                    !$omp target update from(diapam(1:n)) if(present(rho))
                    j(:,i0:i1)=j(:,i0:i1)-ct(:,1:n)
                    if (present(rho)) rho(i0:i1)=rho(i0:i1)-diapam(1:n)
                case default
                    call msg_error('ctensor_offload(): unknown spin case ' // trim(op))
                    stop
            end select
        end do
    end subroutine

    ! the vector of the diamagnetic term at the points of the block: r/2 for
    ! a uniform field, r_K/r_K^3 for the magnetic moment of a nucleus
    subroutine dia_vectors(n)
        integer(I4), intent(in) :: n

        integer(I4) :: ip

        do ip=1,n
            dia(:,ip)=dia_vector(rr(:,ip))
        end do
    end subroutine

    ! ctensor_offload for the CUDA back end: the spin case becomes a list
    ! of spins and signs, summed on the device
    subroutine ctensor_cuda(r, j, op, rho)
        real(DP), dimension(:,:), intent(in) :: r
        real(DP), dimension(:,:), intent(out) :: j
        character(*), intent(in) :: op
        real(DP), dimension(:), intent(out), optional :: rho

        integer(I4) :: i0, i1, n, npts, nterm, ierr, ipara, idia
        integer(I4) :: spin(2)
        real(DP) :: sgn(2)

        nterm=1
        spin=(/1, 2/)
        sgn=(/D1, D1/)
        select case (op)
            case ('alpha')
            case ('beta')
                spin(1)=2
            case ('total')
                if (settings%is_uhf) nterm=2
            case ('spindens')
                nterm=2
                sgn(2)=-D1
            case default
                call msg_error('ctensor_offload(): unknown spin case ' // trim(op))
                stop
        end select

        ipara=0
        idia=0
        if (settings%use_paramag) ipara=1
        if (settings%use_diamag) idia=1
        if (ipara == 0 .or. idia == 0) your_results_are_questionable=.true.

        npts=size(r,2)
        do i0=1,npts,npb
            n=min(npb, npts-i0+1)
            i1=i0+n-1
            rr(:,1:n)=r(:,i0:i1)
            call dia_vectors(n)
            if (present(rho)) then
                ierr=gimic_cuda_block(n, rr, dia, nterm, spin, sgn, ipara, idia, ct, rho(i0:i1))
            else
                ierr=gimic_cuda_block(n, rr, dia, nterm, spin, sgn, ipara, idia, ct)
            end if
            if (ierr /= 0) then
                call msg_error('ctensor_offload(): ' // trim(cuda_error()))
                stop 1
            end if
            j(:,i0:i1)=ct(:,1:n)
        end do
    end subroutine

!
! The current density in a fixed field, for following streamlines
! (tropicity_module). Available with the CUDA code and closed shells.
!
    function offload_streamlines() result(r)
        logical :: r

        r=active .and. backend == BACKEND_CUDA .and. .not.settings%is_uhf
    end function

    ! the largest number of points for current_offload
    function offload_block() result(n)
        integer(I4) :: n

        n=npb
    end function

    subroutine offload_set_field(bb)
        real(DP), dimension(3), intent(in) :: bb

        if (gimic_cuda_set_field(bb) /= 0) then
            call msg_error('offload_set_field(): ' // trim(cuda_error()))
            stop 1
        end if
        if (.not.settings%use_paramag .or. .not.settings%use_diamag) &
            your_results_are_questionable=.true.
    end subroutine

    ! jv(3,n): current density at the points r(3,n), n <= offload_block(),
    ! in the field of offload_set_field
    subroutine current_offload(n, r, jv)
        integer(I4), intent(in) :: n
        real(DP), dimension(3,n), intent(in) :: r
        real(DP), dimension(3,n), intent(out) :: jv

        integer(I4) :: ip, ipara, idia

        !$omp parallel do schedule(static)
        do ip=1,n
            dia(:,ip)=dia_vector(r(:,ip))
        end do
        !$omp end parallel do
        ipara=0
        idia=0
        if (settings%use_paramag) ipara=1
        if (settings%use_diamag) idia=1
        if (gimic_cuda_current(n, r, dia, ipara, idia, jv) /= 0) then
            call msg_error('current_offload(): ' // trim(cuda_error()))
            stop 1
        end if
    end subroutine

!
! C = A op(B) for the host build of the CUDA code (jtensor_cuda_host.c):
! A(m,k), and B(k,n) or, with transb, B(n,k) transposed.
!
    subroutine gimic_host_dgemm(transb, m, n, k, a, lda, b, ldb, c, ldc) &
            bind(C, name='gimic_host_dgemm')
        integer(c_int), value :: transb, m, n, k, lda, ldb, ldc
        real(c_double), intent(in) :: a(lda,*), b(ldb,*)
        real(c_double), intent(inout) :: c(ldc,*)

#ifdef HAVE_BLAS
        if (transb /= 0) then
            call dgemm('n', 't', m, n, k, D1, a, lda, b, ldb, D0, c, ldc)
        else
            call dgemm('n', 'n', m, n, k, D1, a, lda, b, ldb, D0, c, ldc)
        end if
#else
        integer(I4) :: i, jj, l

        !$omp parallel do private(i,l)
        do jj=1,n
            c(1:m,jj)=D0
            do l=1,k
                if (transb /= 0) then
                    do i=1,m
                        c(i,jj)=c(i,jj)+a(i,l)*b(jj,l)
                    end do
                else
                    do i=1,m
                        c(i,jj)=c(i,jj)+a(i,l)*b(l,jj)
                    end do
                end if
            end do
        end do
        !$omp end parallel do
#endif
    end subroutine

!
! Basis values, gradients and magnetic derivatives for np points
! (cgto_dr + mkdbop + dfdb + d2fdrdb, per point).
!
    subroutine eval_block(np)
        integer(I4), intent(in) :: np

        integer(I4) :: ip, c, i, jp, l, nc, pos, ia, idx
        integer(I4) :: n1, n2, n3
        real(DP) :: x, y, z, dx, dy, dz, r2, q, bfval, dbfval, p, v
        real(DP) :: g1, g2, g3, rx, ry, rz, b1, b2, b3
        real(DP) :: rp(0:MAX_L,3)
        logical :: use_giao

        use_giao=giao

        !$omp target teams distribute parallel do &
        !$omp&  private(c,i,jp,l,nc,pos,ia,idx,n1,n2,n3,x,y,z,dx,dy,dz,r2,q, &
        !$omp&          bfval,dbfval,p,v,g1,g2,g3,rx,ry,rz,b1,b2,b3,rp)
        do ip=1,np
            x=rr(1,ip)
            y=rr(2,ip)
            z=rr(3,ip)
            do c=1,nctr
                ia=ctr_atom(c)
                rx=at_coord(1,ia)
                ry=at_coord(2,ia)
                rz=at_coord(3,ia)
                dx=x-rx
                dy=y-ry
                dz=z-rz
                r2=dx*dx+dy*dy+dz*dz
                pos=ctr_pos(c)
                nc=ctr_ncomp(c)
                l=ctr_l(c)

                ! screening, as filter_screened
                if (sqrt(r2) > ctr_thrs(c)) then
                    do i=0,nc-1
                        bf(pos+i,ip)=D0
                        dr(pos+i,1,ip)=D0
                        dr(pos+i,2,ip)=D0
                        dr(pos+i,3,ip)=D0
                        if (use_giao) then
                            db(pos+i,ip,1)=D0
                            db(pos+i,ip,2)=D0
                            db(pos+i,ip,3)=D0
                            d2m(pos+i,1:9,ip)=D0
                        end if
                    end do
                    cycle
                end if

                ! radial part (cao2)
                bfval=D0
                dbfval=D0
                do jp=ctr_pf0(c),ctr_pf0(c)+ctr_npf(c)-1
                    q=pf_ncc(jp)*exp(-pf_xp(jp)*r2)
                    bfval=bfval+q
                    dbfval=dbfval+pf_xp(jp)*q
                end do

                rp(0,1)=D1
                rp(0,2)=D1
                rp(0,3)=D1
                do i=1,l
                    rp(i,1)=rp(i-1,1)*dx
                    rp(i,2)=rp(i-1,2)*dy
                    rp(i,3)=rp(i-1,3)*dz
                end do

                if (use_giao) then
                    ! mkdbop: r x R for this atom
                    b1=y*rz-z*ry
                    b2=z*rx-x*rz
                    b3=x*ry-y*rx
                end if

                do i=1,nc
                    idx=pos+i-1
                    n1=nlm(1,i,l)
                    n2=nlm(2,i,l)
                    n3=nlm(3,i,l)
                    p=rp(n1,1)*rp(n2,2)*rp(n3,3)
                    v=p*bfval
                    bf(idx,ip)=v
                    ! gradient, as cgto_dr
                    if (n1 > 0) then
                        q=rp(n1-1,1)*rp(n2,2)*rp(n3,3)
                        g1=n1*q*bfval-2.d0*dx*p*dbfval
                    else
                        g1=-2.d0*dx*p*dbfval
                    end if
                    if (n2 > 0) then
                        q=rp(n1,1)*rp(n2-1,2)*rp(n3,3)
                        g2=n2*q*bfval-2.d0*dy*p*dbfval
                    else
                        g2=-2.d0*dy*p*dbfval
                    end if
                    if (n3 > 0) then
                        q=rp(n1,1)*rp(n2,2)*rp(n3-1,3)
                        g3=n3*q*bfval-2.d0*dz*p*dbfval
                    else
                        g3=-2.d0*dz*p*dbfval
                    end if
                    dr(idx,1,ip)=g1
                    dr(idx,2,ip)=g2
                    dr(idx,3,ip)=g3
                    if (use_giao) then
                        ! dfdb
                        db(idx,ip,1)=b1*v
                        db(idx,ip,2)=b2*v
                        db(idx,ip,3)=b3*v
                        ! d2fdrdb
                        d2m(idx,1,ip)=g1*b1
                        d2m(idx,2,ip)=g2*b1+rz*v
                        d2m(idx,3,ip)=g3*b1-ry*v
                        d2m(idx,4,ip)=g1*b2-rz*v
                        d2m(idx,5,ip)=g2*b2
                        d2m(idx,6,ip)=g3*b2+rx*v
                        d2m(idx,7,ip)=g1*b3+ry*v
                        d2m(idx,8,ip)=g2*b3-rx*v
                        d2m(idx,9,ip)=g3*b3
                    end if
                end do
            end do
        end do
        !$omp end target teams distribute parallel do
    end subroutine

!
! y(1:nv,1:np) = a(1:nv,1:nv) x(1:nv,1:np) on the device. Plain kernel:
! consecutive threads take consecutive rows i, so a(i,k) is read coalesced
! and x(k,ip) is shared within a team. A vendor BLAS (cublasDgemm through
! use_device_addr) can replace this later.
!
    subroutine dev_gemm(a, x, y, np)
        real(DP), dimension(:,:), intent(in) :: a, x
        real(DP), dimension(:,:), intent(inout) :: y
        integer(I4), intent(in) :: np

        integer(I4) :: i, k, ip, n
        real(DP) :: s

        n=nv
        !$omp target teams distribute parallel do collapse(2) private(k,s)
        do ip=1,np
            do i=1,n
                s=D0
                do k=1,n
                    s=s+a(i,k)*x(k,ip)
                end do
                y(i,ip)=s
            end do
        end do
        !$omp end target teams distribute parallel do
    end subroutine

!
! contract_batch for the block: density products and per-point dots.
!
    subroutine contract_block(np, is)
        integer(I4), intent(in) :: np, is

        integer(I4) :: ip, i, b, m, k, n
        real(DP) :: s, ppd, p1, p2, dp1, dp2, dp3
        logical :: use_giao, use_para, use_dia

        n=nv
        use_giao=giao
        use_para=settings%use_paramag
        use_dia=settings%use_diamag
        if (.not.use_para) your_results_are_questionable=.true.
        if (.not.use_dia) your_results_are_questionable=.true.

        call dev_gemm(dmat0(:,:,is), bf, denbf, np)

        !$omp target teams distribute parallel do private(i,s)
        do ip=1,np
            s=D0
            do i=1,n
                s=s+denbf(i,ip)*bf(i,ip)
            end do
            diapam(ip)=s
        end do
        !$omp end target teams distribute parallel do

        do b=1,3
            call dev_gemm(pt(:,:,b,is), bf, pdbf, np)
            if (use_giao) call dev_gemm(dmat0(:,:,is), db(:,:,b), dendb, np)

            !$omp target teams distribute parallel do private(i,m,k,ppd,p1,p2)
            do ip=1,np
                do m=1,3
                    k=(b-1)*3+m
                    ppd=D0
                    p1=D0
                    p2=D0
                    do i=1,n
                        ppd=ppd+pdbf(i,ip)*dr(i,m,ip)
                    end do
                    if (use_giao) then
                        do i=1,n
                            p1=p1+dendb(i,ip)*dr(i,m,ip)
                            p2=p2+denbf(i,ip)*d2m(i,k,ip)
                        end do
                        ct(k,ip)=ZETA*ppd+ZETA*(-p1+p2)
                    else
                        ct(k,ip)=ZETA*ppd
                    end if
                end do
            end do
            !$omp end target teams distribute parallel do
        end do

        ! diamagnetic contribution, off-diagonal only (see contract_batch)
        !$omp target teams distribute parallel do private(dp1,dp2,dp3)
        do ip=1,np
            dp1=diapam(ip)*dia(1,ip)
            dp2=diapam(ip)*dia(2,ip)
            dp3=diapam(ip)*dia(3,ip)
            if (.not.use_para) ct(1:9,ip)=D0
            if (.not.use_dia) then
                dp1=D0
                dp2=D0
                dp3=D0
            end if
            ct(4,ip)=ct(4,ip)+dp3
            ct(7,ip)=ct(7,ip)-dp2
            ct(2,ip)=ct(2,ip)-dp3
            ct(8,ip)=ct(8,ip)+dp1
            ct(3,ip)=ct(3,ip)+dp2
            ct(6,ip)=ct(6,ip)-dp1
        end do
        !$omp end target teams distribute parallel do
    end subroutine

end module
