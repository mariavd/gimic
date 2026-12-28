!
! This is the actual work horse, calculates the current tensor
! for a particular spin case. The cost of calling jtensor twice is
! very small, since no exponentials have to be calculated.
!
module jtensor_class
    use globals_module
    use settings_module
    use basis_class
    use bfeval_class
    use dens_class
    use teletype_module
    implicit none

!    intrinsic dtime

    ! number of grid points contracted per matrix-matrix product
    integer(I4), parameter :: JT_BLOCK=64
    real(DP), dimension(3,3), parameter :: UNIT3 = reshape( &
        [D1, D0, D0, D0, D1, D0, D0, D0, D1], [3, 3])

    type jtensor_t
        private
        type(molecule_t), pointer :: mol
        type(dens_t), pointer :: xdens
        type(bfeval_t) :: basv
        ! scratch for contract(): the density matrices times the basis
        ! functions at one point
        real(DP), dimension(:), allocatable :: pdbf, denbf, dendb
        ! block scratch for ctensor_batch: basis functions and their
        ! derivatives for up to JT_BLOCK grid points side by side, so that
        ! the density matrices are applied with one matrix-matrix product
        ! per block instead of one matrix-vector product per point
        integer(I4) :: nv
        real(DP), dimension(:,:), allocatable :: bfm, denbfm, pdbfm, dendbm
        real(DP), dimension(:,:,:), allocatable :: drm, dbm, d2m
        ! Screening: only the basis functions whose value or gradient is
        ! non-zero somewhere in the block ("active") take part in the
        ! products. act(1:na) lists them; the slabs are compacted to those
        ! rows and dsub holds the corresponding sub-matrix of a density.
        integer(I4) :: na
        ! electron density of the spin case at the points of the last
        ! block that contract_batch worked on
        real(DP), dimension(JT_BLOCK) :: rhoblk
        integer(I4), dimension(:), allocatable :: act
        real(DP), dimension(:,:), allocatable :: dsub, psub
        ! xdens4c version 2 and xdens2c: the centre of each basis function
        real(DP), dimension(:,:), allocatable :: centre
        ! xdens2c with London orbitals: London factor times basis function,
        ! and a density matrix times that
        real(DP), dimension(:,:), allocatable :: lbfm, dlbfm
        ! xdensff: the complex basis functions u = ffur + i ffui and their
        ! gradients ffgr + i ffgi (the imaginary parts with London orbitals
        ! only), and w = P conj(u) = ffwr + i ffwi
        real(DP), dimension(:,:), allocatable :: ffur, ffui, ffwr, ffwi, fftmp
        real(DP), dimension(:,:,:), allocatable :: ffgr, ffgi
    end type

    public new_jtensor, del_jtensor, jtensor, get_jvector
    public ctensor, ctensor_batch, jvector, dia_vector
    public spin_kinetic_batch
    public jtensor_t, JT_BLOCK

    private
    integer(I4), parameter :: NOTIFICATION=1000
#ifdef HAVE_BLAS
    ! Explicit interfaces (assumed-size dummies, as in reference BLAS).
    interface
        function ddot(n, x, incx, y, incy)
            import :: DP
            integer, intent(in) :: n, incx, incy
            real(DP), intent(in) :: x(*), y(*)
            real(DP) :: ddot
        end function
        subroutine dgemv(trans, m, n, alpha, a, lda, x, incx, beta, y, incy)
            import :: DP
            character, intent(in) :: trans
            integer, intent(in) :: m, n, lda, incx, incy
            real(DP), intent(in) :: alpha, beta
            real(DP), intent(in) :: a(lda, *), x(*)
            real(DP), intent(inout) :: y(*)
        end subroutine
        subroutine dgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
            import :: DP
            character, intent(in) :: transa, transb
            integer, intent(in) :: m, n, k, lda, ldb, ldc
            real(DP), intent(in) :: alpha, beta
            real(DP), intent(in) :: a(lda, *), b(ldb, *)
            real(DP), intent(inout) :: c(ldc, *)
        end subroutine
    end interface
#endif

contains
    ! set up memory (once) for the different components
    subroutine new_jtensor(this, mol, xdens)
        type(jtensor_t) :: this
        type(molecule_t), target :: mol
        type(dens_t), target :: xdens
        integer(I4) ::  ncgto, nccgto

        ncgto=get_ncgto(mol)
        nccgto=get_nccgto(mol)

        this%mol=>mol
        this%xdens=>xdens
        call new_bfeval(this%basv, this%mol)

        ! intermediates
        allocate(this%denbf(ncgto))
        allocate(this%dendb(ncgto))
        allocate(this%pdbf(ncgto))

        ! block scratch (sizes mirror those in new_bfeval)
        this%nv=0
        this%na=0
        allocate(this%act(ncgto))
        allocate(this%dsub(ncgto,ncgto))
        allocate(this%psub(ncgto,ncgto))
        allocate(this%bfm(ncgto,JT_BLOCK))
        allocate(this%denbfm(ncgto,JT_BLOCK))
        allocate(this%pdbfm(ncgto,JT_BLOCK))
        allocate(this%drm(nccgto,3,JT_BLOCK))
        if (settings%use_giao) then
            allocate(this%dendbm(ncgto,JT_BLOCK))
            allocate(this%dbm(ncgto,JT_BLOCK,3))
            allocate(this%d2m(ncgto,9,JT_BLOCK))
        end if
        if (xdens%four_c_v2 .or. xdens%four_c_v3) then
            ! dbm: London factor times basis function
            allocate(this%dendbm(ncgto,JT_BLOCK))
            allocate(this%dbm(ncgto,JT_BLOCK,3))
            allocate(this%centre(3,ncgto))
            call function_centres(mol, this%centre)
        end if
        if (xdens%london2c) then
            allocate(this%lbfm(ncgto,JT_BLOCK))
            allocate(this%dlbfm(ncgto,JT_BLOCK))
            allocate(this%centre(3,ncgto))
            call function_centres(mol, this%centre)
        end if
        if (xdens%ff) then
            allocate(this%ffwr(ncgto,JT_BLOCK))
            allocate(this%ffwi(ncgto,JT_BLOCK))
            if (xdens%londonff) then
                allocate(this%ffur(ncgto,JT_BLOCK))
                allocate(this%ffui(ncgto,JT_BLOCK))
                allocate(this%fftmp(ncgto,JT_BLOCK))
                allocate(this%ffgr(ncgto,3,JT_BLOCK))
                allocate(this%ffgi(ncgto,3,JT_BLOCK))
                allocate(this%centre(3,ncgto))
                call function_centres(mol, this%centre)
            end if
        end if
    end subroutine

    ! the position of the atom of each Cartesian basis function
    subroutine function_centres(mol, centre)
        type(molecule_t), target :: mol
        real(DP), dimension(:,:), intent(out) :: centre

        integer(I4) :: i, j, n
        real(DP), dimension(3) :: coord
        type(atom_t), pointer :: atom
        type(basis_t), pointer :: basis

        n=0
        do i=1,get_natoms(mol)
            call get_atom(mol, i, atom)
            call get_coord(atom, coord)
            call get_basis(atom, basis)
            do j=1,get_ncgto(basis)
                n=n+1
                centre(:,n)=coord
            end do
        end do
    end subroutine

    subroutine del_jtensor(this)
        type(jtensor_t) :: this

        call del_bfeval(this%basv)
        deallocate(this%denbf)
        deallocate(this%pdbf)
        deallocate(this%dendb)
        deallocate(this%bfm, this%denbfm, this%pdbfm, this%drm)
        deallocate(this%act, this%dsub, this%psub)
        if (allocated(this%dendbm)) deallocate(this%dendbm, this%dbm)
        if (allocated(this%d2m)) deallocate(this%d2m)
        if (allocated(this%centre)) deallocate(this%centre)
        if (allocated(this%lbfm)) deallocate(this%lbfm, this%dlbfm)
        if (allocated(this%ffwr)) deallocate(this%ffwr, this%ffwi)
        if (allocated(this%ffur)) then
            deallocate(this%ffur, this%ffui, this%fftmp, this%ffgr, this%ffgi)
        end if
    end subroutine

!
! Same as ctensor, for a batch of points r(3,npts) -> j(9,npts).
! Points are processed JT_BLOCK at a time; see contract_batch.
!
    subroutine ctensor_batch(this, r, j, op, rho)
        type(jtensor_t) :: this
        real(DP), dimension(:,:), intent(in) :: r
        real(DP), dimension(:,:), intent(out) :: j
        character(*) :: op
        ! the electron density at the points (for 'spindens' the spin
        ! density), a by-product of the diamagnetic term
        real(DP), dimension(:), intent(out), optional :: rho

        integer(I4) :: i0, i1, n, npts
        real(DP), dimension(9,JT_BLOCK) :: jt2

        npts=size(r,2)
        do i0=1,npts,JT_BLOCK
            n=min(JT_BLOCK, npts-i0+1)
            i1=i0+n-1
            call eval_basis_block(this, n, r(:,i0:i1))
            select case (op)
                case ('alpha')
                    call contract_batch(this, n, r(:,i0:i1), j(:,i0:i1), spin_a)
                    if (present(rho)) rho(i0:i1)=this%rhoblk(1:n)
                case ('beta')
                    if (settings%is_uhf) then
                        call contract_batch(this, n, r(:,i0:i1), j(:,i0:i1), spin_b)
                        if (present(rho)) rho(i0:i1)=this%rhoblk(1:n)
                    else
                        call msg_error('ctensor_batch(): &
                        &beta current requested, but not open-shell system!')
                        stop
                    end if
                case ('total')
                    call contract_batch(this, n, r(:,i0:i1), j(:,i0:i1), spin_a)
                    if (present(rho)) rho(i0:i1)=this%rhoblk(1:n)
                    if (settings%is_uhf) then
                        call contract_batch(this, n, r(:,i0:i1), jt2(:,1:n), spin_b)
                        j(:,i0:i1)=j(:,i0:i1)+jt2(:,1:n)
                        if (present(rho)) rho(i0:i1)=rho(i0:i1)+this%rhoblk(1:n)
                    end if
                case ('spindens')
                    if (.not.settings%is_uhf) then
                        call msg_error('ctensor_batch(): &
                        &spindens requested, but not open-shell system!')
                        stop
                    end if
                    call contract_batch(this, n, r(:,i0:i1), j(:,i0:i1), spin_a)
                    if (present(rho)) rho(i0:i1)=this%rhoblk(1:n)
                    call contract_batch(this, n, r(:,i0:i1), jt2(:,1:n), spin_b)
                    j(:,i0:i1)=j(:,i0:i1)-jt2(:,1:n)
                    if (present(rho)) rho(i0:i1)=rho(i0:i1)-this%rhoblk(1:n)
                case default
                    call msg_error('ctensor_batch(): unknown spin case ''' &
                        // trim(op) // '''')
                    stop 1
            end select
        end do
    end subroutine

    ! The kinetic energy density of the spin density at the points r(3,npts),
    ! tau(i) = 1/2 sum_kl (Da - Db)_kl grad phi_k . grad phi_l, which
    ! integrates to <T>_alpha - <T>_beta (open shells; not for xdens4c).
    subroutine spin_kinetic_batch(this, r, tau)
        type(jtensor_t) :: this
        real(DP), dimension(:,:), intent(in) :: r
        real(DP), dimension(:), intent(out) :: tau

        integer(I4) :: i0, i1, n, npts, ip, m, na, spin
        real(DP) :: sgn
        logical :: screened
        real(DP), dimension(:,:), pointer :: aodens

        npts=size(r,2)
        tau=D0
        do i0=1,npts,JT_BLOCK
            n=min(JT_BLOCK, npts-i0+1)
            i1=i0+n-1
            call eval_basis_block(this, n, r(:,i0:i1))
            na=this%na
            screened = (this%na < this%nv)
            do spin=spin_a, spin_b, spin_b-spin_a
                sgn=0.5d0
                if (spin == spin_b) sgn=-0.5d0
                call get_dens(this%xdens, aodens, spin)
                if (screened) call gather_sub(this, aodens, this%dsub)
                do m=1,3
                    this%pdbfm(1:na,1:n)=this%drm(1:na,m,1:n)
                    if (screened) then
                        call dens_times(this, 'n', this%dsub, this%pdbfm, &
                            this%denbfm, n)
                    else
                        call dens_times(this, 'n', aodens, this%pdbfm, &
                            this%denbfm, n)
                    end if
                    do ip=1,n
                        tau(i0+ip-1)=tau(i0+ip-1)+sgn*dot_product( &
                            this%denbfm(1:na,ip), this%pdbfm(1:na,ip))
                    end do
                end do
            end do
        end do
    end subroutine

    ! evaluate basis functions and derivatives for n points into the
    ! block scratch arrays
    subroutine eval_basis_block(this, n, r)
        type(jtensor_t) :: this
        integer(I4), intent(in) :: n
        real(DP), dimension(:,:), intent(in) :: r

        integer(I4) :: ip, nv
        ! views of the arrays of this%basv, valid until its next evaluation
        real(DP), dimension(:), pointer :: bfvec
        real(DP), dimension(:,:), pointer :: drvec, dbvec, d2fvec

        do ip=1,n
            if (settings%use_giao) then
                call calc_basis(this%basv, r(:,ip), bfvec, drvec, dbvec, d2fvec)
            else
                call calc_basis(this%basv, r(:,ip), bfvec, drvec)
            end if
            nv=size(bfvec)
            this%nv=nv
            this%bfm(1:nv,ip)=bfvec
            this%drm(1:nv,:,ip)=drvec(1:nv,:)
            if (settings%use_giao) then
                this%dbm(1:nv,ip,:)=dbvec(1:nv,:)
                this%d2m(1:nv,:,ip)=d2fvec(1:nv,:)
            end if
        end do
        call compact_block(this, n)
    end subroutine

    ! find the functions with a non-zero value or gradient anywhere in the
    ! block and move their rows to the front of the slabs (act is increasing,
    ! so this is safe in place). The GIAO slabs are built from value and
    ! gradient, so they vanish on the same rows.
    subroutine compact_block(this, n)
        type(jtensor_t) :: this
        integer(I4), intent(in) :: n

        integer(I4) :: i, k, na, nv

        nv=this%nv
        na=0
        do i=1,nv
            if (any(this%bfm(i,1:n) /= D0) .or. any(this%drm(i,:,1:n) /= D0)) then
                na=na+1
                this%act(na)=i
            end if
        end do
        this%na=na
        if (na == nv) return

        do k=1,na
            i=this%act(k)
            if (i == k) cycle
            this%bfm(k,1:n)=this%bfm(i,1:n)
            this%drm(k,:,1:n)=this%drm(i,:,1:n)
            if (settings%use_giao) then
                this%dbm(k,1:n,:)=this%dbm(i,1:n,:)
                this%d2m(k,:,1:n)=this%d2m(i,:,1:n)
            end if
        end do
    end subroutine

    ! sub(1:na,1:na) = d(act,act)
    subroutine gather_sub(this, d, sub)
        type(jtensor_t) :: this
        real(DP), dimension(:,:), intent(in) :: d
        real(DP), dimension(:,:), intent(out) :: sub

        integer(I4) :: k, l, jl

        do l=1,this%na
            jl=this%act(l)
            do k=1,this%na
                sub(k,l)=d(this%act(k),jl)
            end do
        end do
    end subroutine

    ! y(1:na,1:n) = op(d) x(1:na,1:n) over the active functions, where
    ! d is the density matrix restricted to them (dsub, or the full matrix
    ! when nothing is screened)
    subroutine dens_times(this, trans, d, x, y, n)
        type(jtensor_t) :: this
        character, intent(in) :: trans
        real(DP), dimension(:,:), intent(in) :: d, x
        real(DP), dimension(:,:), intent(inout) :: y
        integer(I4), intent(in) :: n

        integer(I4) :: na

        na=this%na
#ifdef HAVE_BLAS
        call dgemm(trans, 'n', na, n, na, 1.0d0, d, size(d,1), &
            x, size(x,1), 0.0d0, y, size(y,1))
#else
        if (trans == 't') then
            y(1:na,1:n)=matmul(transpose(d(1:na,1:na)), x(1:na,1:n))
        else
            y(1:na,1:n)=matmul(d(1:na,1:na), x(1:na,1:n))
        end if
#endif
    end subroutine

!
! Batched version of contract(): the same contractions for n points at
! once. The three density-matrix products, which dominate the cost, become
! matrix-matrix products so that each density matrix is read once per
! block rather than once per point. Results equal contract() up to
! summation order.
!
    subroutine contract_batch(this, n, r, ct, spin)
        type(jtensor_t) :: this
        integer(I4), intent(in) :: n
        real(DP), dimension(:,:), intent(in) :: r
        real(DP), dimension(:,:), intent(out) :: ct
        integer(I4), intent(in) :: spin

        integer(I4) :: b, m, k, ip, nv
        logical :: screened
        real(DP) :: prsp1, prsp2, ppd
        real(DP), dimension(JT_BLOCK) :: diapam
        real(DP), dimension(3,JT_BLOCK) :: dpd, dia
        ! views of the density matrices of this%xdens
        real(DP), dimension(:,:), pointer :: aodens, pdens

        if (this%xdens%four_c) then
            call contract_batch_4c(this, n, r, ct)
            return
        end if
        if (this%xdens%ff) then
            call contract_batch_ff(this, n, r, ct)
            return
        end if
        if (this%xdens%two_c_v2) then
            call contract_batch_2c_open(this, n, r, ct)
            return
        end if

        nv=this%na
        screened = (this%na < this%nv)
        do ip=1,n
            dia(:,ip)=dia_vector(r(:,ip))
        end do
        call get_dens(this%xdens, aodens, spin)
        if (screened) then
            call gather_sub(this, aodens, this%dsub)
            call dens_times(this, 'n', this%dsub, this%bfm, this%denbfm, n)
        else
            call dens_times(this, 'n', aodens, this%bfm, this%denbfm, n)
        end if
        do ip=1,n
            diapam(ip)=dot_product(this%denbfm(1:nv,ip), this%bfm(1:nv,ip))
        end do
        this%rhoblk(1:n)=diapam(1:n)

        do b=1,3 ! dB <x,y,z>
            if (settings%use_giao) then
                if (screened) then
                    call dens_times(this, 'n', this%dsub, this%dbm(:,:,b), this%dendbm, n)
                else
                    call dens_times(this, 'n', aodens, this%dbm(:,:,b), this%dendbm, n)
                end if
            end if
            call get_pdens(this%xdens, b, pdens, spin)
            if (screened) then
                call gather_sub(this, pdens, this%psub)
                call dens_times(this, 't', this%psub, this%bfm, this%pdbfm, n)
            else
                call dens_times(this, 't', pdens, this%bfm, this%pdbfm, n)
            end if
            do ip=1,n
                dpd(b,ip)=diapam(ip)*dia(b,ip) ! diamag. contr. to J
                do m=1,3 ! dm <x,y,z>
                    k=(b-1)*3+m
                    ppd=dot_product(this%pdbfm(1:nv,ip), this%drm(1:nv,m,ip))
                    ct(k,ip)=ZETA*ppd
                    if (settings%use_giao) then
                        prsp1=-dot_product(this%dendbm(1:nv,ip), this%drm(1:nv,m,ip)) ! (-i)**2=-1
                        prsp2=dot_product(this%denbfm(1:nv,ip), this%d2m(1:nv,k,ip))
                        ct(k,ip)=ct(k,ip)+ZETA*(prsp1+prsp2)
                    end if
                end do
            end do
        end do

        ! annihilate paramagnetic contribution
        if (.not.settings%use_paramag) then
            ct(:,1:n)=D0
            your_results_are_questionable = .true.
        end if
        ! annihilate diamagnetic  contribution
        if (.not.settings%use_diamag) then
            dpd=D0
            your_results_are_questionable = .true.
        end if

        ! the diamagnetic probability density only contributes off-diagonal;
        ! ct(m,b) is stored at ct(m+3*(b-1)), as in contract()
        do ip=1,n
            ct(4,ip)=ct(4,ip)+dpd(3,ip) ! (1,2)
            ct(7,ip)=ct(7,ip)-dpd(2,ip) ! (1,3)
            ct(2,ip)=ct(2,ip)-dpd(3,ip) ! (2,1)
            ct(8,ip)=ct(8,ip)+dpd(1,ip) ! (2,3)
            ct(3,ip)=ct(3,ip)+dpd(2,ip) ! (3,1)
            ct(6,ip)=ct(6,ip)-dpd(1,ip) ! (3,2)
        end do

        if (this%xdens%two_c) then
            if (settings%xdens2c_current == 'spin') ct(:,1:n)=D0
            if (settings%xdens2c_current /= 'orbital') then
                call add_spin_current(this, n, ct)
                if (this%xdens%london2c) then
                    call add_spin_london(this, n, r, this%xdens%s2c0, &
                        UNIT3, ct)
                end if
            end if
        end if
    end subroutine

!
! contract_batch for xdens2c of an open shell (format version 2 of
! doc/two-component-density-format.md). The matrices of the response hold
! the part of the current that was asked for, see read_dens2c. The terms
! with the unperturbed density (the diamagnetic one and those of London
! orbitals) are those of contract_batch and add_spin_london, taken for each
! determinant i with its matrices and added to column b of the tensor with
! the weights w(b,i,c) of the field direction c.
!
    subroutine contract_batch_2c_open(this, n, r, ct)
        type(jtensor_t) :: this
        integer(I4), intent(in) :: n
        real(DP), dimension(:,:), intent(in) :: r
        real(DP), dimension(:,:), intent(out) :: ct

        integer(I4) :: b, c, i, m, k, ip, nv
        logical :: orbital, spin
        real(DP) :: diapam
        real(DP), dimension(3) :: dia
        real(DP), dimension(9,JT_BLOCK) :: tb
        real(DP), dimension(:,:), pointer :: p

        nv=this%na
        orbital = (settings%xdens2c_current /= 'spin')
        spin = (settings%xdens2c_current /= 'orbital')
        ct(:,1:n)=D0

        ! the density of the average of the determinants
        p=>this%xdens%da(:,:,0)
        call times('n', p, this%bfm, this%denbfm)
        do ip=1,n
            this%rhoblk(ip)=dot_product(this%denbfm(1:nv,ip), this%bfm(1:nv,ip))
        end do

        if (orbital) then
            do b=1,3
                p=>this%xdens%da(:,:,b)
                call times('t', p, this%bfm, this%pdbfm)
                do ip=1,n
                    do m=1,3
                        k=(b-1)*3+m
                        ct(k,ip)=ZETA*dot_product(this%pdbfm(1:nv,ip), &
                            this%drm(1:nv,m,ip))
                    end do
                end do
            end do
        end if
        if (spin) call add_spin_current(this, n, ct)
        if (this%xdens%curie_only2c) return

        do i=1,3
            if (orbital) then
                p=>this%xdens%p2c0(:,:,0,i)
                call times('n', p, this%bfm, this%denbfm)
                tb(:,1:n)=D0
                if (settings%use_giao) then
                    do c=1,3
                        call times('n', p, this%dbm(:,:,c), this%dendbm)
                        do ip=1,n
                            do m=1,3
                                k=(c-1)*3+m
                                tb(k,ip)=ZETA*(-dot_product( &
                                    this%dendbm(1:nv,ip), this%drm(1:nv,m,ip)) &
                                    +dot_product(this%denbfm(1:nv,ip), &
                                    this%d2m(1:nv,k,ip)))
                            end do
                        end do
                    end do
                end if
                do ip=1,n
                    ! the diamagnetic term, as in contract_batch
                    diapam=dot_product(this%denbfm(1:nv,ip), this%bfm(1:nv,ip))
                    dia=diapam*dia_vector(r(:,ip))
                    tb(4,ip)=tb(4,ip)+dia(3)
                    tb(7,ip)=tb(7,ip)-dia(2)
                    tb(2,ip)=tb(2,ip)-dia(3)
                    tb(8,ip)=tb(8,ip)+dia(1)
                    tb(3,ip)=tb(3,ip)+dia(2)
                    tb(6,ip)=tb(6,ip)-dia(1)
                    do b=1,3
                        do c=1,3
                            ct(3*b-2:3*b,ip)=ct(3*b-2:3*b,ip)+ &
                                this%xdens%w2c(b,i,c)*tb(3*c-2:3*c,ip)
                        end do
                    end do
                end do
            end if
            if (spin .and. this%xdens%london2c) then
                call add_spin_london(this, n, r, &
                    this%xdens%p2c0(:,:,1:3,i), this%xdens%w2c(:,i,:), ct)
            end if
        end do

    contains
        subroutine times(trans, d, x, y)
            character, intent(in) :: trans
            real(DP), dimension(:,:), intent(in) :: d, x
            real(DP), dimension(:,:), intent(inout) :: y

            if (this%na < this%nv) then
                call gather_sub(this, d, this%psub)
                call dens_times(this, trans, this%psub, x, y, n)
            else
                call dens_times(this, trans, d, x, y, n)
            end if
        end subroutine
    end subroutine

!
! xdensff (experimental, doc/finite-field-density-format.md): the current
! density in the finite magnetic field B of the density matrix P^0 of a
! calculation in that field,
!
!   j = Im sum_kl P^0_kl u_l* grad u_k + n A + 1/2 curl s,
!   A = 1/2 B x (r - G),   n = sum_kl P^0_kl u_k u_l*,
!
! with the spin density s_q = sum_kl P^q_kl u_k u_l* if the file has the
! spin matrices. The basis functions are u_k = chi_k for a common gauge
! origin G and the London orbitals u_k = chi_k exp(-i/2 [B x (R_k - G)].r)
! otherwise. With w^q = P^q conj(u),
!
!   n = Re u.w^0,   Im sum P^0 u* grad u = Im grad u . w^0,
!   d_m s_q = 2 Re d_m u . w^q.
!
! Nothing is linear in B here. The rest of the program contracts a tensor
! with the direction of the field, so the tensor returned is
! T_ab = j_a B_b / B^2: its contraction is j/|B|, the current per unit
! field at this field strength.
!
    subroutine contract_batch_ff(this, n, r, ct)
        type(jtensor_t) :: this
        integer(I4), intent(in) :: n
        real(DP), dimension(:,:), intent(in) :: r
        real(DP), dimension(:,:), intent(out) :: ct

        integer(I4) :: q, m, k, ip, nv
        logical :: london, orbital, spin
        real(DP) :: theta, c, s, b2
        real(DP), dimension(3) :: field, gauge, kv, a
        real(DP), dimension(3,JT_BLOCK) :: jv
        ! ds(m,q) = d_m s_q
        real(DP), dimension(3,3) :: ds

        nv=this%na
        london=this%xdens%londonff
        field=this%xdens%ff_field
        gauge=this%xdens%ff_gauge
        b2=sum(field**2)
        orbital=(settings%xdensff_current /= 'spin')
        spin=(settings%xdensff_current /= 'orbital' .and. this%xdens%nff == 4)

        if (london) then
            do ip=1,n
                do k=1,nv
                    ! the wave vector of the London orbital
                    kv=DP50*cross(field, this%centre(:,this%act(k))-gauge)
                    theta=dot_product(kv, r(:,ip))
                    c=cos(theta)
                    s=sin(theta)
                    this%ffur(k,ip)=c*this%bfm(k,ip)
                    this%ffui(k,ip)=-s*this%bfm(k,ip)
                    ! grad u = exp(-i theta) (grad chi - i k chi)
                    this%ffgr(k,:,ip)=c*this%drm(k,:,ip)-s*kv*this%bfm(k,ip)
                    this%ffgi(k,:,ip)=-s*this%drm(k,:,ip)-c*kv*this%bfm(k,ip)
                end do
            end do
        end if

        jv(:,1:n)=D0
        do q=0,this%xdens%nff-1
            if (q > 0 .and. .not.spin) exit
            ! w = P conj(u)
            if (london) then
                call times(this%xdens%ffre(:,:,q), this%ffur, this%ffwr)
                call times(this%xdens%ffim(:,:,q), this%ffui, this%fftmp)
                this%ffwr(1:nv,1:n)=this%ffwr(1:nv,1:n)+this%fftmp(1:nv,1:n)
                call times(this%xdens%ffim(:,:,q), this%ffur, this%ffwi)
                call times(this%xdens%ffre(:,:,q), this%ffui, this%fftmp)
                this%ffwi(1:nv,1:n)=this%ffwi(1:nv,1:n)-this%fftmp(1:nv,1:n)
            else
                call times(this%xdens%ffre(:,:,q), this%bfm, this%ffwr)
                call times(this%xdens%ffim(:,:,q), this%bfm, this%ffwi)
            end if
            do ip=1,n
                if (q == 0) then
                    if (london) then
                        this%rhoblk(ip)= &
                            dot_product(this%ffur(1:nv,ip), this%ffwr(1:nv,ip)) &
                            -dot_product(this%ffui(1:nv,ip), this%ffwi(1:nv,ip))
                    else
                        this%rhoblk(ip)= &
                            dot_product(this%bfm(1:nv,ip), this%ffwr(1:nv,ip))
                    end if
                    if (.not.orbital) cycle
                    a=DP50*cross(field, r(:,ip)-gauge)
                    do m=1,3
                        ! Im grad u . w
                        jv(m,ip)=dot_product(this%drm(1:nv,m,ip), this%ffwi(1:nv,ip))
                        if (london) then
                            jv(m,ip)= &
                                dot_product(this%ffgr(1:nv,m,ip), this%ffwi(1:nv,ip)) &
                                +dot_product(this%ffgi(1:nv,m,ip), this%ffwr(1:nv,ip))
                        end if
                    end do
                    jv(:,ip)=jv(:,ip)+this%rhoblk(ip)*a
                else
                    do m=1,3
                        ! 2 Re grad u . w
                        if (london) then
                            ds(m,q)=D2*( &
                                dot_product(this%ffgr(1:nv,m,ip), this%ffwr(1:nv,ip)) &
                                -dot_product(this%ffgi(1:nv,m,ip), this%ffwi(1:nv,ip)))
                        else
                            ds(m,q)=D2*dot_product(this%drm(1:nv,m,ip), &
                                this%ffwr(1:nv,ip))
                        end if
                    end do
                    ! 1/2 curl s, the part of the spin component q
                    select case (q)
                    case (1)
                        jv(2,ip)=jv(2,ip)+DP50*ds(3,1)
                        jv(3,ip)=jv(3,ip)-DP50*ds(2,1)
                    case (2)
                        jv(3,ip)=jv(3,ip)+DP50*ds(1,2)
                        jv(1,ip)=jv(1,ip)-DP50*ds(3,2)
                    case (3)
                        jv(1,ip)=jv(1,ip)+DP50*ds(2,3)
                        jv(2,ip)=jv(2,ip)-DP50*ds(1,3)
                    end select
                end if
            end do
        end do

        do ip=1,n
            do k=1,3      ! component of the field
                ct(3*(k-1)+1:3*k,ip)=jv(:,ip)*field(k)/b2
            end do
        end do

    contains
        ! y = d x over the active functions
        subroutine times(d, x, y)
            real(DP), dimension(:,:), intent(in) :: d, x
            real(DP), dimension(:,:), intent(inout) :: y

            if (this%na < this%nv) then
                call gather_sub(this, d, this%psub)
                call dens_times(this, 'n', this%psub, x, y, n)
            else
                call dens_times(this, 'n', d, x, y, n)
            end if
        end subroutine

        pure function cross(p, v) result(w)
            real(DP), dimension(3), intent(in) :: p, v
            real(DP), dimension(3) :: w

            w(1)=p(2)*v(3)-p(3)*v(2)
            w(2)=p(3)*v(1)-p(1)*v(3)
            w(3)=p(1)*v(2)-p(2)*v(1)
        end function
    end subroutine

!
! xdens2c (experimental): add the spin part of the Pauli current, half the
! curl of the first-order spin density s_{n,b},
!
!   T_ab += 1/2 eps_amn d_m s_{n,b},
!
! see doc/two-component-density-format.md. With S = Re dP^n/dB_b (symmetric)
! and y = S phi, half the gradient of phi S phi is sum_k y_k d_m phi_k.
! London orbitals add, with M = Im P^n (antisymmetric), f_k = (r x R_k)_b,
! y = M phi and z = M (f phi),
!
!   s_{n,b} += - sum_k f_k phi_k y_k,
!   d_m s_{n,b} += sum_k z_k d_m phi_k - sum_k y_k f_k d_m phi_k
!                  - (e_m x sum_k y_k phi_k R_k)_b.
!
    subroutine add_spin_current(this, n, ct)
        type(jtensor_t) :: this
        integer(I4), intent(in) :: n
        real(DP), dimension(:,:), intent(inout) :: ct

        integer(I4) :: b, q, m, ip, nv
        real(DP), dimension(3) :: w

        nv=this%na
        do q=1,3
            do b=1,3
                call times(this%xdens%s2c(:,:,q,b), this%bfm, this%pdbfm)
                do ip=1,n
                    do m=1,3
                        w(m)=dot_product(this%pdbfm(1:nv,ip), this%drm(1:nv,m,ip))
                    end do
                    call add_4c_term(ct(3*(b-1)+1:3*b,ip), q, w)
                end do
            end do
        end do

    contains
        ! y = d x over the active functions
        subroutine times(d, x, y)
            real(DP), dimension(:,:), intent(in) :: d, x
            real(DP), dimension(:,:), intent(inout) :: y

            if (this%na < this%nv) then
                call gather_sub(this, d, this%psub)
                call dens_times(this, 'n', this%psub, x, y, n)
            else
                call dens_times(this, 'n', d, x, y, n)
            end if
        end subroutine
    end subroutine

!
! The terms of the spin current that London orbitals add, see
! add_spin_current. s0(:,:,q) holds Im P^q for q = x, y, z. The terms for
! the field direction c enter column b of the tensor with the weight
! wt(b,c): the unit matrix for closed shells, one determinant's share for
! open shells (format version 2).
!
    subroutine add_spin_london(this, n, r, s0, wt, ct)
        type(jtensor_t) :: this
        integer(I4), intent(in) :: n
        real(DP), dimension(:,:), intent(in) :: r
        real(DP), dimension(:,:,:), intent(in) :: s0
        real(DP), dimension(3,3), intent(in) :: wt
        real(DP), dimension(:,:), intent(inout) :: ct

        integer(I4) :: b, c, q, m, k, ip, nv
        real(DP), dimension(3) :: w, v
        ! f(k,c) = (r x R_k)_c
        real(DP), dimension(this%na,3) :: f

        nv=this%na
        do q=1,3
            call times(s0(:,:,q), this%bfm, this%pdbfm)
            do c=1,3
                do ip=1,n
                    call london_factors(this, r(:,ip), f)
                    this%lbfm(1:nv,ip)=f(:,c)*this%bfm(1:nv,ip)
                end do
                call times(s0(:,:,q), this%lbfm, this%dlbfm)
                do ip=1,n
                    call london_factors(this, r(:,ip), f)
                    v=D0
                    do k=1,nv
                        v=v+this%pdbfm(k,ip)*this%bfm(k,ip)* &
                            this%centre(:,this%act(k))
                    end do
                    do m=1,3
                        w(m)=sum((this%dlbfm(1:nv,ip)- &
                            this%pdbfm(1:nv,ip)*f(:,c))*this%drm(1:nv,m,ip))
                    end do
                    ! minus (e_m x v)_c
                    select case (c)
                    case (1)
                        w(2)=w(2)-v(3)
                        w(3)=w(3)+v(2)
                    case (2)
                        w(1)=w(1)+v(3)
                        w(3)=w(3)-v(1)
                    case (3)
                        w(1)=w(1)-v(2)
                        w(2)=w(2)+v(1)
                    end select
                    do b=1,3
                        if (wt(b,c) == D0) cycle
                        call add_4c_term(ct(3*(b-1)+1:3*b,ip), q, &
                            DP50*wt(b,c)*w)
                    end do
                end do
            end do
        end do

    contains
        ! y = d x over the active functions
        subroutine times(d, x, y)
            real(DP), dimension(:,:), intent(in) :: d, x
            real(DP), dimension(:,:), intent(inout) :: y

            if (this%na < this%nv) then
                call gather_sub(this, d, this%psub)
                call dens_times(this, 'n', this%psub, x, y, n)
            else
                call dens_times(this, 'n', d, x, y, n)
            end if
        end subroutine
    end subroutine

!
! contract_batch for xdens4c (experimental): the current density tensor
! from four-component first-order densities, equation (1) of
! doc/four-component-density-format.md,
!
!   T_ab = sum_kl A^b_kl phi_l d_a phi_k
!        + eps_amn sum_kl B^{b,n}_kl phi_l d_m phi_k,
!
! in GIMIC's convention (minus the charge current, contracted with +B).
! There is no factor, no diamagnetic term and no GIAO term. Version 2 of
! the format adds the terms of a field-dependent basis, see add_4c_v2.
!
    subroutine contract_batch_4c(this, n, r, ct)
        type(jtensor_t) :: this
        integer(I4), intent(in) :: n
        real(DP), dimension(:,:), intent(in) :: r
        real(DP), dimension(:,:), intent(out) :: ct

        integer(I4) :: b, q, m, ip, nv
        logical :: screened
        real(DP), dimension(3) :: w
        real(DP), dimension(:,:), pointer :: s

        nv=this%na
        screened = (this%na < this%nv)
        ct(:,1:n)=D0
        this%rhoblk(1:n)=D0
        do b=1,3
            do q=0,3
                s=>this%xdens%s4c(:,:,q,b)
                ! y_k = sum_l M_kl phi_l
                if (screened) then
                    call gather_sub(this, s, this%psub)
                    call dens_times(this, 'n', this%psub, this%bfm, this%pdbfm, n)
                else
                    call dens_times(this, 'n', s, this%bfm, this%pdbfm, n)
                end if
                do ip=1,n
                    do m=1,3
                        w(m)=dot_product(this%pdbfm(1:nv,ip), this%drm(1:nv,m,ip))
                    end do
                    call add_4c_term(ct(3*(b-1)+1:3*b,ip), q, w)
                end do
            end do
        end do
        if (this%xdens%four_c_v2 .or. &
            (this%xdens%nuc4c .and. this%xdens%rmb4c)) then
            call add_4c_v2(this, n, r, this%xdens%s4c0, UNIT3, ct)
        else if (this%xdens%four_c_v3 .and. &
            .not.this%xdens%curie_only4c) then
            ! open shells: the unperturbed density of each determinant
            ! with its own weights, see doc/four-component-density-format.md
            do b=1,3
                call add_4c_v2(this, n, r, this%xdens%s4c0r(:,:,:,b), &
                    this%xdens%w4c(:,b,:), ct)
            end do
        end if
    end subroutine

!
! The terms of equation (2) of doc/four-component-density-format.md that
! contain the unperturbed density: London orbitals (lambda) and restricted
! magnetic balance (mu). With M = N or S^n and y_k = sum_l M_kl phi_l,
!
!   w_m = 1/2 sum_kl M_kl { lambda [(R_l - R_k) x r]_b phi_l d_m phi_k
!                           + mu (e_b x rho_k)_m phi_l phi_k }
!
! where rho_k = r - R_k with London orbitals and r - G without. N adds w_a
! to T_ab and S^n subtracts eps_amn w_m.
!
! For the moment of a nucleus at R_K (format version 4) the vector
! potential 1/2 e_b x rho_k of the field becomes e_b x r_K / r_K^3 with
! r_K = r - R_K, the same for all basis functions, and lambda = 0.
!
! s0(:,:,1:4) holds N, S^x, S^y, S^z. The terms for the field direction c
! enter column b of the tensor with the weight wt(b,c): the unit matrix for
! closed shells, one determinant's share for open shells (format version 3).
!
    subroutine add_4c_v2(this, n, r, s0, wt, ct)
        type(jtensor_t) :: this
        integer(I4), intent(in) :: n
        real(DP), dimension(:,:), intent(in) :: r
        real(DP), dimension(:,:,:), intent(in), target :: s0
        real(DP), dimension(3,3), intent(in) :: wt
        real(DP), dimension(:,:), intent(inout) :: ct

        integer(I4) :: b, q, m, k, ip, nv
        logical :: screened, london, rmb, nuc
        real(DP) :: yf, rk2
        real(DP), dimension(3) :: rr, v, wb
        ! w(m,b) at each point; f(k,b) = (r x R_k)_b
        real(DP), dimension(3,3,JT_BLOCK) :: w
        real(DP), dimension(this%na,3) :: f
        real(DP), dimension(:,:), pointer :: s

        nv=this%na
        screened = (this%na < this%nv)
        london=this%xdens%london4c
        rmb=this%xdens%rmb4c
        nuc=this%xdens%nuc4c
        if (.not.london .and. .not.rmb) return

        if (london) then
            do ip=1,n
                call london_factors(this, r(:,ip), f)
                do b=1,3
                    this%dbm(1:nv,ip,b)=f(:,b)*this%bfm(1:nv,ip)
                end do
            end do
        end if

        do q=0,3
            s=>s0(:,:,q+1)
            w(:,:,1:n)=D0
            if (screened) then
                call gather_sub(this, s, this%psub)
                call dens_times(this, 'n', this%psub, this%bfm, this%pdbfm, n)
            else
                call dens_times(this, 'n', s, this%bfm, this%pdbfm, n)
            end if

            if (london) then
                ! -(r x R_l)_b phi_l d_m phi_k
                do b=1,3
                    if (screened) then
                        call dens_times(this, 'n', this%psub, &
                            this%dbm(:,:,b), this%dendbm, n)
                    else
                        call dens_times(this, 'n', s, this%dbm(:,:,b), &
                            this%dendbm, n)
                    end if
                    do ip=1,n
                        do m=1,3
                            w(m,b,ip)=-dot_product(this%dendbm(1:nv,ip), &
                                this%drm(1:nv,m,ip))
                        end do
                    end do
                end do
                ! +(r x R_k)_b phi_l d_m phi_k
                do ip=1,n
                    call london_factors(this, r(:,ip), f)
                    do b=1,3
                        do m=1,3
                            w(m,b,ip)=w(m,b,ip)+sum(this%pdbfm(1:nv,ip)* &
                                f(:,b)*this%drm(1:nv,m,ip))
                        end do
                    end do
                end do
            end if

            if (rmb) then
                do ip=1,n
                    ! v = sum_k y_k phi_k rho_k
                    v=D0
                    rr=r(:,ip)-this%xdens%gauge4c
                    if (nuc) then
                        ! 2 r_K / r_K^3; the factor 1/2 follows below
                        rk2=max(sum(rr**2), tiny(D1))
                        rr=D2*rr/(rk2*sqrt(rk2))
                    end if
                    do k=1,nv
                        yf=this%pdbfm(k,ip)*this%bfm(k,ip)
                        if (london) rr=r(:,ip)-this%centre(:,this%act(k))
                        v=v+yf*rr
                    end do
                    ! w(:,b) += e_b x v
                    w(2,1,ip)=w(2,1,ip)-v(3)
                    w(3,1,ip)=w(3,1,ip)+v(2)
                    w(3,2,ip)=w(3,2,ip)-v(1)
                    w(1,2,ip)=w(1,2,ip)+v(3)
                    w(1,3,ip)=w(1,3,ip)-v(2)
                    w(2,3,ip)=w(2,3,ip)+v(1)
                end do
            end if

            do ip=1,n
                do b=1,3
                    wb=matmul(w(:,:,ip), wt(b,:))
                    if (q == 0) then
                        call add_4c_term(ct(3*(b-1)+1:3*b,ip), q, DP50*wb)
                    else
                        call add_4c_term(ct(3*(b-1)+1:3*b,ip), q, -DP50*wb)
                    end if
                end do
            end do
        end do
    end subroutine

    ! f(k,b) = (r x R_k)_b for the active basis functions
    subroutine london_factors(this, r, f)
        type(jtensor_t), intent(in) :: this
        real(DP), dimension(3), intent(in) :: r
        real(DP), dimension(:,:), intent(out) :: f

        integer(I4) :: k
        real(DP), dimension(3) :: c

        do k=1,this%na
            c=this%centre(:,this%act(k))
            f(k,1)=r(2)*c(3)-r(3)*c(2)
            f(k,2)=r(3)*c(1)-r(1)*c(3)
            f(k,3)=r(1)*c(2)-r(2)*c(1)
        end do
    end subroutine

    ! the term of matrix q of one field component: w_m = sum_k y_k d_m phi_k
    ! goes into the current t as w (q=0) or eps_amn w_m with n=q
    pure subroutine add_4c_term(t, q, w)
        real(DP), dimension(3), intent(inout) :: t
        integer(I4), intent(in) :: q
        real(DP), dimension(3), intent(in) :: w

        select case (q)
        case (0)
            t=t+w
        case (1) ! n=x: T_y += w_z, T_z -= w_y
            t(2)=t(2)+w(3)
            t(3)=t(3)-w(2)
        case (2) ! n=y: T_z += w_x, T_x -= w_z
            t(3)=t(3)+w(1)
            t(1)=t(1)-w(3)
        case (3) ! n=z: T_x += w_y, T_y -= w_x
            t(1)=t(1)+w(2)
            t(2)=t(2)-w(1)
        end select
    end subroutine

    subroutine ctensor(this, r, j, op)
        type(jtensor_t) :: this
        real(DP), dimension(3), intent(in) :: r
        real(DP), dimension(9), intent(inout) :: j
        character(*) :: op

        real(DP), dimension(9) :: jt1, jt2

        select case (op)
            case ('alpha')
                call jtensor(this, r, j, spin_a)
            case ('beta')
                if (settings%is_uhf) then
                    call jtensor(this, r, j, spin_b)
                else
                    call msg_error('ctensor(): &
                    &beta current requested, but not open-shell system!')
                    stop
                end if
            case ('total')
                if (settings%is_uhf) then
                    call jtensor(this, r, jt1, spin_a)
                    call jtensor(this, r, jt2, spin_b)
                    j=jt1+jt2
                else
                    call jtensor(this, r, j, spin_a)
                end if
            case ('spindens')
                if (.not.settings%is_uhf) then
                    call msg_error('ctensor(): &
                    &spindens requested, but not open-shell system!')
                    stop
                end if
                call jtensor(this, r, jt1, spin_a)
                call jtensor(this, r, jt2, spin_b)
                j=jt1-jt2
            case default
                call msg_error('ctensor(): unknown spin case ''' &
                    // trim(op) // '''')
                stop 1
        end select
    end subroutine

    subroutine jtensor(this, r, j, spin)
        type(jtensor_t) :: this
        real(DP), dimension(:), intent(in) :: r
        real(DP), dimension(9), intent(inout) :: j
        integer(I4) :: spin


        ! views of the arrays of this%basv, valid until its next evaluation
        real(DP), dimension(:), pointer :: bfvec
        real(DP), dimension(:,:), pointer :: drvec, dbvec, d2fvec
        real(DP), dimension(3,1) :: r1
        real(DP), dimension(9,1) :: j1

        if (this%xdens%four_c) then
            r1(:,1)=r(1:3)
            call eval_basis_block(this, 1, r1)
            call contract_batch_4c(this, 1, r1, j1)
            j=j1(:,1)
            return
        end if

        if (this%xdens%two_c .or. this%xdens%ff) then
            r1(:,1)=r(1:3)
            call eval_basis_block(this, 1, r1)
            call contract_batch(this, 1, r1, j1, spin)
            j=j1(:,1)
            return
        end if

        if (settings%use_giao) then
            call calc_basis(this%basv, r, bfvec, drvec, dbvec, d2fvec)
            call contract(this, dia_vector(r), bfvec, drvec, j, spin, &
                dbvec, d2fvec)
        else
            call calc_basis(this%basv, r, bfvec, drvec)
            call contract(this, dia_vector(r), bfvec, drvec, j, spin)
        end if
    end subroutine

    ! The vector potential is A = a x v: v = r/2 for a uniform field B = a,
    ! r from the common gauge origin if one is set (xdens2c),
    ! and v = r_K/r_K^3 (r_K = r - R_K) for the magnetic moment of nucleus
    ! K, alpha^2 m = a. The diamagnetic current is the density times this.
    pure function dia_vector(r) result(v)
        real(DP), dimension(3), intent(in) :: r
        real(DP), dimension(3) :: v

        real(DP) :: d

        if (settings%nucleus == 0) then
            v=DP50*(r-settings%gauge_origin)
        else
            v=r-settings%nucleus_pos
            d=sqrt(sum(v**2))
            if (d > 1.d-10) then
                v=v/d**3
            else
                v=D0
            end if
        end if
    end function

    subroutine jvector(this, r, bb, jv, op)
        type(jtensor_t) :: this
        real(DP), dimension(3), intent(in) :: r
        real(DP), dimension(:), intent(in) :: bb
        real(DP), dimension(:), intent(out) :: jv
        character(*) :: op

        real(DP), dimension(9) :: j
        call ctensor(this, r, j, op)
        jv=matmul(reshape(j,(/3,3/)), bb)
    end subroutine

    subroutine get_jvector(pj, dj, bb, jv)
        real(DP), dimension(:), intent(in) :: pj, dj
        real(DP), dimension(:), intent(in) :: bb
        real(DP), dimension(:), intent(out) :: jv

        jv=matmul(reshape(pj+dj,(/3,3/)), bb)
    end subroutine

!
! Contract all contributions to J. This is where all the actual work is done.
!
    ! rho is the vector of the diamagnetic term (dia_vector), bfvec and
    ! drvec the basis functions and their gradient at the point, and with
    ! GIAOs dbvec and d2fvec their derivatives with respect to B
    subroutine contract(this, rho, bfvec, drvec, ct, spin, dbvec, d2fvec)
        type(jtensor_t) :: this
        real(DP), dimension(3), intent(in) :: rho
        real(DP), dimension(:), intent(in) :: bfvec
        real(DP), dimension(:,:), intent(in) :: drvec
        real(DP), dimension(3,3), intent(out) :: ct
        integer(I4), intent(in) :: spin
        real(DP), dimension(:,:), intent(in), optional :: dbvec, d2fvec

        integer(I4) :: b, m, k
#ifdef HAVE_BLAS
        integer(I4) :: vec_size
#endif
        real(DP) :: prsp1, prsp2       ! paramagnetic wavefunction response
        real(DP) :: ppd                ! paramagnetic probability density
        real(DP), dimension(3) :: dpd  ! diamagnetic probability density
        real(DP) :: diapam
        ! views of the density matrices of this%xdens
        real(DP), dimension(:,:), pointer :: aodens, pdens

        call get_dens(this%xdens, aodens, spin)
#ifdef HAVE_BLAS
        vec_size = size(bfvec)
        call dgemv('n', vec_size, vec_size, 1.0d0, aodens, vec_size, bfvec, 1, 0.0d0, this%denbf, 1)
        diapam = ddot(vec_size, this%denbf, 1, bfvec, 1)
#else
        ! D phi, as dgemv('n') above: D is not assumed to be symmetric
        this%denbf=matmul(aodens, bfvec)
        diapam=dot_product(this%denbf, bfvec)
#endif

        k=1
        do b=1,3! dB <x,y,z>
            ! get perturbed densities: x,y,z
            call get_pdens(this%xdens, b, pdens, spin)
#ifdef HAVE_BLAS
            call dgemv('t', vec_size, vec_size, 1.0d0, pdens, vec_size, bfvec, 1, 0.0d0, this%pdbf, 1)
#else
            this%pdbf=matmul(bfvec, pdens)
#endif
            if (settings%use_giao) then
#ifdef HAVE_BLAS
              call dgemv('n', vec_size, vec_size, 1.0d0, aodens, vec_size, dbvec(:,b), 1, 0.0d0, this%dendb, 1)
#else
              this%dendb=matmul(aodens, dbvec(:,b))
#endif
            end if
            dpd(b)=diapam*rho(b) ! diamag. contr. to J
            do m=1,3 !dm <x,y,z>

              ! we zero these out to avoid compiler warning us that these may be used uninitialized
              prsp1 = 0.0d0
              prsp2 = 0.0d0

              if (settings%use_giao) then
#ifdef HAVE_BLAS
                ! (-i)**2 = -1
                prsp1 = -ddot(vec_size, this%dendb, 1, drvec(:, m), 1)
                prsp2 = ddot(vec_size, this%denbf, 1, d2fvec(:, k), 1)
#else
                prsp1=-dot_product(this%dendb, drvec(:,m)) ! (-i)**2=-1
                prsp2=dot_product(this%denbf, d2fvec(:,k))
#endif
              end if
#ifdef HAVE_BLAS
              ppd = ddot(vec_size, this%pdbf, 1, drvec(:, m), 1)
#else
              ppd=dot_product(this%pdbf, drvec(:,m))
#endif
              ct(m,b)=ZETA*ppd
              if (settings%use_giao) ct(m,b)=ct(m,b)+ZETA*(prsp1+prsp2)
              k=k+1
            end do
        end do


! Calculate the total J tensor. The diamagnetic pobability density only
! contributes to the diagonal.

        ! annihilate paramagnetic contribution
        if (.not.settings%use_paramag) then
            ct=D0
            your_results_are_questionable = .true.
        end if
        ! annihilate diamagnetic  contribution
        if (.not.settings%use_diamag) then
            dpd=D0
            your_results_are_questionable = .true.
        end if

        ct(1,2)=ct(1,2)+dpd(3)
        ct(1,3)=ct(1,3)-dpd(2)
        ct(2,1)=ct(2,1)-dpd(3)
        ct(2,3)=ct(2,3)+dpd(1)
        ct(3,1)=ct(3,1)+dpd(2)
        ct(3,2)=ct(3,2)-dpd(1)

    end subroutine

end module
