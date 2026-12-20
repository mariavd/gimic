!
! The electron density of the unperturbed density matrix,
!
!   rho(r) = sum_ij D_ij chi_i(r) chi_j(r),
!
! for a batch of points. The basis functions are evaluated exactly as for
! the current density (bfeval: same contractions, normalisation, screening
! and spherical transformation), so rho belongs to the same density matrix
! and basis as the currents and as tr(D S).
!
! Points are processed ED_BLOCK at a time: the basis function values of
! the block are put side by side, the functions that vanish on the whole
! block are dropped, and D is applied with one matrix-matrix product.
!
! One edensity_t per thread.
!
module edensity_class
    use globals_module
    use settings_module
    use basis_class
    use bfeval_class
    implicit none

    type edensity_t
        private
        type(molecule_t), pointer :: mol
        type(bfeval_t) :: basv
        integer(I4) :: na
        integer(I4), dimension(:), allocatable :: act
        real(DP), dimension(:,:), allocatable :: bfm, dbm, dsub
    end type

    public edensity_t, new_edensity, del_edensity, edensity_batch, ED_BLOCK

    private

    integer(I4), parameter :: ED_BLOCK=64

#ifdef HAVE_BLAS
    interface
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

    subroutine new_edensity(this, mol)
        type(edensity_t) :: this
        type(molecule_t), target :: mol

        integer(I4) :: n

        this%mol=>mol
        call new_bfeval(this%basv, mol)
        n=get_ncgto(mol)
        allocate(this%act(n))
        allocate(this%bfm(n,ED_BLOCK), this%dbm(n,ED_BLOCK))
        allocate(this%dsub(n,n))
        this%na=0
    end subroutine

    subroutine del_edensity(this)
        type(edensity_t) :: this

        call del_bfeval(this%basv)
        deallocate(this%act, this%bfm, this%dbm, this%dsub)
        nullify(this%mol)
    end subroutine

    ! rho(p) for the points r(:,p), p=1..size(r,2), from the density
    ! matrix d (in the basis of bfeval, the spherical one if
    ! Advanced.spherical is on)
    subroutine edensity_batch(this, d, r, rho)
        type(edensity_t) :: this
        real(DP), dimension(:,:), intent(in) :: d
        real(DP), dimension(:,:), intent(in) :: r
        real(DP), dimension(:), intent(out) :: rho

        integer(I4) :: i0, n, ip, k, l, nv, na
        real(DP), dimension(:), pointer :: bf

        do i0=1,size(r,2),ED_BLOCK
            n=min(ED_BLOCK, size(r,2)-i0+1)

            nv=0
            do ip=1,n
                call bfeval(this%basv, r(:,i0+ip-1), bf)
                nv=size(bf)
                this%bfm(1:nv,ip)=bf
            end do

            ! the functions that are non-zero somewhere in the block, moved
            ! to the front (act is increasing, so this works in place)
            na=0
            do k=1,nv
                if (any(this%bfm(k,1:n) /= D0)) then
                    na=na+1
                    this%act(na)=k
                    if (k /= na) this%bfm(na,1:n)=this%bfm(k,1:n)
                end if
            end do
            this%na=na

            if (na == 0) then
                rho(i0:i0+n-1)=D0
                cycle
            end if

            do l=1,na
                do k=1,na
                    this%dsub(k,l)=d(this%act(k),this%act(l))
                end do
            end do

#ifdef HAVE_BLAS
            call dgemm('n', 'n', na, n, na, 1.0d0, this%dsub, &
                size(this%dsub,1), this%bfm, size(this%bfm,1), 0.0d0, &
                this%dbm, size(this%dbm,1))
#else
            this%dbm(1:na,1:n)=matmul(this%dsub(1:na,1:na), this%bfm(1:na,1:n))
#endif
            do ip=1,n
                rho(i0+ip-1)=dot_product(this%bfm(1:na,ip), this%dbm(1:na,ip))
            end do
        end do
    end subroutine

end module

! vim:et:sw=4:ts=4
