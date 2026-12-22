!
! Electron count check: N = tr(D S), with S the overlap matrix of the basis
! functions exactly as GIMIC builds them from the MOL file (same contraction
! order, angular momentum, component order and normalisation as bfeval).
!
! If the MOL file does not describe the basis the density matrix was
! computed in, for instance when the contraction blocks of an atom are not
! grouped by angular momentum and GIMIC assigns the wrong l to some of them,
! tr(D S) is no longer an integer. GIMIC would otherwise run on and give
! wrong currents and properties without any warning.
!

module overlap_module
    use globals_module
    use settings_module
    use teletype_module
    use basis_class
    use gtodefs_module
    use dens_class
    implicit none

    public electron_count, check_electron_count

    private

    ! A density that integrates to an integer to better than this is
    ! accepted. tr(D S) is exact up to the precision of the XDENS file
    ! (about 1d-10 for TURBOMOLE), while the misordered aug-cc-pVQZ basis
    ! of H2O2 that motivated the check is off by more than 1d-2.
    real(DP), parameter :: NEL_TOL = 1.d-4
    ! Skip primitive pairs whose Gaussian product prefactor is below
    ! exp(-SCREEN_EXP).
    real(DP), parameter :: SCREEN_EXP = 50.d0

contains

    ! Number of electrons in the density, tr(D S); alpha + beta for open
    ! shells.
    function electron_count(mol, xdens) result(nel)
        type(molecule_t), intent(in) :: mol
        type(dens_t), intent(in) :: xdens
        real(DP) :: nel

        real(DP), dimension(:,:), pointer :: da, db

        call get_dens(xdens, da)
        nel = trace_ds(mol, da)
        if (settings%is_uhf) then
            call get_dens(xdens, db, spin_b)
            nel = nel + trace_ds(mol, db)
        end if
    end function

    ! Compare tr(D S) with the nuclear charges. Stops if the electron count
    ! is not an integer, unless strict is false.
    subroutine check_electron_count(mol, xdens, strict)
        type(molecule_t), intent(in) :: mol
        type(dens_t), intent(in) :: xdens
        logical, intent(in) :: strict

        real(DP) :: nel, znuc, dev, nela, nelb
        real(DP), dimension(:,:), pointer :: dspin
        integer(I4) :: i, charge

        if (your_results_are_questionable) return

        nel = electron_count(mol, xdens)
        znuc = D0
        do i = 1, mol%natoms
            znuc = znuc + mol%atoms(i)%charge
        end do
        dev = nel - anint(nel)

        write(str_g, '(a,f16.8)') 'Electrons in the density, tr(DS):', nel
        call msg_out(str_g)
        call nl
        if (settings%is_uhf) then
            call get_dens(xdens, dspin)
            nela = trace_ds(mol, dspin)
            call get_dens(xdens, dspin, spin_b)
            nelb = trace_ds(mol, dspin)
            write(str_g, '(a,f16.8)') '   alpha:                        ', nela
            call msg_out(str_g)
            call nl
            write(str_g, '(a,f16.8)') '   beta:                         ', nelb
            call msg_out(str_g)
            call nl
            ! the sum can be whole when the two are not; densities taken
            ! from printed output hold each spin to about 1e-4 only
            if (abs(nela - anint(nela)) > 10.d0*NEL_TOL) dev = nela - anint(nela)
            if (abs(nelb - anint(nelb)) > 10.d0*NEL_TOL) dev = nelb - anint(nelb)
        end if
        write(str_g, '(a,f16.8)') 'Sum of nuclear charges in MOL:   ', znuc
        call msg_out(str_g)
        call nl

        if (abs(dev) > NEL_TOL) then
            call nl
            call msg_error('The density does not integrate to a whole &
                &number of electrons.')
            call nl
            call msg_out('The basis set in the MOL file is not the one the &
                &density matrix was computed in.')
            call nl
            call msg_out('The most likely cause is a MOL file whose &
                &contractions are not grouped by angular momentum:')
            call nl
            call msg_out('GIMIC reads all s shells of an atom first, then &
                &all p shells and so on, and assigns l by position.')
            call nl
            call msg_out('Basis sets with diffuse or polarisation &
                &functions appended at the end (aug-cc-pVXZ) are affected.')
            call nl
            call msg_out('See "Checking the basis set" in the documentation &
                &(doc/usage.rst).')
            call nl
            if (strict) then
                call msg_critical('Stopping. Set Advanced { &
                    &check_electrons=off } to run anyway.')
                call nl
                stop 1
            else
                call msg_warn('check_electrons=off: continuing, the results &
                    &are most likely wrong.')
                call nl
                your_results_are_questionable = .true.
            end if
            return
        end if

        charge = nint(znuc - nel)
        if (charge /= 0) then
            write(str_g, '(a,i4,a)') 'The density has', -charge, &
                ' electrons more than the nuclear charges: an ion, or ECPs.'
            call msg_info(str_g)
            call nl
        end if
    end subroutine

    ! sum_ij D_ij S_ij over all pairs of contractions
    function trace_ds(mol, d) result(tr)
        type(molecule_t), intent(in) :: mol
        real(DP), dimension(:,:), intent(in) :: d
        real(DP) :: tr

        integer(I4) :: ia, ib, ja, jb, oa, ob, na, nb, ca, cb
        type(atom_t), pointer :: atma, atmb
        type(contraction_t), pointer :: ctra, ctrb
        real(DP), dimension(:,:), allocatable :: sc, ss
        real(DP), dimension(:,:), pointer :: po

        nullify(po)
        if (settings%use_spherical) po => mol%c2s%po

        tr = D0
        oa = 0  ! offset of the spherical (or cartesian) functions in D
        ca = 0  ! offset of the cartesian functions (rows of po)
        do ia = 1, mol%natoms
            atma => mol%atoms(ia)
            do ja = 1, atma%basis%nctr
                ctra => atma%basis%ctr(ja)
                na = ctra%ncomp
                ob = 0
                cb = 0
                do ib = 1, mol%natoms
                    atmb => mol%atoms(ib)
                    do jb = 1, atmb%basis%nctr
                        ctrb => atmb%basis%ctr(jb)
                        nb = ctrb%ncomp
                        allocate(sc(ctra%nccomp, ctrb%nccomp))
                        call ctr_overlap(atma%coord, ctra, atmb%coord, &
                            ctrb, sc)
                        if (associated(po)) then
                            allocate(ss(na, nb))
                            ss = matmul(po(oa+1:oa+na, ca+1:ca+ctra%nccomp), &
                                matmul(sc, transpose( &
                                po(ob+1:ob+nb, cb+1:cb+ctrb%nccomp))))
                            tr = tr + sum(d(oa+1:oa+na, ob+1:ob+nb) * ss)
                            deallocate(ss)
                        else
                            tr = tr + sum(d(oa+1:oa+na, ob+1:ob+nb) * sc)
                        end if
                        deallocate(sc)
                        ob = ob + nb
                        cb = cb + ctrb%nccomp
                    end do
                end do
                oa = oa + na
                ca = ca + ctra%nccomp
            end do
        end do
    end function

    ! Overlap of the cartesian components of two contractions, built from
    ! the same primitive coefficients (ncc) and component exponents
    ! (get_gto_nlm) that cgto() uses to evaluate the basis functions.
    subroutine ctr_overlap(ra, ca, rb, cb, s)
        real(DP), dimension(3), intent(in) :: ra, rb
        type(contraction_t), intent(in) :: ca, cb
        real(DP), dimension(:,:), intent(out) :: s

        real(DP), dimension(:,:), pointer :: fa, fb
        real(DP), dimension(3) :: rab, pa, pb
        real(DP) :: a, b, p, mu, pre, s1(3)
        integer(I4) :: i, j, k, m, ax

        call get_gto_nlm(ca%l, fa)
        call get_gto_nlm(cb%l, fb)
        rab = ra - rb
        s = D0
        do i = 1, ca%npf
            a = ca%xp(i)
            do j = 1, cb%npf
                b = cb%xp(j)
                p = a + b
                mu = a*b/p
                if (mu*sum(rab**2) > SCREEN_EXP) cycle
                pre = ca%ncc(i)*cb%ncc(j)*exp(-mu*sum(rab**2))
                pa = -b/p*rab   ! P - A
                pb = a/p*rab    ! P - B
                do k = 1, ca%nccomp
                    do m = 1, cb%nccomp
                        do ax = 1, 3
                            s1(ax) = overlap_1d(nint(fa(ax,k)), &
                                nint(fb(ax,m)), pa(ax), pb(ax), p)
                        end do
                        s(k,m) = s(k,m) + pre*product(s1)
                    end do
                end do
            end do
        end do
    end subroutine

    ! int (x-A)^la (x-B)^lb exp(-p (x-P)^2) dx
    function overlap_1d(la, lb, pa, pb, p) result(s)
        integer(I4), intent(in) :: la, lb
        real(DP), intent(in) :: pa, pb, p
        real(DP) :: s

        integer(I4) :: i, j, n

        s = D0
        do i = 0, la
            do j = 0, lb
                n = i + j
                if (mod(n, 2) /= 0) cycle
                s = s + binom(la, i)*binom(lb, j)*pa**(la-i)*pb**(lb-j)* &
                    dfact(n-1)/(2.d0*p)**(n/2)
            end do
        end do
        s = s*sqrt(PII/p)
    end function

    function binom(n, k) result(c)
        integer(I4), intent(in) :: n, k
        real(DP) :: c
        integer(I4) :: i

        c = D1
        do i = 1, k
            c = c*real(n-k+i, DP)/real(i, DP)
        end do
    end function

    ! (n)!! with (-1)!! = 1
    function dfact(n) result(f)
        integer(I4), intent(in) :: n
        real(DP) :: f
        integer(I4) :: i

        f = D1
        do i = n, 2, -2
            f = f*real(i, DP)
        end do
    end function

end module

! vim:et:sw=4:ts=4
