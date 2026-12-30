# Four-component current densities: the `XDENS4C` file format

Status: experimental, versions 1 to 4, all implemented. Version 2 (London
orbitals and magnetic balance) is the one to use for closed-shell results;
version 1 is for testing; version 3 is for open shells (see "Version 3: open
shells") and version 4 for the response to nuclear magnetic moments, which
gives the indirect spin–spin couplings (see "Version 4: nuclear magnetic
moments" at the end). Approved as the interface for the
four-component (4c) work on 21 December 2026. This document is the
specification that the exporter (PySCF side, `tools/pyscf2gimic/xdens4c.py`)
and the evaluator (GIMIC keyword `xdens4c`) are written against; see "Using it"
below.

## Purpose

A four-component Dirac calculation describes each orbital as a four-component
spinor. GIMIC only knows real scalar Gaussian basis functions. This format
moves all spinor algebra to the program that did the calculation, so that
GIMIC needs nothing new except a second contraction over basis functions it
can already evaluate.

The file holds, for each direction of the magnetic field, four real matrices
in GIMIC's own basis. With them GIMIC can evaluate the magnetically induced
current density at any point, with no further run of the quantum chemistry
program.

Scope of version 1:

- closed-shell Dirac–Coulomb Hartree–Fock (Kohn–Sham since 22 December 2026,
  see "Kohn–Sham references"),
- a basis that does not depend on the field: restricted kinetic balance (RKB)
  and a common gauge origin.

This model depends on the gauge origin and converges slowly with the basis
set. It is meant for testing the interface: the net ring-current strength of
benzene (DHF/6-31G*) went from 1.2 to 10.7 nA/T when the origin was moved from
the ring centre to a C–C bond. London orbitals and magnetic balance need
additional terms (see "Version 2").

## Files

A calculation is described by three files in one directory.

| File | Content |
|---|---|
| `MOL` | Geometry and basis set, exactly as for a non-relativistic calculation (Turbomole flavour, Cartesian functions). |
| `XDENS4C` | The matrices defined below. |
| `xdens4c.json` | Model, constants, checks and reference values (see "The JSON file"). |

`XDENS` is not written. A reader must not combine `XDENS4C` with an `XDENS`
from another calculation.

## Derivation

Atomic units throughout. The electron has charge −1. Indices `a`, `b`, `m`,
`n` run over x, y, z; repeated indices `m`, `n` are summed.

**Basis.** Let φ_k(r) be the real scalar basis functions of `MOL`, in GIMIC's
order and normalisation. The large-component basis spinors of the 4c
calculation are fixed linear combinations of these functions times a spin
function,

    χ^L_p(r) = Σ_{σ,k} U_{σk,p} φ_k(r) |σ⟩ ,      σ = α, β ,

with a constant complex matrix U. With restricted kinetic balance the
small-component basis spinors are

    χ^S_p(r) = (1/2c) (σ·p) χ^L_p(r)
             = (−i/2c) Σ_{σ,k} U_{σk,p} ∂_m φ_k(r) σ_m |σ⟩ .

Because U is constant, σ·p acts on the scalar functions only. This is exact
also for contracted functions, as long as the 4c program applies σ·p to the
contracted spinor (PySCF does).

**Current.** An occupied spinor is ψ_i = (ψ^L_i, ψ^S_i) with
ψ^L_i = Σ_p χ^L_p C^L_{pi} and ψ^S_i = Σ_p χ^S_p C^S_{pi}. The Dirac velocity
operator is cα, so the electronic charge current density is

    j_a(r) = −c Σ_i ψ_i† α_a ψ_i
           = −c Σ_i ( ψ^L_i† σ_a ψ^S_i + ψ^S_i† σ_a ψ^L_i )
           = −2c Re Σ_i ψ^L_i† σ_a ψ^S_i .

There is no separate diamagnetic term. The diamagnetic current comes from the
part of the response that mixes in negative-energy states.

**Density matrix.** With the AO density matrix D = C_occ C_occ† and its
small–large block D^{SL}_{pq} = Σ_i C^S_{pi} (C^L_{qi})*,

    Σ_i ψ^L_i† σ_a ψ^S_i = Σ_{pq} χ^L_q† σ_a χ^S_p D^{SL}_{pq} .

Transform the block to the scalar ⊗ spin basis,

    P_{σk,τl} = Σ_{pq} U_{σk,p} D^{SL}_{pq} (U_{τl,q})* ,

and insert the two basis expansions:

    Σ_i ψ^L_i† σ_a ψ^S_i
        = (−i/2c) Σ_{kl} φ_l ∂_m φ_k Σ_{στ} P_{σk,τl} ⟨τ| σ_a σ_m |σ⟩ .

**Spin algebra.** With σ_a σ_m = δ_am + i ε_amn σ_n, define a spin-free
matrix and three spin matrices,

    n_kl   = Σ_σ P_{σk,σl} ,
    s^n_kl = Σ_{στ} P_{σk,τl} (σ_n)_{τσ} .

Then

    Σ_i ψ^L_i† σ_a ψ^S_i
        = (−i/2c) Σ_{kl} φ_l [ ∂_a φ_k n_kl + i ε_amn ∂_m φ_k s^n_kl ] .

Multiplying by −2c and taking the real part, the factor 1/(2c) of the small
component cancels against the 2c of the current operator and its conjugate
block:

    j_a(r) = − Σ_{kl} [ Im(n_kl) φ_l ∂_a φ_k + ε_amn Re(s^n_kl) φ_l ∂_m φ_k ] .

Only Im(n) and Re(s^n) contribute, because the φ_k are real.

**Response to the field.** Everything above is linear in D. Replacing D by
its derivative D^(b) = ∂D/∂B_b at zero field gives the current
susceptibility. GIMIC's tensor is minus the electronic charge current per
unit field (the convention of `jfield.f90`, where the current vector is the
tensor contracted with +B). So the quantity GIMIC evaluates is

    T_ab(r) = Σ_{kl} A^b_kl φ_l(r) ∂_a φ_k(r)
            + ε_amn Σ_{kl} B^{b,n}_kl φ_l(r) ∂_m φ_k(r)                (1)

with the real matrices

    A^b     = Im n[D^(b)] ,
    B^{b,n} = Re s^n[D^(b)] ,       n = x, y, z .

Written out, the second term of (1) is the cross product of the gradient
with the vector of the three spin matrices:

    a = x :   Σ_{kl} φ_l ( ∂_y φ_k B^{b,z}_kl − ∂_z φ_k B^{b,y}_kl )
    a = y :   Σ_{kl} φ_l ( ∂_z φ_k B^{b,x}_kl − ∂_x φ_k B^{b,z}_kl )
    a = z :   Σ_{kl} φ_l ( ∂_x φ_k B^{b,y}_kl − ∂_y φ_k B^{b,x}_kl )

Equation (1) is the complete definition of the file. It contains no further
factor: no 2 for double occupation, no 1/(2c), no sign.

**Remarks.**

- The first index of T is the current direction, the second the field
  direction. The current vector for a field B is Σ_b T_ab B_b, as for every
  other GIMIC calculation.
- The matrices have no symmetry in (k, l) in general, because D^{SL} is not
  Hermitian on its own. All n × n elements are stored.
- In the non-relativistic limit the first term becomes the paramagnetic
  current. The part of the second term that is symmetric in (k, l) is the
  curl of a magnetisation density, ½ ε_amn ∂_m Σ_kl B^{b,n}_kl φ_k φ_l. It is
  the spin current and it is divergence-free. It does not contribute to the
  current through an infinite plane, but it does contribute through a
  finite integration plane and to the local current, so 4c current
  strengths are not directly comparable with non-relativistic ones.
- A separate spin (Pauli) term must not be added. Equation (1) already
  contains it.
- The file gives the current only. The charge density needs the large–large
  and small–small blocks, which version 1 does not store. Properties that
  need the density (rotational g tensor, spin–rotation constants) must
  refuse an `XDENS4C` input. Their GIMIC formulas are non-relativistic in
  any case.

## Layout of `XDENS4C`

A text file.

    line 1:   GIMIC-XDENS4C 1
    line 2:   n
    then:     12 matrices, each n*n numbers, one number per line

- `1` is the format version. A reader must stop on any other version.
- `n` is the number of Cartesian basis functions of `MOL`.
- Order of the matrices: for the field direction b = x, then y, then z:
  A^b, B^{b,x}, B^{b,y}, B^{b,z}.
- Each matrix is written column by column (Fortran order): element (k, l)
  with k running fastest, as in `XDENS`. A blank line follows each matrix.
- Number format `E22.14`.
- Basis order and normalisation are those of `MOL` and `XDENS`: Cartesian
  functions in GIMIC's Turbomole order, and the same normalisation as
  `pyscf2gimic` uses for `XDENS`. A matrix M in another real basis φ' with
  φ' = φ W transforms as W M Wᵀ.

- Nothing but blank lines follows the last matrix. A reader refuses a file with
  more or fewer numbers than its header announces, and any number that is not
  finite.

## The JSON file

`xdens4c.json` carries what a reader needs to refuse a wrong file and what a
person needs to reproduce the calculation. Required keys:

| Key | Content |
|---|---|
| `format` | `"GIMIC-XDENS4C"` |
| `version` | `1` or `2`, as on the first line of `XDENS4C` |
| `experimental` | `true` |
| `hamiltonian` | `"Dirac-Coulomb"`; with `ssss`: `"full"` |
| `method` | `"DHF"`, or `"DKS"` with `xc` (functional), `spin_density` (`"betasigma"` or `"sigma"`), `xc_grid` and, for a meta-GGA, `tau_gauge` (`"dobson"` or `"ms"`); see "Kohn–Sham references" |
| `balance` | `"RKB"`; version 2 also `"RMB"` (μ = 1) |
| `gauge` | `"common origin"` with `gauge_origin_bohr`: three numbers; version 2 also `"London"` (λ = 1) with `gauge_origin_bohr`: null |
| `response` | `"coupled"` |
| `c_au` | speed of light used |
| `nuclear_model` | `"point"` or `"gaussian"` |
| `charge`, `nelectron` | integers |
| `nbas_cart` | the `n` of `XDENS4C` |
| `programs` | names and revisions: PySCF, and the commit of pyscf-properties (or the digest of its `nmr/dhf.py`), which solves the response equations |
| `files` | the SHA-256 digests of the `MOL` and `XDENS4C` of the same export |
| `checks` | see below |
| `reference` | see below |

`checks` records the quality of the calculation: SCF energy, SCF thresholds
(`conv_tol`, `conv_tol_grad`), the relative residual of the response
equations for each field direction, the number of large- and small-component
functions removed by the overlap cutoff, the derivative of Tr(S D) (with the
term Tr(S^(b) D) of a field-dependent basis) and the error of the
differentiated idempotency condition. `conv_tol_grad` is the threshold that
was requested, not the gradient that was reached. An exporter must refuse to
write the file when that threshold is looser than 1e-7, when the relative
response residual is above 1e-8 (the residual itself where the right-hand side
is zero by symmetry), or when any number is not finite.

A closed shell is a time-reversal symmetric reference, which is more than
zero spin and an even number of electrons. `checks` therefore also records
`time_reversal_defect`,

    ‖S^½ (D⁰ − T D⁰ T⁻¹) S^½‖ / ‖S^½ D⁰ S^½‖        (Frobenius norms),

with the time-reversal operator T; it does not depend on how the occupied
spinors are mixed. Converged closed shells give 1e-11. A determinant with
opposite spins on the two atoms of H2 at 4 bohr gives 1.4 (Hartree–Fock) or
1.3 (LDA), passes every other check, and has a "shielding" of −4983 ppm.
An exporter must refuse to write the file when the defect is above 1e-6
(both versions of the format).
`tools/pyscf2gimic/check_xdens4c_time_reversal.py` exports the two H2
references with both versions, Hartree–Fock and LDA.

`reference` holds a few off-axis points (bohr) with all nine components of T
computed by the exporter directly from the spinors. A reader's test
evaluates equation (1) or (2) at the same points. This catches any error in
order, normalisation or sign. The agreement to expect depends on where it is
measured, in a.u. for elements of T of order 1:

- 1e-10 for the matrices in memory, which the exporter checks before it writes;
- 1e-9 for a reader of `MOL` and `XDENS4C` in double precision. `MOL` files
  written before 22 December 2026 have exponents and coefficients with ten
  decimals and reach about 3e-10, later ones about 1e-12;
- 1e-8 for GIMIC's `.vtu` output, which has ten significant digits.

`MOL` and `XDENS4C` belong together: the density with the basis set of another
calculation of the same size gives a wrong current without any other sign.
`gimic-prepare` compares both files with the digests in `xdens4c.json` and
stops if they differ. It says so when there is no `xdens4c.json` or no digest.
GIMIC itself does not read the JSON file, so a run without `gimic-prepare`
checks the number of basis functions only.

A reader must stop when `balance` is not `"RKB"` or `gauge` is not
`"common origin"` in version 1. Since a version 1 file is RKB with a common
origin by definition, and a later version changes the number on the first
line, GIMIC checks only that line and does not read the JSON file.

## Reference implementation (PySCF)

`dm1[b]` is ∂D/∂B_b in PySCF's four-component spinor basis, shape
(3, 2N, 2N) with N = `mol.nao_2c()`, large components first.

```python
import numpy as np
pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])

def scalar_spin_matrices(mol, dm1):
    """A[b] and B[b, n] of equation (1) in PySCF's real spherical basis."""
    N, ns = mol.nao_2c(), mol.nao_nr()
    U = np.vstack(mol.sph2spinor_coeff())          # rows: (spin, scalar AO)
    A = np.empty((3, ns, ns))
    B = np.empty((3, 3, ns, ns))
    for b in range(3):
        P = (U @ dm1[b, N:, :N] @ U.conj().T).reshape(2, ns, 2, ns)
        A[b] = (P[0, :, 0, :] + P[1, :, 1, :]).imag
        for n in range(3):
            B[b, n] = np.einsum('sktl,ts->kl', P, pauli[n]).real
    return A, B
```

The matrices are then brought to GIMIC's Cartesian basis with the same map
that `tools/pyscf2gimic/pyscf2gimic.py` applies to the density for `XDENS`
(`_to_gimic`), and written with the layout above.

## Verification

Checked on HOF (no symmetry), Dirac–Coulomb HF, RKB, common gauge origin off
the atoms, at five off-axis points:

| Basis | Scalar functions | Largest element of T (a.u.) | Largest difference from the reference (a.u.) |
|---|---|---:|---:|
| 6-31G* (with d functions) | GIMIC Cartesian order and normalisation, 32 functions | 1.002 | 2.8e-15 |

Run on 21 December 2026 with PySCF 2.15.1 and pyscf-properties f364feb
(SCF energy −174.86592115 hartree). The script is
`tools/pyscf2gimic/check_xdens4c_formula.py`. The matrices were found to have
both symmetric and antisymmetric parts of comparable size, which is why all
elements are stored.

The reference in that check is the full four-component trace
c Tr₄[α_a Φ D^(b) Φ†] with explicit Dirac matrices and physically scaled
small-component functions, so it shares no code with equation (1) beyond the
basis-function values.

## Using it

```
xdens4c.py hof.xyz hof --basis 6-31g*                                 # RMB, London orbitals
xdens4c.py hof.xyz hof --basis 6-31g* [--balance RKB] [--gauge X Y Z]  # other schemes
```

runs the DHF calculation (SCF thresholds 1e-12 and 1e-7), solves the response
equations, checks the matrices against the four-component trace at the
reference points and writes `MOL`, `XDENS4C` and `xdens4c.json` into a new
directory. The default is RMB with London orbitals. `--gauge` gives a common
gauge origin (bohr) instead of London orbitals; GIMIC then stops unless the
input has `Advanced.allow_common_origin=on`, because integrated currents of
such a density can be completely wrong. RKB with a common origin is
written as version 1, everything else as version 2. From Python,
`xdens4c.export(mf, outdir, gauge=None, balance='RMB')` does the same for a
converged `scf.dhf.DHF` object. (Before version 2 the default was RKB with the
origin at (0, 0, 0): use `gauge=(0, 0, 0), balance='RKB'` for that model.)

### Kohn–Sham references

`--xc PBE` (with `--grid LEVEL`, default 5, and `--spin-density
betasigma|sigma`) runs Dirac–Kohn–Sham instead of Hartree–Fock; from Python,
`export` accepts a converged `dft.dks.DKS` object and the keyword
`spin_density`. LDA, GGA and meta-GGA functionals are supported, also with
global or range-separated exact exchange (since 24 December 2026; needs the
matching pyscf-properties); non-local correlation functionals are refused.

For a meta-GGA, `--tau-gauge dobson|ms` (keyword `tau_gauge`) chooses how the
kinetic energy density τ is made gauge invariant: `dobson` (default) uses
τ(π) − |j|²/2n, `ms` uses τ(π) = ½ Σ |πψ|² of Maximoff and Scuseria, with
π = p + A. The choice is written to `xdens4c.json` as `tau_gauge`. Only with
`dobson` is the current of equations (1) and (2) the derivative of the energy
with respect to the vector potential: τ(π) − |j|²/2n does not change with A
at fixed orbitals, whereas τ(π) does, and the shielding code leaves out the
resulting term for the nuclear moments (as the non-relativistic
implementations of this form do). With `ms` the Biot–Savart integral of the
exported current still equals the shieldings that `pyscf.prop.nmr.DKS` prints
for `ms`.

Nothing changes in the files or in GIMIC. The current operator cα contains no
exchange-correlation term, so equations (1) and (2) hold as they stand; the
functional enters only through D^(b). The response equations are those of
`pyscf.prop.nmr.dks` (mariavd/pyscf-properties): for a closed shell the field
induces no charge density, so there is no Coulomb term; the induced spin
density acts through the collinear triplet kernel at zero spin density,
applied to each of its three components; exact exchange is scaled by the
hybrid fraction; and RMB and London orbitals add the exchange-correlation
terms of the field-dependent basis. `spin_density` chooses βΣ (PySCF's ground
state, default) or Σ (DIRAC's default, ReSpect) in the kernel; the two differ
by 0.2–0.4 ppm in the Br shielding of HBr and by less than 0.001 ppm in H2O.

`tools/pyscf2gimic/check_xdens4c_dks.py` integrates the current with the
Biot–Savart kernel and compares with the analytic shieldings of
`pyscf.prop.nmr.DKS`: for H2O/STO-3G with LDA, PBE and PBE0, RMB and RKB with
London orbitals, all tensor elements agree within 2e-6 ppm. The analytic
shieldings themselves agree with DIRAC 24.0 (RKB, symmetric part) and ReSpect
5.2 (RMB, its `v2018` noncollinear scheme for GGAs) within 3e-4 ppm for H2O
and HBr. The Kohn–Sham current has not been compared point by point with
another program.

In the GIMIC input, `xdens4c="XDENS4C"` replaces `xdens`; the file says which
scheme it is for, and GIMIC prints it. `GIAO=on` and `spherical=on` are
errors. Current plots, integration and `prop=on` (shieldings and
magnetizability by integration) work as usual; the electron count is not
checked, the current is computed on the CPU, and open shells, `nucleus`,
`calc=edens` and the rotational properties are refused.

`test/four-component` (HOF) checks GIMIC against the four-component trace at
the reference points for fields along x, y and z, with and without screening,
for the four schemes (within 1e-9 a.u., the precision of the `.vtu` file). It
also checks the shieldings by integration (gimic-prepare grid, angular
50–194, radial precision 1e-10) against the analytic DHF/6-31G* shieldings of
PySCF, for RKB with a common origin and RMB with London orbitals (within
3e-3 ppm on all nine diagonal elements).

## Two-component densities

The layout of version 1, without the small component, can carry two-component
(X2C) densities once the transformed current operator is defined.

## Version 2: London orbitals and magnetic balance

Version 1 files stay valid.

Version 1 depends on the gauge origin. Version 2 removes that with London
orbitals, and adds restricted magnetic balance (RMB), the scheme in which
PySCF agrees with ReSpect. The four combinations (RKB or RMB, common origin
or London) are covered by one formula with two switches.

### Field-dependent basis functions

For an electron in the field B with vector potential A = ½ B × (r − G), the
large-component function of centre R_k carries the London phase

    ω_k(r) = exp[ −(i/2) (B × (R_k − G)) · r ] ,
    ∂ω_k/∂B_b at B = 0:   −(i/2) (R_k × r)_b       (for G = 0; G drops out below).

The small-component function is, at first order in B,

    RKB, London:        (1/2c) ω_k (σ·p) χ_k
    RMB, London:        (1/2c) ω_k σ·(p + ½ B × (r − R_k)) χ_k
    RMB, common origin: (1/2c) σ·(p + ½ B × (r − G)) χ_k

(RKB with a common origin is version 1: no field dependence.) The RMB/London
form follows from applying σ·(p + A) to ω_k χ_k: the gradient of the phase
moves the origin of A from G to R_k. These are the functions PySCF uses
(`pyscf.prop.nmr.dhf`: `make_h10giao`, `make_h10rmb`, `make_s10`, `dia`).

### Current

The current is still j_a = −c Σ_i ψ_i† α_a ψ_i, but now the basis functions
depend on the field as well as the coefficients. With Φ the row of
four-component basis functions,

    ρ^(b)(r) = Φ D^(b) Φ† + Φ^(b) D⁰ Φ† + Φ D⁰ Φ^(b)† ,
    T_ab(r)  = c Tr₄[ α_a ρ^(b)(r) ] .

D^(b) is the complete first-order density matrix of the scheme: it includes
the occupied–occupied block that comes from the derivative of the overlap
matrix (in PySCF, C·mo1·C_occ† + h.c. with the full `mo1` of `solve_mo1`).
D⁰ is the unperturbed density matrix.

The first term has the form of version 1. For the other two, transform the
small–large block of D⁰ to the scalar ⊗ spin basis exactly as D^(b) before
and form n[D⁰] and s^n[D⁰]. Time-reversal symmetry of the closed-shell
reference makes n[D⁰] real and s^n[D⁰] imaginary, so only

    N   = Re n[D⁰] ,
    S^n = Im s^n[D⁰] ,      n = x, y, z

are needed (the other parts were 3e-12 and 8e-12 in the check below). Like
A and B they have no (k,l) symmetry. Inserting the derivatives of the basis
functions and using σ_a σ_m = δ_am + i ε_amn σ_n as before gives

    T_ab(r) = Σ_kl A^b_kl φ_l ∂_a φ_k + ε_amn Σ_kl B^{b,n}_kl φ_l ∂_m φ_k

            + ½ Σ_kl N_kl   { λ [(R_l − R_k) × r]_b φ_l ∂_a φ_k
                              + μ (e_b × ρ_k)_a φ_l φ_k }

            − ½ ε_amn Σ_kl S^n_kl { λ [(R_l − R_k) × r]_b φ_l ∂_m φ_k
                              + μ (e_b × ρ_k)_m φ_l φ_k }                    (2)

    λ = 1 with London orbitals, 0 with a common origin
    μ = 1 with RMB, 0 with RKB
    ρ_k = r − R_k with London orbitals, r − G with a common origin
    e_b = unit vector of the field direction; k is the small-component
          (differentiated) index and l the large-component index, as in (1)

Sign and factor conventions are those of equation (1): T is minus the
electronic charge current per unit field, contracted with +B; no further
factor. With λ = μ = 0 equation (2) is equation (1).

The λ terms are the London phases of the two functions; they depend only on
the difference of the centres, so they vanish for functions on the same atom
and do not depend on G. The first μ term is the diamagnetic current: the
density-like quantity Σ N_kl φ_k φ_l times the vector potential, which in a
four-component calculation with RKB comes from the negative-energy states
instead.

### In terms of what GIMIC already computes

GIMIC's GIAO code has, for each basis function, db_k^b = (r × R_k)_b φ_k and
d2_k^{b,a} = ∂_a db_k^b (`bfeval.f90`: `dfdb`, `d2fdrdb`). Since
−(e_b × R_k)_a = ∂_a (r × R_k)_b, the N terms of (2) for RMB with London
orbitals are exactly

    ½ Σ_kl N_kl [ −db_l^b ∂_a φ_k + φ_l d2_k^{b,a} ]  +  (½ e_b × r)_a Σ_kl N_kl φ_l φ_k ,

which is GIMIC's non-relativistic GIAO expression (`jtensor.F90`: the terms
`prsp1`, `prsp2` and the diamagnetic term, all with the factor ½) with N in
place of the density matrix. The S terms are the same three contractions
with S^n, combined with ε_amn like the B matrices. GIMIC evaluates (2) in the
form given above, for all four schemes, from the basis functions, their
gradients and their centres (`add_4c_v2` in `jtensor.F90`). In the non-relativistic limit of a
closed shell N becomes the density matrix and the spin matrices S and B
vanish, so (2) goes over into GIMIC's usual formula.

### File layout

    line 1      GIMIC-XDENS4C 2
    line 2      n
    line 3      λ μ                  (each 0 or 1)
    line 4      G_x G_y G_z          (bohr; used only when λ = 0)
    then        N, S^x, S^y, S^z     (4 matrices)
    then        for b = x, y, z:  A^b, B^{b,x}, B^{b,y}, B^{b,z}   (12 matrices, as version 1)

with the matrix layout, basis order and normalisation of version 1, and
`"balance": "RKB" | "RMB"`, `"gauge": "common origin" | "London"` in the JSON
file. GIMIC takes the centres R_k from `MOL`. A reader of version 1 only must
refuse the file, which it does by the version number. The switches 0 0 with 16
matrices are allowed and mean version 1: N and S are then not used. The
exporter writes that model as version 1.

### Verification

`tools/pyscf2gimic/check_xdens4c_v2_formula.py`, HOF, Dirac–Coulomb HF/6-31G,
PySCF 2.15.1 with pyscf-properties f364feb, 21 December 2026:

| Scheme | Equation (2) vs four-component trace, 6 points (a.u.; largest element 1.2–2.8) | Shieldings from the current, integrated, vs analytic PySCF (ppm) |
|---|---:|---:|
| RKB, common origin (0, 0, 0) | 8.9e-16 | 7.7e-05 |
| RMB, common origin (0.3, −0.2, 0.5) | 1.1e-15 | 1.1e-04 |
| RKB, London | 1.1e-15 | 9.7e-06 |
| RMB, London | 2.2e-15 | 1.4e-05 |

The first column checks the spin algebra of (2). The second checks the
three-term current itself, including the basis-function derivatives, their
signs and the absence of further factors: the shielding tensors (all nine
elements of O, H and F; isotropic values between −71 and 421 ppm) obtained
by integrating r_K × T / r_K³ over a DFT grid (110 400 points) reproduce the
analytic PySCF tensors of each scheme. Both sides use the same PySCF
response, so this validates the current expression and the format, not the
response equations; for RMB with London orbitals PySCF itself agrees with
ReSpect to better than 0.01 ppm per tensor element (HOF, HBr and HI,
uncontracted double-zeta basis sets, 21 December 2026).

`test/four-component` checks GIMIC's evaluation of (2), see "Using it". The
current of RMB with London orbitals does not depend on the position of the
molecule: shifting HOF by (1.5, −2, 1) Å changed T by at most 5e-7 a.u. at ten
points (largest element 1.15 a.u., DHF/6-31G*), the convergence of the SCF.

`tools/pyscf2gimic/check_xdens4c_nr_limit.py` compares with an independent
wave function: with the speed of light scaled by k, the current of RMB with
London orbitals must approach GIMIC's non-relativistic GIAO current (RHF) as
1/k². For HOF/STO-3G (ten points, largest element 0.66 a.u.), k² times the
largest difference is 0.0912, 0.0856, 0.0844 and 0.0841 for k = 1, 2, 4 and 8,
and the extrapolation from the last two differs from the non-relativistic
current by 7e-6 a.u.
On copper (PR 44, 22 December 2026) the extrapolated difference was
3.1e-6 a.u. for HOF/6-31G* and 3.7e-6 a.u. for uncontracted cc-pVDZ.

The current was also compared with DIRAC 24.0 (RKB, 30 points, all nine
components), which has its own wave function, response and visualisation. T is
minus DIRAC's current with a common origin, and plus DIRAC's current with
London orbitals, where DIRAC uses the opposite sign of the field.

| a.u. | H2O, common origin | H2O, London | HOF, common origin | HOF, London |
|---|---:|---:|---:|---:|
| largest element of T | 0.225 | 0.140 | 1.850 | 1.705 |
| largest difference | 7.5e-8 | 8.1e-8 | 1.7e-5 | 1.3e-4 |
| DIRAC, different thresholds | 7.4e-7 | 2.1e-7 | 1.1e-5 | 1.8e-5 |

The Hartree-Fock state of HOF is unstable (three response eigenvalues of about
-0.0015 hartree), which amplifies small numerical errors about 650 times;
these three modes contain 99-100 % of the difference. Use H2O, not HOF, to
compare programs. The current with RMB has not been compared point by point
with another relativistic program.

## Version 3: open shells

Added 25 December 2026. Hartree–Fock only; written by
`tools/pyscf2gimic/xdens4c_open.py` from `pyscf.prop.nmr.dhf_ku` of
mariavd/pyscf-properties. The derivation is in the note "Magnetically induced
currents of open-shell molecules at the relativistic level" (25 December
2026); this section states what the file holds and how GIMIC uses it.

### What is computed

The ground level of a molecule with unpaired electrons is described by an
effective spin S (a Kramers pair for S = 1/2). In a magnetic field the level
splits, and at the temperature T the two states are populated unequally. The
current density per unit field, averaged over the thermal populations, is

    T_ab(r; T) = T^orb_ab(r) − S(S+1)/(6kT) Σ_u J_au(r) g_bu            (3)

- T^orb is the linear response of the level without its splitting. It does
  not depend on the temperature.
- J_u(r) is the current density at zero field of the state with the
  effective spin along u, per unit of spin. An open-shell relativistic state
  carries a current without any field.
- g_bu is the g tensor (field direction b, effective-spin direction u), and
  −S(S+1)/(6kT) Σ_u g_bu B_b is the thermal average of the spin component u
  (μ_B = 1/2 in atomic units). The second term of (3) is the Curie part.

Sign and units are those of the rest of this document: minus the electronic
charge current, per unit field, contracted with +B. The Biot–Savart
integral of (3) is the shielding of paramagnetic NMR in the form of Kurland
and McGarvey, σ = σ_orb − S(S+1) μ_B/(3kT g_K μ_N) g·A, with the hyperfine
tensor A_uv = α² g_K μ_N ∫ (r_K × J_u)_v / r_K³ d³r.

### Three determinants

The producer converges three Kramers-unrestricted determinants, magnetised
along three orthogonal directions (the principal axes of g gᵀ, so that the
result does not depend on the orientation of the molecule). Their zero-field
densities give J_u and g. For the orbital part each determinant i is used
with the one field direction f_i that exerts no torque on its magnetisation,
with the two spin-rotation modes removed from the response equations; a
field in another direction would turn the spin at no cost in energy, which
is what the Curie part already describes. The response to a field along b is
the combination Σ_i (F⁻¹)_bi (response of determinant i to f_i), where the
rows of F are the f_i.

Equations (1) and (2) hold for each determinant unchanged, because they are
identities of the spin algebra. Two things differ from a closed shell:

- N and S^n depend on the determinant (in second order of the spin-orbit
  coupling). The file therefore holds N_i, S^n_i for i = 1, 2, 3 and the
  weights w(b,i,c) = (F⁻¹)_bi f_ic: the terms of (2) that contain the
  unperturbed density, evaluated with N_i, S^n_i for the field direction c,
  enter column b of the tensor with the weight w(b,i,c). For a closed shell
  the three sets are equal and Σ_i w(b,i,c) = δ_bc.
- The zero-field current is equation (1) with A_u = Im n and
  B^n_u = Re s^n of the zero-field density, combined linearly from the three
  determinants and divided by S.

### File layout

    line 1       GIMIC-XDENS4C 3
    line 2       n
    line 3       λ μ                  (as version 2)
    line 4       G_x G_y G_z          (as version 2)
    line 5       S                    (effective spin: 0.5, 1, 1.5, ...)
    lines 6–8    g_bx g_by g_bz       (one line per field direction b)
    lines 9–17   w(b,i,x) w(b,i,y) w(b,i,z)    (b outermost, then i)
    then         for i = 1, 2, 3:  N_i, S^x_i, S^y_i, S^z_i           (12 matrices)
    then         for b = x, y, z:  A^b, B^{b,x}, B^{b,y}, B^{b,z}     (12 matrices, orbital response)
    then         for u = x, y, z:  A_u, B^x_u, B^y_u, B^z_u           (12 matrices, zero-field current per unit spin)

with the matrix layout, basis order and normalisation of version 1. The JSON
file has `"version": 3`, `"spin"`, the g tensor, the hyperfine tensors (MHz),
the analytic shieldings (orbital and Curie part at the stated temperature),
and under `reference_points` the tensors `T_orb` and `J` from the
four-component trace.

### In GIMIC

`xdens4c="XDENS4C"` as before. `xdens4c_part` selects `total` (default:
equation (3) at `Properties.temperature`, default 298.15 K), `orbital` or
`curie`. The reader forms A^b − S(S+1)/(6kT) Σ_u g_bu A_u (and the same for
B) once, so the evaluation of the first twelve-matrix term is that of a
closed shell; the terms of the field-dependent basis are evaluated per
determinant with the weights (`add_4c_v2` in `jtensor.F90`, three times the
cost of version 2 for that part). `gimic-prepare` recognises the file and
has `--part` and `--temperature`. Everything that is refused for closed-shell
XDENS4C files is refused here too, including `openshell=on`, which is for
non-relativistic alpha and beta densities.

The Curie part is large: for a radical at room temperature it exceeds the
orbital part by one to two orders of magnitude near the atoms that carry
spin density. It is the zero-field current of the spin-polarised state,
weighted with the thermal polarisation, and not a response of the orbitals
to the field. Look at the two parts separately before interpreting
integrated current strengths.

### Verification

NH2 radical, Dirac–Coulomb HF, RMB with London orbitals, PySCF 2.15.1,
25 December 2026.

| Check | Result |
|---|---|
| Matrices of the file vs four-component trace, 10 points, molecule in a general orientation (STO-3G) | 1e-15 a.u. for T^orb and J |
| GIMIC vs four-component trace at the same points (`test/four-component-open`) | orbital 5e-10 a.u.; Curie and total 2e-10 relative (250 K) |
| Shieldings integrated by GIMIC vs analytic (`dhf_ku.PNMR`), 298.15 K | orbital 5e-4 ppm; total 0.003 ppm of −31 000 (N), 0.12 ppm of 4 300 (H) |
| g from ∫ r × J_u vs expectation value, common origin (uncontracted 6-31G, 240 000 grid points) | 1e-8 |
| Speed of light × 16: orbital shieldings vs non-relativistic UHF (`pyscf.prop.nmr`) | 0.005 ppm |
| Molecule rotated: g, hyperfine and shielding tensors turn with it | g 2e-9, shieldings 1e-4 ppm |
| Molecule shifted by 7 bohr | g 1e-10, shieldings 4e-6 ppm |

### Kohn–Sham references

`xdens4c_open.py --xc PBE0 [--grid 5] [--spin-density betasigma|sigma]`
(from Python `export(mol, outdir, xc='PBE0')`) uses Kramers-unrestricted
Dirac–Kohn–Sham determinants (`pyscf.prop.nmr.dks_ku`). The file and GIMIC
are the same; `xdens4c.json` records `method: "DKS"`, `xc`, `collinear`,
`spin_density` and `xc_grid_level`. What differs from the closed-shell
Kohn–Sham reference:

- The functional must not change when the spin is turned, or there would be
  no states to average over. It is the locally collinear form e(n, |m|) for
  LDA (`collinear: "ncol"`, in closed form) and the multicollinear approach
  for GGA (`"mcol"`, needs the `mcfun` library; for LDA the two are the same
  functional). PySCF's default collinear form is refused.
- The reference has a spin density m, so the kernel couples n and the three
  components of m (16 blocks instead of 3 equal ones), the first-order charge
  density does not vanish (Coulomb response), and the London phases and the
  magnetic balance change n as well as m of the unperturbed density matrix.
- g is the energy derivative with the term ∫ v_xc · ρ^(b), where ρ^(b) is
  the density and spin density made by the basis-function derivatives.
- With `spin_density` the reference itself changes (for closed shells only
  the response does). ReSpect uses `sigma`.

LDA, GGA and global hybrids. The multicollinear GGA is slow (a numerical
average over 770 spin directions at every grid point): NH2 with PBE in an
uncontracted STO-3G basis takes 40 minutes on 4 cores where LDA takes 3.

In every self-consistent iteration a term −λ·Σ is added to the Fock matrix,
with λ chosen so that no torque acts on the spin (`dhf_ku.constrain_spin`;
also for Hartree–Fock). Without it the iterations never converge away from
the directions where the mean-field energy is stationary, because that
energy depends slightly on the direction of the magnetisation (10⁻⁸ hartree
for NH2 with Hartree–Fock, 10⁻⁷ with LDA), which turns the spin slowly. λ is
of that size and is listed as `spin_constraint` in the JSON file.

Checks (NH2, uncontracted STO-3G, 25 December 2026):

| Check | Result |
|---|---|
| Exchange-correlation matrix vs numerical derivative of the energy (LDA, PBE, B88, LYP) | 2e-15 |
| Kernel vs numerical derivative of the potential (LDA, PBE, PBE0; both spin densities) | 1e-12 of 2e-3 |
| No spin density (H2O): first-order Fock matrix and induced potential vs the closed-shell code (LDA, PBE) | 1e-11 |
| Exact exchange only vs the Hartree–Fock code | energies 1e-9, g 1e-8 |
| Molecule shifted by 3 bohr, LDA | g 2e-11, shieldings 7e-7 ppm, hyperfine 4e-8 MHz |
| Molecule shifted by 3 bohr, PBE | g 2e-11, shieldings 6e-8 ppm, hyperfine 4e-8 MHz |
| GIMIC vs the reference points of the exporter (LDA) | orbital part 5e-10 a.u., Curie part 5e-8 a.u. of 147 |
| g − 2 in ppm (principal values), HF / LDA / PBE | −142, 816, 4912 / −165, 1356, 8474 / −154, 1182, 5555 |
| the same from perturbation theory (`pyscf.prop.gtensor`, g − g_e, non-relativistic orbitals) | −124, 513, 4056 / −125, 1200, 8704 / −122, 1028, 5666 |

Not yet compared with another four-component program.

### Higher spin (S ≥ 1)

`--spin N` (the number of unpaired electrons) gives the high-spin
determinant with S = N/2. Nothing in the file or in GIMIC changes: the
effective spin S is in the file, g and the zero-field currents J_u are per
unit of S, and the reader forms −S(S+1)/(6kT) Σ_u J_au g_bu.

What is different from a doublet is the zero-field splitting. The three
determinants are no longer degenerate: E_u − mean(E) = S(S − ½) D_uu for the
determinant along the axis u, with the traceless tensor D of the
effective-spin Hamiltonian S·D·S. Turning the spin then costs energy, and
the Hessian values of the two spin-rotation modes of determinant u are
2(E_v − E_u) instead of zero (checked for CH2 to 1e-9 hartree). The thermal
average of the format neglects the splitting, which is right for |D| ≪ kT.
The exporters

- write the estimate of D from the three energies to the JSON file
  (`checks.zero_field_splitting`, in hartree and cm⁻¹). It holds only the
  part that the Hamiltonian has: the spin–orbit part for Dirac–Coulomb and
  X2C. The spin–spin part, which dominates in light molecules, needs the
  Breit or Gaunt term and is absent. Example: O2 (Hartree–Fock,
  uncontracted STO-3G) gives D = 0.96 cm⁻¹ where the measured value with
  both parts is 3.96 cm⁻¹;
- stop when a spin-rotation mode exceeds 1e-4 hartree (22 cm⁻¹, a tenth of
  kT at room temperature);
- hold a determinant whose direction is not a principal axis of D with the
  constraint −λ·Σ described above.

Checks (25 December 2026; CH2 in its triplet ground state unless noted):

| Check | Result |
|---|---|
| GIMIC vs the reference points of the exporter (`test/four-component-open`, `ch2/`, STO-3G, 250 K) | orbital part 3e-11 a.u., Curie part 4e-8 a.u. of 241 |
| Molecule shifted by 7 bohr (STO-3G) | g 3e-9, hyperfine 3e-8 MHz, orbital shieldings 3e-6 ppm |
| Molecule rotated | g 3e-9, hyperfine 1e-6 MHz, orbital shieldings 2e-5 ppm |
| Speed of light × 16: orbital shieldings vs `nmr.UHF`; hyperfine tensors vs the Fermi-contact and dipolar terms of `pyscf.prop.hfc` | 2e-3 ppm; 1e-5 relative |
| N atom, S = 3/2 | g isotropic to 1e-14, no splitting (1e-13 hartree) |
| LDA: X2C molecule shifted by 7.8 bohr; four-component g and hyperfine tensors shifted | g 1e-12, currents 3e-10 a.u.; g below 1e-8 |
| g − 2 in ppm, Hartree–Fock, uncontracted STO-3G | CH2 −89, 64, 95; NH 834 (⊥), −127 (∥); O2 3287 (⊥), −235 (∥); N −134 |

Not yet compared with another four-component program for S ≥ 1.

### Limits

- Hartree–Fock, or Kohn–Sham with LDA, GGA and global hybrids (no meta-GGA,
  no range separation).
- One Kramers-unrestricted determinant per direction: no orbitally
  degenerate states. For S > 1/2 the zero-field splitting is neglected in
  the thermal average, which is valid only when it is small compared with kT
  (see "Higher spin"). For S ≥ 3/2 a determinant can also carry terms of
  third order in the direction of the spin, which three determinants do not
  resolve; they are of higher order in the spin–orbit coupling.
- A determinant is a state of an effective spin only up to terms of second
  order in the spin-orbit coupling. The split between orbital and Curie part
  therefore carries a small arbitrariness: the component of the response
  along the spin rotations is set to zero in the gauge with the origin at
  the centre of nuclear charge, and moving that reference point by 1 bohr
  changes the orbital shielding of N in NH2 by 0.002 ppm (STO-3G). g with
  the determinants along x, y, z instead of the principal axes differs by
  3e-5 in a general orientation.
- With London orbitals g is the derivative of the energy in the
  field-dependent basis. The expectation value of the Zeeman operator with
  a common origin, which equals ∫ r × J_u, depends on the origin in a
  finite basis (by 5e-3 for a 7 bohr shift in STO-3G) and is not what the
  file holds.
- Compared with ReSpect 5.2 (NH2, uncontracted cc-pVDZ, 25 December 2026):
  energies 3e-10 Eh, g with a common origin 4e-8, hyperfine tensors
  1e-5 MHz, orbital shieldings 5e-5 ppm (N). g with London orbitals differs
  by 5e-5, the same for all components; for hydrogen-like ions the value
  here is the exact one to 1e-9, while ReSpect's London g of a hydrogen atom
  is 2.8e-5 below it. ReSpect multiplies g and A by g_e/2; here the Dirac
  value 2 is used.

## Version 4: nuclear magnetic moments

Versions 1 to 3 stay valid. Version 4 holds the response of a closed-shell
molecule to the magnetic moments of nuclei instead of to a uniform field.
GIMIC reads it with `nucleus=K` and `xdens4c`; the file is called
`XDENS4C_NUC` by the exporter, with `xdens4c_nuc.json` beside it.

### What is computed

The moment **m** of nucleus K at **R**_K enters the Dirac Hamiltonian through
the vector potential

    A_K(r) = α² m × r_K / r_K³,    r_K = r − R_K,

as c **α**·**A**_K. The current density that it induces is, per unit of
α² m_b and in GIMIC's sign convention, the tensor T_ab(r) of equation (1)
with D^(b) the first-order density matrix for the moment along b. Its
magnetic field at another nucleus L,

    K_LK(a,b) = α⁴ ∫ [ r_L × T^(b)(r) ]_a / r_L³ d³r,    T^(b)_a = T_ab,        (3)

is the reduced indirect spin–spin coupling tensor. In the four-component
theory this one integral is the whole coupling: the Fermi-contact,
spin-dipole and paramagnetic spin–orbit terms of the non-relativistic theory
are all part of c **α**·**A**_K, and the diamagnetic term comes from the
negative-energy states or, with magnetic balance, from the term below. There
is no gauge origin, so there are no London orbitals (λ = 0).

With restricted magnetic balance (μ = 1) the small-component basis functions
depend on the moment as they depend on a field in version 2, with the vector
potential of the nucleus in place of ½ B × ρ_k. The current is equation (2)
with λ = 0 and

    ½ (e_b × ρ_k)   replaced by   (e_b × r_K) / r_K³,                           (4)

which is the same for all basis functions k. N and S^n are the matrices of
version 2.

### File layout

    line 1      GIMIC-XDENS4C 4
    line 2      n
    line 3      μ                    (0: RKB, 1: RMB)
    line 4      number of nuclei
    line 5      their atom numbers, counted from 1 as in MOL
    then        N, S^x, S^y, S^z     (4 matrices; only if μ = 1)
    then        for each nucleus, for b = x, y, z:
                A^b, B^{b,x}, B^{b,y}, B^{b,z}      (12 matrices per nucleus)

with the matrix layout, basis order and normalisation of version 1. The
response is per unit of α² m: GIMIC multiplies by α⁴ in (3), as it does for
the non-relativistic `XDENS_NUC`. `xdens4c_nuc.json` has the entries of
`xdens4c.json` that apply, `"version": 4`, `"nuclei"`, the current tensor at
the reference points for each nucleus (`reference.T[nucleus][point][a][b]`)
and, under `couplings`, the analytic coupling tensors of
`pyscf.prop.ssc.dhf` for every pair with a perturbing nucleus of the file.

### In GIMIC

`nucleus=K` with `xdens4c="XDENS4C_NUC"` reads the twelve matrices of
nucleus K and N, S; `magnet` is the direction of the moment. The current is
evaluated by the routines of versions 1 and 2 with the replacement (4)
(`add_4c_v2`). With `Essential.prop=on` on an integration grid the couplings
(3) with the other nuclei are printed as "four-component (all terms)", with
the tensor, the isotropic value, J in Hz and the contributions of the atoms,
and the integrand is written to `ssc_<L>_<K>.vtu` as in the non-relativistic
case (`doc/nuclear-moment.rst`). The shielding by reciprocity is not printed
and `xdens_nuc_spin` is refused: the spin terms are in the current already.
A file of versions 1 to 3 is refused with `nucleus`, and a version 4 file
without it.

`gimic-prepare --mode 3d` or `--mode shielding` with `--nucleus K` takes
`XDENS4C_NUC` when there is no `XDENS_NUC` in the directory, or with
`--four-component`.

### Reference implementation

    xdens4c.py molecule.xyz outdir --basis BASIS --nuclei 1 2 [--balance RKB]
    xdens4c.py molecule.xyz outdir --basis BASIS --nuclei 1 2 --xc pbe0 [--grid 5]

or `xdens4c.export_nuclear(mf, outdir, nuclei, balance='RMB')` from Python.
The response is that of `pyscf.prop.ssc.dhf` (mariavd/pyscf-properties) with
the coupled equations solved in the real-linear form, and the exporter checks
the residual in the full space of virtual spinors, positive and negative
energy.

With `--xc` (a `dft.dks.DKS` object from Python) the response is that of
`pyscf.prop.ssc.dks`: Dirac–Kohn–Sham with LDA and GGA functionals and
global or range-separated exact exchange. A nuclear moment is odd under time
reversal, so in a closed shell it changes no density, only the spin
magnetisation and the current. The induced potential is therefore the
exact-exchange part and the spin (triplet) kernel of the functional; there
is no Coulomb term. `--spin-density` (`spin_density=`) chooses the definition
of the spin density in that kernel, `betasigma` (default, as in PySCF's
shieldings) or `sigma` (DIRAC, ReSpect). Meta-GGAs are refused: their kinetic
energy density depends on the vector potential of the nucleus, which is not
implemented. GIMIC reads the file as before; nothing in the format depends on
the method. `xdens4c_nuc.json` records the functional, the grid and the
definition.

The magnetic balance of that module is an approximation: the response is
solved in the kinetically balanced basis, and the part of the magnetically
balanced functions that this basis already describes is taken out afterwards.
The result is not exactly symmetric in the two nuclei.

### Verification

Water, Dirac–Coulomb Hartree–Fock, 6-31G unless noted.

| check | result |
|---|---|
| matrices of the file against the four-component trace with explicit Dirac matrices, at 10 points | 1e-15 relative |
| GIMIC's current against the same trace (RMB 6-31G, RKB STO-3G; with and without screening) | 5e-9 a.u. of 12 |
| integral (3) on a fine grid (PySCF level 6) against `pyscf.prop.ssc.dhf`, RKB | 3e-8 relative |
| the same with RMB (paramagnetic and diamagnetic part separately) | 3e-8 and 1e-5 relative |
| GIMIC's integral (3) on the coarse grid of the test suite against `pyscf.prop.ssc.dhf` | 3e-3 of 51.4 × 10^19 T² J⁻¹ |
| speed of light × 20: (3) against the non-relativistic DSO + PSO + FC + SD of `pyscf.prop.ssc.rhf` | 4e-4 of 14.47 a.u./α⁴, falling as 1/c² |
| K(H,O) from the moment of O against K(O,H) from the moment of H, RMB | 51.3883 and 51.3935: the approximation above; equal with RKB |

RKB and RMB differ by 4 % for the O–H coupling in this small contracted
basis set (49.40 and 51.39), so RMB is the default.

Against other programs (H2O, H2S, H2Se, H2Te; point nuclei, uncontracted
dyall.v2z; isotropic K(X,H) and K(H,H)):

| check | result |
|---|---|
| `pyscf.prop.ssc.dhf` with RKB against DIRAC 24 | 1e-5 relative or better (−20.7081 and −20.7083 for H2Te) |
| the same with RMB against ReSpect | 2e-5 (H2O) to 2.8e-3 (H2Te, moment on Te); H–H 1e-4 |
| GIMIC's integral against the analytic value, default grid (86 to 302 angular points) | below 1e-3 for all; 8e-4 for the moment on Te |
| the same with 302 to 974 angular points, radial precision 1e-14 | 1.5e-4 for the moment on Te |
| RMB, moment on X against moment on H (the approximation) | 2e-6, 3e-6, 5e-5, 2e-4 |
| RKB against RMB, isotropic / largest component | about 1e-3 / 2 to 3 % |

Kohn–Sham (water, 6-31G, RMB, PySCF grid level 3):

| check | result |
|---|---|
| `ssc.dks` with 100 % exact exchange against `ssc.dhf` | 1e-7 relative |
| LDA response against a finite nuclear moment in the SCF (STO-3G) | 2e-5 relative; the two spin-density definitions differ by 1e-4 and are told apart |
| non-relativistic limit (c × 2, 4, 8) against `pyscf.prop.ssc` RKS with all four terms; LDA, PBE, PBE0 | difference falls as 1/c² |
| residual of the response equations in the exported solution | 1e-13 |
| GIMIC's integral against the analytic O–H coupling, LDA | 29.638550 against 29.638733 (moment on O), 29.643989 against 29.643993 (moment on H) |
| the same, PBE0 | 32.573955 against 32.574160, 32.579411 against 32.579418 |

For H2Se and H2Te with the moment on H, GIMIC's integral converges to the
mean of PySCF's two RMB values rather than to the one for that direction
(8e-5 for H2Te); the reason is not known. The table of couplings is in
`doc/nuclear-moment.rst`.

### Limits

- Closed shells; Dirac–Coulomb Hartree–Fock, or Kohn–Sham without meta-GGAs.
  The Kohn–Sham couplings have not yet been compared with another program.
- Point magnetic dipoles. The current is singular at both nuclei and the
  integrand of (3) changes sign close to nucleus L. The default numgrid grid
  of `gimic-prepare` is sufficient up to Te (table above); the positive and
  negative contributions that GIMIC prints converge more slowly than their
  sum.
- The Dirac equation has g_e = 2: compare with non-relativistic couplings
  computed with g_e = 2, not with GIMIC's non-relativistic spin terms, which
  use the full g_e (0.23 % larger).
- The basis-set demands are those of the Fermi-contact term: tight s
  functions, uncontracted sets.
