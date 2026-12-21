# Four-component current densities: the `XDENS4C` file format

Status: experimental, version 1. Approved as the interface for the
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

- closed-shell Dirac–Coulomb Hartree–Fock,
- a basis that does not depend on the field: restricted kinetic balance (RKB)
  and a common gauge origin.

This model depends on the gauge origin and converges slowly with the basis
set. It is meant for testing the interface. London orbitals and magnetic
balance need additional terms (see "Later versions").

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

## The JSON file

`xdens4c.json` carries what a reader needs to refuse a wrong file and what a
person needs to reproduce the calculation. Required keys:

| Key | Content |
|---|---|
| `format` | `"GIMIC-XDENS4C"` |
| `version` | `1` |
| `experimental` | `true` |
| `hamiltonian` | `"Dirac-Coulomb"`; with `ssss`: `"full"` |
| `method` | `"DHF"` |
| `balance` | `"RKB"` |
| `gauge` | `"common origin"`; with `gauge_origin_bohr`: three numbers |
| `response` | `"coupled"` |
| `c_au` | speed of light used |
| `nuclear_model` | `"point"` or `"gaussian"` |
| `charge`, `nelectron` | integers |
| `nbas_cart` | the `n` of `XDENS4C` |
| `programs` | names and revisions, e.g. PySCF and pyscf-properties commits |
| `checks` | see below |
| `reference` | see below |

`checks` records the quality of the calculation: SCF energy, SCF thresholds
(`conv_tol`, `conv_tol_grad`), the relative residual of the response
equations for each field direction, the number of large- and small-component
functions removed by the overlap cutoff, Tr(S D^(b)) and the error of the
differentiated idempotency condition. An exporter must refuse to write the
file when the SCF gradient threshold is looser than 1e-7 or the relative
response residual is above 1e-8.

`reference` holds a few off-axis points (bohr) with all nine components of T
computed by the exporter directly from the spinors. A reader's test
evaluates equation (1) at the same points and must agree to 1e-10 relative.
This catches any error in order, normalisation or sign.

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
xdens4c.py hof.xyz hof --basis 6-31g* [--gauge X Y Z]
```

runs the DHF calculation (SCF thresholds 1e-12 and 1e-7), solves the RKB
response with a common gauge origin (bohr, default the coordinate origin),
checks the matrices against the four-component trace at the reference points
and writes `MOL`, `XDENS4C` and `xdens4c.json` into a new directory. From
Python, `xdens4c.export(mf, outdir, gauge)` does the same for a converged
`scf.dhf.DHF` object. In the GIMIC input, `xdens4c="XDENS4C"` replaces
`xdens`; GIAOs and spherical functions are switched off. Current plots,
integration and `prop=on` (shieldings and magnetizability by integration)
work as usual; the electron count is not checked, the current is computed on
the CPU, and open shells, `nucleus`, `calc=edens` and the rotational
properties are refused.

`test/four-component` (HOF, DHF/6-31G*) checks GIMIC against the
four-component trace at the reference points for fields along x, y and z,
with and without screening (within 1e-9 a.u., the precision of the `.vtu`
file), and the shieldings by integration (gimic-prepare grid, angular 50–194,
radial precision 1e-10) against the analytic DHF shieldings of PySCF with
the same gauge origin (within 3e-3 ppm on all nine diagonal elements; F about
490 ppm).

## Later versions

London orbitals and restricted magnetic balance make the basis depend on the
field. The current then has two more terms, in which the derivative of the
basis functions is contracted with the unperturbed density,

    ρ^(b) = Φ D^(b) Φ† + Φ^(b) D⁰ Φ† + Φ D⁰ Φ^(b)† ,

and D^(b) contains the contribution of the overlap derivative. In the scalar
⊗ spin basis the derivative of a London phase is a position-dependent
factor on a scalar function, which GIMIC already handles, and the magnetic
balance term adds a contraction without a gradient. A later version will add
the matrices of the unperturbed density and of these terms, and the keys
`balance: "RMB"` and `gauge: "London"`. Readers of version 1 must refuse
such files.

The same layout, without the small component, can carry two-component (X2C)
densities once the transformed current operator is defined.
