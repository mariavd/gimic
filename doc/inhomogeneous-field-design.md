# Anapole moments and nuclear-moment currents — design

Status: Part A is implemented (`anapole_property` in
`src/fgimic/jfield.f90`, documented in `doc/anapole.rst`). Part B is
implemented too (`nucleus=K`, `nuclear_property` in `src/fgimic/jfield.f90`,
densities from PySCF through `pyscf2gimic.py --nuclei`, documented in
`doc/nuclear-moment.rst`, which also has the outcome of the validation
below). Part C is a proposal.

Checks done for Part A:

- The derivation was checked symbolically (SymPy) on an explicit
  divergence-free model current: curl A = B and curl B = C; the three forms
  of the anapole moment agree; the energy is -C.a; an origin shift d changes
  a by -1/2 d x m.
- Benzene, origin at the centre: every element is zero in all eight
  printed decimals (inversion symmetry).
- Benzene, origin moved by 1 bohr along x: a(2,3) = -10.4215 au, equal to
  chi_zz/2 as predicted. a(3,2) = 3.610 au against the predicted
  -chi_yy/2 = 3.636 au, a difference of 0.7 %. The prediction assumes a
  conserved current, so leakage of the current in this basis set is the
  likely cause; that has not been tested separately (the coarser grid of
  the `gimic-prepare` test gives 3.531 au, so the grid matters as well).
  This case is the test `test/benzene/anapole`.
- Cyclooctatetraene (D2d, `test/cot`): a_xx = -a_yy = -2.2654 au, a_zz and
  all other elements zero to 1e-13 au. This is the form a pseudotensor must
  have in D2d with the twofold axes along x and y, and the trace is zero as
  it must be for an achiral molecule.

- H2O2 (r(OO) 1.475 Å, r(OH) 0.950 Å, OOH 94.8°, dihedral ±111.5°; XDENS
  from Turbomole in what appears to be def2-TZVP, C2 axis along z, origin at
  the centre of the nuclei): isotropic value -0.0111 au for +111.5° and
  +0.0111 au for -111.5°; the tensors of the two enantiomers are related
  exactly as a pseudotensor requires, and the tensor has the form required
  by C2. a_zz = -0.309, a_xx + a_yy = 0.275 au. Moving the origin by 1 bohr
  changes the isotropic value by up to 0.002 au (about 20 %), so this basis
  set is too small for a converged isotropic value.

Comparison with published values: Sen and Tellgren (arXiv:1803.04776,
Table VIII; values read from the TeX source) give for H2O2 at a dihedral
angle of 120° (HF) the mixed tensors M (energy derivative), M' (derivative
of the induced magnetic moment with respect to the curl) and M'' (derivative
of the induced anapole moment with respect to the uniform field). Their
anapole moment is -1/3 int r x (r x j), twice ours, and their first index is
the field, so our tensor corresponds to half the transpose of theirs.
Geometry from their supplementary information (bohr):
H (0.902593, -1.563337, -1.726149), H (0.902593, 1.563337, 1.726149),
O (0, 0, -1.407846), O (0, 0, 1.407846); origin at the O-O midpoint.

GIMIC, HF/aug-cc-pVQZ (contracted, Turbomole, GIAO), against their
Lu-aug-cc-pVQZ values halved and transposed:

| element | GIMIC | from M' | from M | from M'' |
|---|---|---|---|---|
| xx | -0.2679 | -0.2685 | -0.2835 | -0.2830 |
| yy | 0.2327 | 0.2335 | 0.2505 | 0.2490 |
| zz | -0.0175 | -0.0175 | -0.0175 | -0.0175 |
| yz | 0.3434 | 0.3455 | 0.3495 | 0.3485 |
| zy | -0.2088 | -0.2095 | -0.2095 | -0.2110 |
| isotropic | -0.0175 | -0.0175 | -0.0168 | -0.0172 |

The signs agree for the same enantiomer, and the mirror image gives the
opposite sign of the diagonal. All elements agree with M' to 0.6 %. Against
M and M'' the two large diagonal elements are 5.5 % and 7 % smaller. M and
M'' agree with each other; only M' differs from them. Moving the origin by
(1,1,1) bohr changes the isotropic value by 0.7 %.

The difference to M and M'' is not a basis-set effect on our side and is not
explained:

- With the basis set uncontracted, as in the paper, GIMIC gives the same
  tensor (table below).
- In the paper's own tables M - M' is nearly the same in every basis set,
  from STO-3G to aug-cc-pVQZ, contracted or not, with or without London
  orbitals (about -0.03 in xx, +0.033 in yy, +0.008 in zy, in their units),
  although the three tensors should coincide in the basis-set limit.
- Their tables are generalised Hartree-Fock with spin. For a closed-shell
  singlet the spin terms should not contribute to the mixed tensor (the
  uniform field couples to the total spin, which gives zero on a singlet),
  so spin is not an obvious explanation. This argument is ours and has not
  been checked with the authors.

By its definition GIMIC's tensor is the anapole moment induced by a uniform
field, which is M''; numerically it reproduces M'. This is an open question
for the authors of the paper.

Basis-set dependence at the same geometry and origin (HF, densities from
PySCF with `tools/pyscf2gimic` of PR 21, the numgrid grid of the
aug-cc-pVQZ run; au). The origin test is the change of the isotropic value
when the origin moves by (1,1,1) bohr, relative to the value.

| basis set | xx | yy | yz | zy | isotropic | origin test |
|---|---|---|---|---|---|---|
| def2-TZVP | -0.2595 | 0.2311 | 0.2685 | -0.1732 | -0.01501 | 31 % |
| def2-TZVPD | -0.2618 | 0.2294 | 0.3359 | -0.2105 | -0.01627 | 5.0 % |
| aug-cc-pVTZ | -0.2688 | 0.2345 | 0.3415 | -0.2064 | -0.01744 | 2.1 % |
| aug-cc-pVQZ | -0.2679 | 0.2328 | 0.3439 | -0.2090 | -0.01753 | 0.7 % |
| aug-cc-pVQZ, uncontracted | -0.2679 | 0.2328 | 0.3439 | -0.2090 | -0.01754 | 0.6 % |
| aug-cc-pVQZ, Turbomole | -0.2679 | 0.2327 | 0.3434 | -0.2088 | -0.01754 | 0.7 % |
| def2-QZVPD | -0.2679 | 0.2330 | 0.3438 | -0.2091 | -0.01724 | 1.9 % |
| d-aug-cc-pVDZ | -0.2689 | 0.2332 | 0.3421 | -0.2110 | -0.01695 | 17 % |
| d-aug-cc-pVTZ | -0.2687 | 0.2328 | 0.3431 | -0.2085 | -0.01768 | 1.4 % |
| d-aug-cc-pVQZ | -0.2684 | 0.2329 | 0.3439 | -0.2089 | -0.01760 | 0.4 % |

PySCF and Turbomole densities give the same tensor. Diffuse functions
matter more than the cardinal number: aug-cc-pVTZ is within about 1 % of
aug-cc-pVQZ in the large elements (3 % in the small zz) and 0.5 % in the isotropic value, def2-TZVPD
within 2.5 % in the elements and 7 % in the isotropic value, and def2-TZVP
without diffuse functions is not usable. The integrand weights the current
with r squared, and the isotropic value is a small remainder of large
elements of opposite sign, so it is the most sensitive number. The
d-aug-cc-pVXZ and def2-QZVPD rows were added on a suggestion by a
colleague: the large elements agree within about 1 % from d-aug-cc-pVDZ on
(zz, which is small, is 13 % off there), the
isotropic value settles at about -0.0176 au, and the origin test falls with
the basis set (17, 1.4, 0.4 %), so it reflects the non-conservation of the
current in the finite basis. The grid built for aug-cc-pVQZ was used for
all rows; a grid built for d-aug-cc-pVDZ gives the same tensor to 1e-6 au.
One molecule and Hartree-Fock only; aug-cc-pV5Z was not run. The gap to
M and M'' remains in every basis set.

Note on the input: the `MOL` file of this run listed the contractions in the
order of the Turbomole basis file, with the diffuse functions of the aug-
set after the g functions. GIMIC assigns the angular momentum by position,
so the shells were misassigned (electron count 18.013, magnetizability
-5.69 au instead of -3.88 au). The values above are from the `MOL` file
with the contractions sorted by angular momentum.

## Why

GIMIC contracts a current-density tensor with one constant field vector
(`jvector` in `src/libgimic/jtensor.F90`), so it describes the response to a
uniform magnetic field only. Two questions go beyond that:

1. **Anapole moments in chiral molecules.** A uniform field induces an
   anapole (toroidal) moment in a chiral molecule, and a field with a
   non-zero curl induces a magnetic dipole moment. Both are described by the
   same tensor, the anapole magnetizability.
2. **The current induced by a nuclear magnetic moment**, the response to the
   strongly inhomogeneous dipole field of one nucleus.

The two need very different amounts of work, and the first needs much less
than "inhomogeneous fields" suggests.

## Summary

| Part | What | New input from the QM program | Work in GIMIC |
|---|---|---|---|
| A | Anapole magnetizability and its density from the uniform-field current | none, the usual `XDENS` | small: one more integrand in `get_property` |
| B | Current induced by a nuclear magnetic moment | perturbed densities for the moment of nucleus K (three per nucleus) | moderate: reader, a second diamagnetic term, output |
| C | Current induced by a field with a gradient or curl | perturbed densities for the field-gradient components | as B, plus a gauge question; deferred |

Recommended order: A, then B, and C only if the pictures of A and B call
for it.

## Part A — anapole magnetizability from the uniform-field current

### Formulation

A field that is linear in space with only the antisymmetric part of its
gradient, B(r) = ½ C × r with C = ∇ × B, has the vector potential
A(r) = −⅓ r × B(r) = −⅙ r × (C × r). The first-order energy of a current
density J in it is −∫ J·A d³r = −C·a, with the anapole moment

    a = ⅙ ∫ r × (r × J(r)) d³r                                  (1)

For a conserved stationary current (∇·J = 0, J = 0 at infinity) this is
equal to −¼ ∫ r² J d³r and to the usual toroidal dipole
(1/10) ∫ [(r·J) r − 2 r² J] d³r.

Inserting the current that GIMIC already computes, J_α(r) = 𝒥_α^{B_β}(r) B_β,
gives the anapole magnetizability

    a_αβ = ⅙ ∫ [ r × (r × 𝒥^{B_β}(r)) ]_α d³r                    (2)

so that a = a·B. By the symmetry of the mixed second derivative of the
energy, the same tensor gives the magnetic moment induced by a curl C. The
tensor is therefore available **without any response to an inhomogeneous
field**: it is one more moment of the uniform-field current, next to the
magnetizability (first moment, ½ r × J), which `get_property` already
integrates.

### Origin dependence

Moving the origin by d changes the tensor by −½ ε_αγδ d_γ χ_δβ, where χ is
the magnetizability. χ is symmetric, so the trace is unchanged: the
isotropic anapole magnetizability ā = ⅓ Tr a does not depend on the origin.
It is a pseudoscalar, zero for achiral molecules and of opposite sign for
the two enantiomers. This holds for an exactly conserved current. In a
finite basis the current leaks slightly, so the spread of ā over two or
three origins is a useful measure of the quality of the calculation and is
printed.

The individual tensor elements and the density (below) depend on the
origin. The default origin is the centre of the nuclei (the mean of their
positions), with a keyword to set it.

### The anapole density

The integrand of (2) is written per grid point, as is done for the
shielding and magnetizability densities: the three diagonal elements and
their mean, ā(r). In ParaView it shows where in a chiral molecule the
isotropic anapole magnetizability comes from, with positive and negative
contributions summed separately as for the shieldings.

Two caveats belong in the documentation. The density depends on the origin
even though its integral ā does not. And the forms (1), −¼ r² J and the
toroidal form have the same integral but different densities; form (1) is
used because it follows directly from the energy expression.

### Changes

- `src/fgimic/jfield.f90`, `get_property`: after the magnetizability loop,
  the same loop over the grid points with the integrand of (2), using the
  tensors `jtens` that are already in memory. Note the sign convention there
  (`bb = -1`), which the new integrand must share.
- Keywords in `Properties`: `anapole=on|off` (default off) and
  `anapole_origin` (default: the centre of the nuclei).
- Output: the tensor, ā, the positive and negative parts, the atomic
  contributions, the origin test; `anapole.vtu` with ā(r) and the diagonal
  elements. Binary `.vtu` as decided for the shielding densities.
- `gimic-prepare --mode shielding --anapole [--anapole-origin X Y Z]` runs
  it in one command.

### Validation

1. Benzene (`test/benzene/magnetizability`): every element is zero by
   inversion symmetry. A null test for the implementation and the grid.
2. A small chiral molecule with published values, for example H2O2 at a
   fixed dihedral angle: compare ā with Tellgren and Fliegl (finite linear
   fields) and with the Lazzeretti group's response values. Done against
   Sen, Lange and Tellgren, see the comparison at the top of this note.
3. Both enantiomers: ā changes sign, magnitude equal to grid precision.
4. Origin test as above, with and without GIAOs.

## Part B — current induced by a nuclear magnetic moment

### Formulation

The moment m_K of nucleus K has the vector potential
A_K(r) = α² m_K × r_K / r_K³ (atomic units, r_K = r − R_K). The induced
current is, per unit moment,

    𝒥_α^{m_Kβ}(r) = paramagnetic part from D^{m_Kβ}  −  ρ(r) ∂A_Kα/∂m_Kβ   (3)

- The paramagnetic part has the same form as GIMIC's existing
  common-gauge-origin term (`ct(m,b) = ZETA*ppd` in `contract`), with the
  perturbed density D^{m_Kβ} (response to the PSO operator) in place of
  D^{B_β}.
- The diamagnetic part uses A_K instead of ½ B × r: the factor
  `this%rho = ½ r` becomes α² r_K / r_K³.
- There is no gauge origin to choose, since A_K is fixed by the nucleus and
  vanishes at infinity. The GIAO terms (`prsp1`, `prsp2`) do not apply and
  are skipped.

### Input

Three perturbed density matrices per nucleus of interest, in the AO basis,
in the layout of `XDENS`. This is the real cost of Part B: the programs that
solve for the PSO response (it is needed for spin–spin coupling constants)
do not write these matrices in GIMIC's format today. Which program to
interface first, and whether it can export them without source changes, is
open and has not been checked (see "Open questions").

### Changes

- `src/libgimic/dens.f90`: read a file with 3·N perturbed densities and a
  header naming the nuclei; `get_pdens` takes the nucleus index.
- `src/libgimic/jtensor.F90`: a perturbation type on `jtensor_t`
  (`uniform` | `nuclear`); `contract` and `ctensor_batch` pick the
  diamagnetic factor from it and skip the GIAO terms for `nuclear`.
- `src/fgimic`: the field vector becomes the direction of m_K; grids,
  integration planes, profiles and the 3D output work unchanged on the new
  tensor. The 1/r_K² singularity of the diamagnetic term at the nucleus
  needs the same care as the shielding density (no grid point on the
  nucleus).
- The CUDA path (PR 19) contracts the same tensors; it is left on the
  uniform-field case until Part B works on the CPU.

### Validation

1. Reciprocity: the magnetic moment of the induced current,
   ½ ∫ r × 𝒥^{m_K} d³r, equals minus the transposed shielding tensor of
   nucleus K, computed with a common gauge origin in the same basis. This
   ties Part B to the existing shielding-density integration.
2. ∫ 𝒥^{m_K} d³r = 0 and a small divergence (`divj`).
3. Pictures against the nuclear-moment currents plotted by DIRAC for a
   small molecule.

## Part C — currents induced by a field gradient (deferred)

To see the current that a curl C or a general field gradient induces, GIMIC
needs the perturbed densities for the operator built from
A(r) = −⅓ r × B(r), with the diamagnetic term −ρ(r) A(r). The machinery is
that of Part B. Two things make it harder: no production program is known
to export these response densities (LONDON treats such fields with finite
field strengths instead), and GIAOs as used in GIMIC are defined for a
uniform field, so the result would be gauge-origin dependent or need a
CTOCD-type scheme. The number Part C would deliver, the anapole
magnetizability, is already available from Part A.

## Open questions

- (M) Which definition and units of the anapole magnetizability to print,
  so that the numbers compare directly with the papers you use.
- Why the published M and M'' differ from M' (and from GIMIC) by an amount
  that does not depend on the basis set; a question for the authors.
- Decided: PySCF supplies the nuclear-moment perturbed densities
  (`pyscf2gimic.py --nuclei`, file `XDENS_NUC`). The reader in GIMIC is not
  written yet.
- (call) Default origin for the anapole density: implemented as the centre
  of the nuclei; centre of mass or of the grid are alternatives.

## References

- E. I. Tellgren, H. Fliegl, "Non-perturbative treatment of molecules in
  linear magnetic fields: Calculation of anapole susceptibilities",
  J. Chem. Phys. 139, 164118 (2013).
- S. Sen, K. K. Lange, E. I. Tellgren, "Non-perturbative calculation of
  orbital and spin effects in molecules subject to non-uniform magnetic
  fields", arXiv:1803.04776.
- P. Lazzeretti and co-workers on the anapole magnetizabilities of chiral
  molecules, e.g. "Computational study of basis set and electron correlation
  effects on anapole magnetizabilities of chiral molecules".
- DIRAC manual, visualisation module (currents induced by a nuclear
  magnetic dipole).
