# Two-component current densities: the `XDENS_2C` file format

Status: experimental, versions 1 (closed shells) and 2 (open shells, see
"Version 2: open shells" at the end). This document is the specification that the
exporter (`tools/pyscf2gimic/xdens2c.py`, PySCF) and the evaluator (GIMIC
keyword `xdens2c`) are written against.

## Purpose

Relativistic two-component (2c) methods such as X2C describe each orbital by
two complex components, spin up and spin down. With spin–orbit coupling a
magnetic field induces a spin density even in a closed shell, and its curl is
a current. The scalar `XDENS` file has no place for it. `XDENS_2C` holds the
spin-free and the three spin density matrices, at zero field and to first
order in the field.

What GIMIC computes from it is the **Pauli current**: the non-relativistic
current operator, including the electron spin, with relativistic orbitals. The
operator is not transformed together with the orbitals. This picture-change
error is largest near heavy nuclei; see "Limits".

## Definitions

Atomic units. χ_μ are the real scalar basis functions of `MOL`, in GIMIC's
order and normalisation. The density matrix of the occupied two-component
orbitals is D_{sμ,tν} = Σ_i C_{sμ,i} C*_{tν,i} (s, t = spin up, down), and

    P^0 = D_↑↑ + D_↓↓ ,          P^x = D_↑↓ + D_↓↑ ,
    P^z = D_↑↑ − D_↓↓ ,          P^y = i (D_↑↓ − D_↓↑) .

The density is n = Σ_μν χ_μ P^0_μν χ_ν and the spin density (twice the spin
angular momentum) s_k = Σ_μν χ_μ P^k_μν χ_ν. A field **B** enters as
+½ **B**·(**L** + **σ**), and P_{,b} = dP/dB_b. The spin axes x, y, z are those
of the coordinates in `MOL`.

For a closed shell, P^0 and the P^k are Hermitian and time reversal leaves

|              | P^0                        | P^x, P^y, P^z              |
|--------------|----------------------------|----------------------------|
| zero field   | real, symmetric            | imaginary, antisymmetric   |
| d/dB_b       | imaginary, antisymmetric   | real, symmetric            |

GIMIC checks this (to 10⁻⁶, relative to the largest element of the block or
1) and stops if it does not hold.

## Current

In GIMIC's convention the tensor T_ab is the *particle* current along a per
unit field along b, i.e. minus the charge current:

    **j** = Im Σ_i ψ_i† ∇ψ_i + n **A** + ½ ∇ × **s** ,

with **A** = ½ **B** × (**r** − **G**). The factor ½ is g/4 with g = 2. The
first two terms are the orbital current and the third the spin current. The
sign of the spin current was confirmed against four-component currents, see
"Checks".

**Common gauge origin G** (`lambda` = 0):

    T_ab = Σ_kl (Im P^0_{,b})_kl χ_l ∂_a χ_k + ½ n [e_b × (r − G)]_a
           + ½ ε_amn ∂_m s_{n,b} ,        s_{n,b} = Σ_kl χ_k (Re P^n_{,b})_kl χ_l .

**London orbitals** (`lambda` = 1), χ_k exp[−(i/2)(**B** × **R**_k)·**r**]:
the orbital part is the non-relativistic GIAO expression with P^0. The spin
density gains a term from the zero-field spin matrices, which is easily
overlooked because the zero-field spin *density* is zero:

    s_{n,b} = Σ_kl χ_k χ_l [ (Re P^n_{,b})_kl − ½ (f_k − f_l) (Im P^n)_kl ] ,
    f_k = (r × R_k)_b .

The curl acts on the whole expression, including f.

## Files

| File | Content |
|---|---|
| `MOL` | Geometry and basis set, as for a scalar calculation (Turbomole flavour, Cartesian functions). |
| `XDENS_2C` | The matrices. |
| `xdens2c.json` | Hamiltonian, producer, conventions, checks, SHA-256 checksums of the other two files and reference values of T at a few points. GIMIC does not read it. |

`XDENS_2C` is a text file:

    GIMIC-XDENS2C 1        magic word, format version
    2c_pauli               density type
    n                      number of Cartesian basis functions
    lambda                 1: London orbitals, 0: common gauge origin
    Gx Gy Gz               gauge origin in bohr (ignored for lambda = 1)

followed by 32 n × n matrices, in column order: for zero field and then
d/dB_x, d/dB_y, d/dB_z, the matrices P^0, P^x, P^y, P^z, each as its real part
and then its imaginary part. The parts that vanish are written as zeros. There
are no prefactors; in particular not the −2 of the perturbed matrices in
`XDENS`.

The density type is there so that a later format for picture-change-corrected
densities cannot be mistaken for this one. (Picture-change-corrected
densities of the `x2c-giao` producer are written in the existing `XDENS4C`
format, see "Picture-change correction".)

## Using it

    xdens2c.py hbr.xyz hbr --basis cc-pvdz-dk --producer x2c
    xdens2c.py hbr.xyz hbr --basis unc-cc-pvdz --producer x2c-giao --xc PBE0
    xdens2c.py hbr.xyz hbr --basis unc-cc-pvdz --producer 4c

and in `gimic.inp`, instead of `xdens`:

    basis="MOL"
    xdens2c="XDENS_2C"
    xdens2c_current=total        # or orbital, spin

`gimic-prepare` writes these inputs when the directory holds `XDENS_2C` and
neither `XDENS` nor `XDENS4C`, or with `--two-component`. `--pauli-part
orbital` or `spin` selects a part of the current; for an open-shell file
`--part` and `--temperature` work as for `XDENS4C`. It checks the files against
the checksums in `xdens2c.json` and refuses `--openshell`, `--mode stagnation`
and the properties listed under "Limits".

`xdens2c_current` and `xdens2c_part` are refused without `xdens2c`, and
`xdens4c_part` without `xdens4c`: a selection for the other kind of file
would otherwise be ignored. The JSON file of the `x2c-giao` producer records
the number of orbitals of the SCF against the number of basis functions and
the smallest eigenvalue of the overlap matrix; the export stops if PySCF has
left out nearly dependent combinations of basis functions.

Producers:

- `x2c`: Hartree–Fock with PySCF's one-electron spin–orbit X2C core, common
  gauge origin, with an X2C transformation that does not respond to the field.
  For development and tests. The currents depend on the gauge origin, and GIMIC
  stops unless the input has `Advanced.allow_common_origin=on`.
- `x2c-giao`: closed-shell Hartree–Fock or Kohn–Sham with the one-electron
  spin–orbit X2C Hamiltonian and London orbitals. The transformation is that
  of the one-electron Dirac equation with restricted magnetic balance and
  follows the field. The two-electron interaction is the untransformed Coulomb
  interaction, so the spin–orbit coupling is that of the bare nuclei, without
  the screening by the other electrons. By default (`--screening snso`) it
  is therefore reduced with the screened-nuclear spin–orbit factors of
  Boettger (see "Screened spin–orbit coupling" below); `--screening none`
  switches that off. The spin-density response of a
  functional is the noncollinear (triplet) kernel. `--spin-free` drops
  the spin-dependent part of the Hamiltonian after the decoupling. This is not
  the usual spin-free X2C, where it is dropped before: the total energies
  differ (0.04 hartree for HBr, 0.56 for HI, uncontracted STO-3G), the currents
  through the bond agree within 10⁻⁴ nA/T. The basis set may be contracted:
  the Dirac equation is then solved in the primitive functions and the
  two-component Hamiltonian is contracted afterwards, as in PySCF's X2C. With
  `--picture-change` the producer writes picture-change-corrected
  densities instead, see "Picture-change correction" below.
- `4c`: a four-component Dirac–Hartree–Fock or Dirac–Kohn–Sham calculation
  with coupled response, brought to two-component form with its converged Fock
  matrix (as in molecular mean-field X2C) and including the response of the
  transformation to the field. London orbitals by default. The back
  transformation returns the four-component density matrices to rounding
  error, so the difference between this current and that of `XDENS4C` is the
  picture-change error of the current operator and nothing else.

## Limits

- The producers `x2c-giao` and `4c` take LDA, GGA and global hybrid
  functionals; meta-GGA and range-separated ones are refused.
- Closed shell means a time-reversal symmetric reference, not only zero spin
  and an even number of electrons. A broken-symmetry determinant (opposite
  spins on the two atoms of a stretched bond) has both, and the closed-shell
  response equations do not hold for it. The exporter measures the time-odd
  part of the reference density matrix relative to the whole (10⁻¹⁵ for a
  closed shell, 0.7 for H2 at 4 bohr with opposite spins), refuses above
  10⁻⁶ before the response is solved, and writes the value to the JSON file
  as `time_reversal_defect`. Before 28 December 2026 such a reference was
  refused only when the files were written, and a direct call of the
  response functions returned meaningless matrices.
- Version 1 is for closed shells; for molecules with unpaired electrons see
  "Version 2: open shells". `openshell` (which is for non-relativistic alpha
  and beta densities), `calc=edens`, `diamag=off` and `paramag=off` are
  refused.
- `rotational_g` and `spin_rotation` are refused: they use non-relativistic
  relations between the tensors. `nucleus` is refused: the field of a nuclear
  moment acts where the picture-change error is largest.
- Shieldings and magnetizabilities by integration are allowed, but they are
  those of the untransformed operator. The shielding of a heavy nucleus is
  dominated by the region where that operator is wrong. Do not use it.
- With relativistic orbitals and the non-relativistic operator the current is
  not divergence free near heavy nuclei. Keep integration planes and
  streamlines away from them.

## Checks

- `test/two-component`: the tensor against that of the spinors at points, for
  both gauges; the curl of a Gaussian spin density; and, with zero spin
  matrices, the current of `XDENS` to all printed digits.
- HOF, STO-3G, London orbitals, ten points at 0.4–0.7 bohr from the nuclei:
  the largest difference from the four-component current is 3·10⁻⁴ au, where
  the current is up to 0.70 au and its spin part up to 0.09 au. Without the
  spin part the difference is 0.09 au. This fixes the sign and the factor of
  the spin current.
- `tools/pyscf2gimic/check_xdens2c.py` compares the two currents in shells
  around the nuclei and through half planes that cut a bond, from one
  four-component calculation. With `--x2c` it adds the `x2c-giao` calculation.
  Its difference from the current of the `4c` producer is the error of the
  X2C Hamiltonian; the picture-change error of the current operator largely
  cancels.
- `tools/pyscf2gimic/check_x2c_giao.py` checks the `x2c-giao` producer: exact
  results without electron–electron interaction, the energy of PySCF's X2C,
  the exchange–correlation kernel, a shifted and rotated molecule, and the
  non-relativistic limit.

## Picture-change correction

Added 28 December 2026. The `x2c-giao` producer has the decoupling matrix U
of the one-electron Dirac equation and its derivative with respect to the
field, U'. With them the two-component density matrix P and its response P'
go back to the four-component picture,

    D  = U P U†
    D' = U P' U† + U' P U† + U P U'†,

in the spinors of the primitive basis with restricted magnetic balance and
London orbitals. `xdens2c.py ... --producer x2c-giao --picture-change` (from
Python `export_x2c_giao(mf, outdir, picture_change=True)`) writes them as
`MOL`, `XDENS4C` (version 2) and `xdens4c.json` in the output directory,
instead of the `XDENS_2C` files. GIMIC reads them with `xdens4c` and
evaluates the four-component current operator, so the X2C state is no longer
combined with the non-relativistic operator. The remaining difference from a
four-component calculation is that of the X2C Hamiltonian. Nothing in GIMIC
changes for this.

- The basis of `MOL` is the primitive one, also when the calculation used
  a contracted basis set, and the file is as large as that of a
  four-component calculation.
- Not available with `--spin-free` (the spin-dependent part is removed after
  the decoupling, so there is no four-component state that it belongs to).
  With the screening of the spin–orbit coupling (the default) the decoupling
  is that of the screened one-electron problem, because the screening is
  applied to the Dirac matrix before the decoupling.
- Checks: the density integrates to the number of electrons (7·10⁻¹⁵), and
  GIMIC reproduces the exporter's reference points within 3·10⁻¹⁰ au. HF
  molecule, uncontracted STO-3G, shell at 0.03 bohr from F: the current
  differs from the four-component one by 1.5·10⁻² (relative, rms) with the
  Pauli operator and by 2.0·10⁻³ in four-component form, which is the
  difference between the Hamiltonians there (`check_x2c_giao.py`, and
  `check_xdens2c.py --x2c --picture-change` for the table by shells).

## Speed of the `x2c-giao` response

Since 28 December 2026 the response is solved in the scalar basis functions
with the matrices split into their Pauli parts (P = Σ_k P^k ⊗ σ_k), with the
non-relativistic London-orbital integrals of libcint and the
non-relativistic exchange–correlation routines (the kernel of the
closed-shell reference acts on the density as a singlet and on each
component of the spin density as a triplet). The earlier code worked with
spinor integrals and is kept as `x2c_giao_response_spinors` for comparison:
the densities agree to 10⁻¹³ (HBr HF, LDA, PBE0; HI PBE), and the response of
H2S with PBE0 in uncontracted cc-pVDZ took 8.7 s instead of 158.7 s on four
cores.

## Screened spin–orbit coupling

Added 25 December 2026. The one-electron X2C Hamiltonian contains the
spin–orbit coupling of the bare nuclei. The two-electron contributions, which
are left out, have the opposite sign and are not small for light elements:
for the NH2 radical the deviations of g from 2 that spin–orbit coupling
causes come out 54 to 67 % too large (uncontracted cc-pVDZ, against
four-component Hartree–Fock).

`--screening snso` (`xdens2c.py --producer x2c-giao` and `xdens2c_open.py
--producer x2c`; `screening='snso'` in `x2c_core`, `x2c_scf`, `x2c_driver`)
scales the spin-dependent part of W = (σ·π)V(σ·π) in the small-component
block of the one-electron Dirac matrix, before the decoupling, by

    1 − √(Q(l_k)/Z_k) √(Q(l_l)/Z_l)

for the basis functions k and l, with Q = 0, 2, 10, 28 for s, p, d, f and
l(l+1)(2l+1)/3 beyond [J. C. Boettger, Phys. Rev. B 62, 7809 (2000)]. Where
Q(l) is not below the nuclear charge Z, the Q of the highest angular momentum
for which it is below Z is used instead, as in the modified scheme of
Filatov, Zou and Cremer; hydrogen is then not screened at all. The same
factors scale the spin-dependent part of dW/dB (London phases and magnetic
balance), so the results stay independent of the position of the molecule.
One term of dW/dB is left unscaled: V σ_b, which comes from π × π = −iB. It
is a correction to the spin Zeeman term and has nothing to do with the
spin–orbit coupling.

This is a model with fixed parameters and no adjustment. For NH2 it brings
the error of the g shifts down to 11 to 23 % (uncontracted cc-pVDZ) and the
difference of the currents from the four-component ones from 0.28 % to 0.08 %
(orbital part, uncontracted STO-3G, rms at four points).

Since 28 December 2026 the screening is the default of both exporters and of
`x2c_scf`, `x2c_driver` and `export_x2c` (`DEFAULT_SCREENING` in
`xdens2c.py`); `--screening none`, or `screening='none'`, gives the
Hamiltonian of the bare nuclei, which is what PySCF's `x2c1e` and the files
written before that date have. `x2c_core` itself has no screening unless
asked. The JSON file records the choice as `spin_orbit_screening`. The reason
for the change, ring currents with PBE0 in uncontracted Dyall double-zeta
sets, largest difference from the four-component current strength over five
integration planes, without and with the screening:

| Ring | without / nA/T | with / nA/T |
|---|---|---|
| Thiophene | 0.0005 | 0.0006 |
| Selenophene | 0.0018 | 0.0014 |
| Tellurophene | 0.0067 | 0.0016 |
| Polonophene | 0.0363 | 0.0027 |

With the screening the spin part of the ring current agrees with the
four-component one within 0.0003 nA/T in all four rings (polonophene: −0.1118
four-component, −0.1146 without, −0.1121 with). For HBr and HI (Hartree–Fock
and PBE) the error of the bond current falls from 0.005–0.023 to
0.0002–0.007 nA/T.

## Version 2: open shells

Added 25 December 2026. Hartree–Fock only; written by
`tools/pyscf2gimic/xdens2c_open.py`. The physics is that of version 3 of the
four-component format (`doc/four-component-density-format.md`, "Version 3:
open shells"): the current density per unit field, averaged over the thermal
populations of the states of the effective spin S, is

    T_ab(r; T) = T^orb_ab(r) − S(S+1)/(6kT) Σ_u J_au(r) g_bu

with the temperature-independent orbital part T^orb, the current density
J_u at zero field of the state with the effective spin along u (per unit of
spin), and the g tensor g_bu (field direction b). With two-component
orbitals and the Pauli current operator, J_u is almost entirely half the curl
of the spin density of the unpaired electrons; its orbital part is a
spin–orbit effect.

### What the file holds

Three determinants i = 1, 2, 3 with orthogonal magnetisations (along the
principal axes of g gᵀ). Without time-reversal symmetry all parts of their
density matrices are non-zero, and each has its role:

| | P^0 | P^x, P^y, P^z |
|---|---|---|
| real, symmetric | density (diamagnetic and London terms) | spin density: the zero-field spin current |
| imaginary, antisymmetric | zero-field orbital current | London terms of the spin current |

The orbital part is the linear response of each determinant to the one field
direction f_i that exerts no torque on its magnetisation; the responses are
combined linearly to the three Cartesian field directions, dP/dB_b = Σ_i
(F⁻¹)_bi dP_i, where the rows of F are the f_i. The terms of the current
that contain an unperturbed matrix together with the field (n**A** and the
London terms) are evaluated with the matrices of determinant i for the field
direction c and enter column b with the weight w(b,i,c) = (F⁻¹)_bi f_ic.
Summed over i the weights give δ_bc.

    line 1       GIMIC-XDENS2C 2
    line 2       2c_pauli
    line 3       n
    line 4       lambda
    line 5       G_x G_y G_z
    line 6       S                    (effective spin: 0.5, 1, 1.5, ...)
    lines 7–9    g_bx g_by g_bz       (one line per field direction b)
    lines 10–18  w(b,i,x) w(b,i,y) w(b,i,z)    (b outermost, then i)
    then         for i = 1, 2, 3:  Re P^0, Im P^x, Im P^y, Im P^z of determinant i     (12 matrices)
    then         for b = x, y, z:  Im dP^0/dB_b, Re dP^x/dB_b, Re dP^y/dB_b, Re dP^z/dB_b   (12 matrices, orbital response)
    then         for u = x, y, z:  Im P^0, Re P^x, Re P^y, Re P^z for the spin along u  (12 matrices, per unit of spin)

Matrix layout, basis order and normalisation are those of version 1. The
parts of the response that do not enter the current (Re dP^0/dB, Im dP^k/dB)
are not stored. `xdens2c.json` has `"version": 2`, `"spin"`, the g tensor,
and under `reference_points` the tensors `T_orb` and `J` computed from the
spinors with explicit London phases.

### Producers

- `x2c`: generalised Hartree–Fock, or Kohn–Sham with `--xc`, with the
  one-electron spin–orbit X2C
  Hamiltonian and London orbitals, the open-shell counterpart of `x2c-giao`
  (same Hamiltonian, same limits, with the screening of the spin–orbit
  coupling by default). g is the derivative of the energy of each determinant
  with respect to the field, with the X2C transformation following the
  field. Hyperfine tensors and shieldings are not computed: they need the
  transformed hyperfine operator.
- `4c`: the Kramers-unrestricted Dirac–Hartree–Fock (or, with `--xc`,
  Dirac–Kohn–Sham) determinants of
  `xdens4c_open.py` and their response, each brought to two-component form
  with its own converged Fock matrix. As for closed shells, the difference
  between this current and that of `XDENS4C` is the picture-change error of
  the current operator alone.

    xdens2c_open.py nh2.xyz nh2 --basis unc-cc-pvdz --producer x2c
    xdens2c_open.py nh2.xyz nh2 --basis unc-cc-pvdz --producer 4c
    xdens2c_open.py nh2.xyz nh2 --basis unc-cc-pvdz --producer x2c --xc PBE0 --grid 5

Kohn–Sham (`--xc`: LDA, GGA or a global hybrid) uses a functional of the
density and the spin density vector that does not change when the spin is
turned, and the kernel, Coulomb response and London terms that a reference
with a spin density needs; see "Kohn–Sham references" under version 3 of
`doc/four-component-density-format.md`, which applies here without the
small components. GGA needs the `mcfun` library and is slow.

### In GIMIC

`xdens2c="XDENS_2C"` as for closed shells. `xdens2c_part` selects `total`
(default: the thermal average at `Properties.temperature`, default 298.15 K),
`orbital` or `curie`; it is independent of `xdens2c_current`, which selects
the orbital or the spin *current* of whichever part is computed. (The
"orbital part" is the temperature-independent response, with its own orbital
and spin currents; the names are those of the shielding literature.) The
reader forms M_b − S(S+1)/(6kT) Σ_u g_bu M_u for the response matrices once;
the terms with the unperturbed matrices are evaluated per determinant with
the weights (`contract_batch_2c_open` in `jtensor.F90`).

The Curie part is large: at room temperature it exceeds the orbital part by
one to two orders of magnitude near the atoms that carry spin density.

### Verification

NH2 radical in a general orientation, PySCF 2.15.1, 25 December 2026.

| Check | Result |
|---|---|
| Matrices of the file vs the current of the spinors with explicit London phases, 10 points | 6e-14 a.u. |
| GIMIC vs the same reference (`test/two-component-open`; producer `4c`, STO-3G) | orbital part 4e-10 a.u.; Curie part and total 4e-8 a.u. of 129 (250 K); with a common gauge origin the same |
| Two-component form of the 4c state vs the 4c current, 10 points at 0.4–0.7 bohr from the nuclei (STO-3G) | zero-field current 3e-5 a.u. (of 0.15), response 6e-4 a.u. (of 2.3): the picture-change error |
| Back transformation to four components | 1e-9 |
| `x2c`: g of one-electron atoms vs the exact Dirac value | H 1e-11, N⁶⁺ 7e-10 |
| `x2c`: molecule shifted by 7.8 bohr | g 4e-10, currents 1e-9 a.u. |
| `x2c`: molecule rotated | g 6e-11, currents 4e-11 a.u. |
| `x2c` vs `4c`, g − 2 in ppm (uncontracted cc-pVDZ) | 4c: −159, 1188, 5308; X2C: −141, 1989, 8171; X2C with screening: −155, 1463, 5897 |
| `x2c` vs `4c`, currents (uncontracted STO-3G, rms at 4 points) | orbital part 0.28 %, zero-field 0.14 %; with screening 0.08 % and 0.04 % |
| Kohn–Sham (LDA, uncontracted STO-3G): GIMIC vs the reference points, producers `x2c` and `4c` | orbital part 5e-10 a.u., Curie part 4e-8 a.u. of 147 |
| Kohn–Sham `x2c` (LDA): molecule shifted by 7.8 bohr | g 2e-12, currents 4e-9 a.u. |
| Kohn–Sham `x2c` (LDA): molecule rotated | g 4e-8, currents 5e-6 a.u. (grid level 2: the integration grid does not turn with the molecule) |
| Kohn–Sham `x2c` vs `4c` (LDA, uncontracted STO-3G), g − 2 in ppm | 4c: −155, 1366, 8456; X2C: −143, 1953, 11479; X2C with screening: −152, 1443, 8298 |
| Kohn–Sham `x2c` vs `4c`, currents (LDA, rms at 4 points) | orbital part 0.27 %, zero-field 0.15 %; with screening 0.03 % and 0.01 % |
| Triplet CH2 (S = 1, `--spin 2`): GIMIC vs the reference points (`test/two-component-open`, `ch2/`, producer `4c`) | orbital part 5e-11 a.u., Curie part 4e-8 a.u. of 241 |
| Triplet CH2, `x2c`: molecule shifted by 7.8 bohr / rotated (Hartree–Fock) | g 1e-9, currents 7e-9 a.u. / g 3e-11, currents 9e-11 a.u. |
| Triplet CH2, `x2c`, LDA: molecule shifted / rotated (grid level 2) | g 1e-12, currents 3e-10 a.u. / g 1e-10, currents 1e-7 a.u. |
| Triplet CH2, `x2c` vs `4c`, g − 2 in ppm (uncontracted STO-3G), Hartree–Fock | 4c: −89, 64, 95; X2C: −30, 226, 283; X2C with screening: −59, 139, 177 |
| the same with LDA | 4c: −84, 153, 192; X2C: −26, 303, 360; X2C with screening: −56, 195, 233 |

The checks of the `x2c` producer are in
`tools/pyscf2gimic/check_xdens2c_open.py` (`--xc` for Kohn–Sham,
`--triplet` for CH2 with S = 1).

### Limits

- Hartree–Fock, or Kohn–Sham with LDA, GGA and global hybrids; one unpaired
  electron, or a high-spin state (`--spin N`) whose zero-field splitting
  is small compared with kT; no orbital degeneracy. See "Higher spin" and
  the limits of version 3 of the four-component format, which apply here
  too. For CH2 the g shifts of the unscreened X2C Hamiltonian are about
  three times those of the four-component calculation, and still twice with
  screening: the shifts are small there (below 400 ppm), and the missing
  two-electron spin–orbit terms weigh more than in NH2.
- In mean-field theory the energy of a determinant depends slightly on the
  direction of its magnetisation (10⁻⁸ hartree for NH2 with Hartree–Fock,
  10⁻⁷ with LDA), which would turn the spin slowly during the
  self-consistent iterations. A term −λ·σ in the Fock matrix, with λ chosen
  in every iteration so that no torque is left, holds the direction; λ is of
  the size of that anisotropy and is listed as `spin_constraint` in
  `xdens2c.json`. For
  molecules with strong spin–orbit coupling this approach has not been
  tested.
- The limits of version 1 on the current operator apply: no picture-change
  correction, so do not trust the current close to heavy nuclei.
