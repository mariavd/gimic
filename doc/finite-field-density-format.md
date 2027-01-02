# Current densities in a finite magnetic field: the `XDENS_FF` file format

Status: experimental, version 1. This document is the specification that the
exporter (`tools/pyscf2gimic/xdensff.py`, PySCF) and the evaluator (GIMIC
keyword `xdensff`) are written against.

## Purpose

GIMIC otherwise computes the current density *susceptibility*: the
derivative of the current with respect to the field at zero field, from the
density matrix and its three first-order responses. Here the electronic
structure calculation is done in the field **B** itself, with complex
orbitals, and GIMIC evaluates the current of that state. Nothing is expanded
in **B**: the current holds all orders, and there is one field, with a
direction and a strength, instead of a tensor.

## Definitions

Atomic units; the unit of the field is 2.35051757 · 10⁵ T. χ_μ are the real
basis functions of `MOL`, in GIMIC's order and normalisation. The orbitals are
expanded in the functions u_μ,

    u_μ = χ_μ                                         common gauge origin G
    u_μ = χ_μ exp{−(i/2) [B × (R_μ − G)]·r}           London orbitals

where **R**_μ is the atom of χ_μ. With the occupied spatial orbitals or
spinors ψ_i = Σ_μ C_μi u_μ (C_{sμ,i} with a spin index s for spinors) the
density matrix is D_{sμ,tν} = Σ_i n_i C_{sμ,i} C*_{tν,i} and

    P^0 = D_↑↑ + D_↓↓ ,          P^x = D_↑↓ + D_↓↑ ,
    P^z = D_↑↑ − D_↓↓ ,          P^y = i (D_↑↓ − D_↓↑) .

All four are complex Hermitian matrices. The density is n = Σ_μν P^0_μν u_μ
u*_ν and the spin density (twice the spin angular momentum) s_k = Σ_μν
P^k_μν u_μ u*_ν. The spin axes x, y, z are those of the coordinates in `MOL`.
Without spin (doubly occupied spatial orbitals) only P^0 is given.

The field enters the Hamiltonian as +½ **B**·(**L**_G + **σ**) + ⅛ [**B** ×
(**r** − **G**)]², or without the **σ** term.

## Current

As everywhere in GIMIC, the current is the *particle* current, minus the
charge current:

    j = Im Σ_i n_i ψ_i† ∇ψ_i + n A + ½ ∇ × s ,        A = ½ B × (r − G) .

In terms of the matrices, with w^q = P^q u* (a matrix times a vector),

    n       = Re u·w^0
    j_a     = Im ∂_a u · w^0 + n A_a + ½ ε_amk ∂_m s_k
    ∂_m s_k = 2 Re ∂_m u · w^k

and, for London orbitals, ∂_a u_μ = exp(−i θ_μ) (∂_a χ_μ − i k_μa χ_μ) with
**k**_μ = ½ **B** × (**R**_μ − **G**) and θ_μ = **k**_μ·**r**. For London
orbitals the current does not depend on G: moving it multiplies all u_μ by
the same phase and changes **A** to match.

The first two terms are the orbital current and the third the spin current.
A closed shell without spin–orbit coupling has no spin density in a uniform
field, so its spin current is zero.

## What GIMIC prints

The rest of GIMIC contracts a tensor with the unit vector of the field and
reports currents per unit field (nA/T after integration). To keep all of that
working, the tensor built from an `XDENS_FF` file is T_ab = j_a B_b / B², and
its contraction with the field direction is

    j / |B| ,

the current in this field per unit field. It is not a derivative: it changes
with the field strength. Multiply by |B|, which GIMIC prints in atomic units
and in tesla, for the current itself.

How it approaches linear response depends on the electronic state. That the
state changes smoothly with the field and has no current at zero field is
not enough: a term of second order in the field would survive. The state at
−**B** must also be the time-reversed partner of the state at **B**, as for a
closed shell that is not degenerate, away from level crossings. The current
is then odd in the field, and for a fixed direction j/|B| is the ordinary
current susceptibility contracted with that direction plus terms of order
B². For a state with an orbital or spin current at zero field (an open
shell, also through its spin magnetisation) j/|B| has a term that grows as
1/|B|, and at a degeneracy or a change of state there is no such expansion
at all. For such states name the state, compare with the current at zero
field, and follow the same state at both signs of the field. The
second-order behaviour has been checked for closed shells only (neon, water,
benzene).

The tensor has rank one: one field gives one current vector. Nothing that
needs the response to three independent field directions can be computed
from it.

The field is that of the file. `magnet` and `magnet_axis` can be left out; if
given they must agree with it, whatever the length of `magnet`. The field is
never reversed. A linear-response run reverses a field that has a positive
component along the third basis vector of the grid ("left handed coordinate
system"); a finite-field run cannot, and says that the field conventions
differ. To compare integrated currents of the two kinds of run, use the same
field and the same oriented normal. For a linear closed-shell current the
sign is then simply opposite; for a spin-polarised state or beyond the linear
regime no such rule holds. A bond grid without `fixpoint`, `fixcoord` or
`towards` still needs `magnet` for its orientation, although the field of the
current is that of the file.

A dry run reads and checks the header of the file as a full run does.

## Files

| File | Content |
|---|---|
| `MOL` | Geometry and basis set, as for any other calculation (Turbomole flavour, Cartesian functions). |
| `XDENS_FF` | The matrices. |
| `xdensff.json` | Method, field, gauge, energies, checks, SHA-256 checksums of the other two files and reference values of the current at a few points. GIMIC does not read it. |

`XDENS_FF` is a text file:

    GIMIC-XDENSFF 1        magic word, format version
    n                      number of Cartesian basis functions
    lambda                 1: London orbitals, 0: common gauge origin
    Gx Gy Gz               gauge origin in bohr
    Bx By Bz               the field in atomic units
    m                      number of matrices: 1 (P^0) or 4 (P^0, P^x, P^y, P^z)

followed by 2 m matrices of n × n numbers in column order: each matrix as its
real part and then its imaginary part. GIMIC checks that they are Hermitian
(to 10⁻¹⁰ relative to the largest element, or 1) and nothing else: no
time-reversal symmetry is assumed. The limit is close to the precision of
the files because an anti-Hermitian part d of P^0 adds d/2 ∇n to the current
before the division by |B|: 4·10⁻⁷ on a diagonal element changes j/|B| by
4·10⁻⁵ at 0.001 au. It is a check of the file, not a bound on the accuracy
of the current.

GIMIC itself reads only the basis file and `XDENS_FF`, and cannot tell a
matrix file for another geometry or another basis of the same size from the
right one. When the `xdensff.json` of the exporter lies in the directory of
the density file, the `gimic` command therefore compares both files with the
SHA-256 sums in it and stops if one differs. Keep the three files together;
remove `xdensff.json` if a file was changed on purpose.

## Using it

    xdensff.py molecule.xyz outdir --basis aug-cc-pvtz --field 0 0 0.01
    xdensff.py molecule.xyz outdir --basis aug-cc-pvtz --field 0 0 2350 --tesla --xc pbe
    xdensff.py radical.xyz outdir --basis aug-cc-pvtz --field 0 0 0.01 --spin on --multiplicity 2

and in `gimic.inp`, instead of `xdens` and `magnet`:

    basis="MOL"
    xdensff="XDENS_FF"
    xdensff_current=total        # or orbital, spin

`calc=cdens`, `calc=integral` (with the tropicity split) and `calc=divj`
work. With `Essential.prop=on` GIMIC integrates the current to its magnetic
field at the nuclei and its magnetic moment; `gimic-prepare --mode shielding`
sets that up when `XDENS_FF` is the only density file in the directory (see
`doc/finite-field-properties.rst`). The other modes of `gimic-prepare` and
the profile scripts do not know the format yet: write the inputs by hand, or
replace `xdens=...` in those that they write and remove `magnet...` and
`GIAO=on`.

### The PySCF producer

`xdensff.py` runs a self-consistent calculation in the field, starting from
the field-free solution:

- `--spin off` (default): complex restricted Hartree–Fock, or Kohn–Sham with
  an LDA, a GGA or one of their hybrids. Closed shells. Only P^0 is written.
- `--spin on`: complex generalised Hartree–Fock with the spin Zeeman term,
  for closed and open shells (`--multiplicity`). The spin is free to turn;
  an open shell is started with its majority spin against the field, which
  is lowest in energy for +½ **B**·**σ**.

**With `--common-origin` it uses a common gauge origin** (`--gauge`, default
the origin of the coordinates), which runs with released PySCF. As for any
common-origin current, the result depends on the origin and is not divergence
free in a finite basis set, so integrated current strengths can be completely
wrong. GIMIC stops for such a file unless the input has
`Advanced.allow_common_origin=on`. This is for tests of the code; the bullets
above describe it.

**By default it uses London orbitals**, through the `pyscf.london` module
of <https://github.com/mariavd/pyscf> (Hartree–Fock, LDA, GGA and global
hybrids with density fitting), which must be installed; released PySCF has no
integrals over London orbitals at finite field, and the script stops without
the module:

    xdensff.py molecule.xyz outdir --basis def2-tzvp --field 0 0 0.01
               [--xc PBE0] [--spin on --multiplicity 3]

`--spin on` is here an unrestricted calculation, Hartree–Fock or Kohn–Sham,
with the spin quantised along the field, the multiplicity of `--multiplicity`
and the majority spin against the field; it is written as spinors. The lowest
orbitals are occupied. For another state (a free spin direction, occupations
chosen with `occupy_blocks` or `follow_orbitals`) set up the calculation in
Python and write the files with

    xdensff.export_london(mf, outdir)

`xdensff.export_orbitals(mol, c, field, outdir, gauge, london=True)` writes the
files for complex orbital coefficients from any other program. This
gives a current that does not depend on the gauge origin. With these files
GIMIC reproduces the current computed in PySCF to 5·10⁻¹¹ au per unit field
for benzene (RHF and GHF, 0.001 to 0.023 au, also with a tilted field and a
moved origin) and water (PBE0/def2-TZVP), and to 4·10⁻⁹ for the OH radical
and triplet O₂ including the spin current. For benzene the largest
difference from GIAO linear response is 4·10⁻⁶ at 0.001 au and 3·10⁻⁴ at
0.01 au. `calc=divj` and the tropicity split have not been run with the
files of `pyscf.london`; they have been run with the London files of the
Turbomole converter (below).

`export_london` accepts the six classes of `pyscf.london` (RHF, RKS, UHF, UKS,
GHF, GKS) and nothing wrapped around them, such as a calculation with
smearing. It refuses occupation numbers that do not add up to the electrons
of the molecule (for UHF and UKS, of each spin channel) and orbitals that are
not orthonormal in the overlap of the field the object has now, which is what
happens when `mf.B` or `mf.origin` is changed without a new `kernel()`. These
checks do not show that the state is the intended one or the lowest.

Which functionals run with London orbitals is decided by the installed
`pyscf.london`, not by this tool. With a common gauge origin LDA, GGA and
their hybrids are accepted and meta-GGAs refused. With London orbitals
`pyscf.london` also runs meta-GGAs since it has the current-dependent kinetic
energy density τ − |j_p|²/2ρ; range-separated hybrids, non-local correlation
and functionals of the Laplacian are refused there. `xdensff.json` records the
PySCF version but not the revision of the fork.

GIMIC divides the current by |B|, so an error of the density matrix is
divided by it too. The SCF is asked for a gradient of 10⁻⁷ |B| (at most
10⁻⁹) for that reason; with 10⁻⁹ at |B| = 0.001 au the currents were only
good to 10⁻⁶. `scf_conv_tol_grad` in `xdensff.json` is that request.
`scf_gradient_norm` is the norm of the orbital gradient of the orbitals that
were written, from a new Fock matrix; it can be somewhat above the request,
because PySCF accepts the last diagonalisation on a looser test. Neither is
an error bound for j/|B|: before quoting a precision, repeat one calculation
with a tighter SCF, a finer grid and, with density fitting, a larger
auxiliary basis.

The Cartesian export stops at h functions (l = 5), although `pyscf.london`
has integrals up to l = 6. With density fitting `pyscf.london` stores a
complex array of about 16 N_aux N_AO (N_AO + 1)/2 bytes; it warns when that
exceeds `max_memory` and allocates it all the same, so estimate it before a
large calculation. Integrated currents in nA/T use the conversion factor of
the rest of GIMIC, which was computed from older constants and differs from
the CODATA 2022 value by 2·10⁻⁷ relative.

### The Turbomole producer

`tools/turbo2xdensff.py` (numpy only) converts the spinors of a finished
`ridft` calculation with `$soghf` and `$magnetic field`, Hartree–Fock or DFT,
closed or open shell, and always writes four matrices, λ = 1 and **G** = 0:

    turbo2xdensff.py TURBOMOLE_DIRECTORY OUTPUT_DIRECTORY

The input for Turbomole is described in `doc/usage.rst`. What the script had
to know about the files of TURBOMOLE 8.0.1:

- The numbers in `spinor.r` and `spinor.i` are the complex conjugates of the
  C_{sμ,i} above, with all α and then all β coefficients.
- The functions run atom by atom and within an atom by l. The spherical
  components are x, y, z for p; m = 0, 1, −1, −2, 2 for d; 0, 1, −1, −2, 2,
  3, −3 for f; 0, 1, −1, −2, 2, 3, −3, −4, 4 for g, where m > 0 goes with
  cos mφ and m < 0 with sin |m|φ. The f function −3 and the g functions 2
  and −3 have the opposite sign. The order for h is not known: refused.

The occupied spinors must be orthonormal in the overlap matrix of the London
orbitals, which the script computes, to 10⁻¹⁰ (found: 10⁻¹⁴). A wrong sign of
a single g function of fluorine shows as 10⁻⁷.

Comparisons, largest difference of j/|B| in au at 400 points:

| Case | Same spinors, `pyscf.london` | Own SCF of `pyscf.london` |
|---|---|---|
| Benzene HF/def2-SVP, 0.001 au | 4·10⁻¹¹ | 2·10⁻⁷ |
| HF molecule HF/def2-QZVP, 0.05 au | 5·10⁻¹¹ | 5·10⁻⁶ |
| Water PBE0/def2-TZVP, 0.062 au | 5·10⁻¹¹ | 4·10⁻⁷ |
| HBr HF/def2-TZVP (all electrons), 0.062 au | 4·10⁻¹⁰ | 9·10⁻⁶ |
| NH2 radical HF/def2-TZVP, 0.062 au | 5·10⁻¹⁰ | 1.9·10⁻⁵ |
| OH radical HF/def2-TZVP, 0.05 au | 5·10⁻¹⁰ | 3·10⁻⁷ |

Turbomole was converged with `$scfconv 13` and `$denconv 1d-11` (water: 9 and
1d-9). With the looser values the last column was up to 4·10⁻⁴. The field is
tilted, except for benzene (perpendicular) and OH (along the bond).

Against Turbomole's own linear response (`mpshift` with `$gimic`), benzene
HF/def2-SVP with exact integrals (`$coulex`, no `$rik`) at 0.001 au differs by
4·10⁻⁶. With RI-JK in both the difference is 1.3·10⁻⁴; most of it is the RI
error of the response density.

`calc=integral` with and without the tropicity split, `calc=cdens` with
`tropicity=on` and `calc=divj` run with these files. For benzene the
C–C bond current is 12.965 (mpshift), 12.969 (0.001 au) and 12.973 nA/T
(0.01 au), its diatropic part 16.266, 16.269 and 16.272 nA/T, and on a plane
1 bohr above the ring the same numbers of points are diatropic, paratropic and
undefined. The divergence for benzene at 0.01 au agrees with that of the
linear-response density to 0.5 %.

## Limits

- One field per file. ACID and the properties that are tensors or
  derivatives with respect to the field (rotational g, spin–rotation,
  anapole, g tensor, hyperfine couplings) need the response to three
  directions: refused. `Essential.prop=on` gives instead the field of the
  current at the nuclei and its magnetic moment for the one field of the
  file (`doc/finite-field-properties.rst`).
- `openshell`, `nucleus`, `calc=edens`, `diamag=off`, `paramag=off`,
  `GIAO=on`, `spherical=on`, `magnet_axis=X`, an explicit `magnet=[0,0,0]`
  and `xdens2c` or `xdens4c` in the same input are refused. The spin of an
  open shell is in the matrices P^x, P^y, P^z.
- A dry run reads the header of the file for the direction of the field.
- GIMIC checks the electron count tr(P^0 S) for a common gauge origin only;
  for London orbitals it would need their overlap matrix. `export_london`
  checks it before the files are written and records it, with the integrated
  spin, in `xdensff.json` (`electrons_integrated`, `spin_expectation_2S`).
  `export_orbitals` with `london=True` writes them only when the overlap
  matrix is passed as `ovlp`.
- Non-relativistic. No offload: the current is computed on the CPU.
- The geometry and the orientation of the molecule in the field are those of
  the calculation. In strong fields both matter, and so does the choice of
  state: other spin states can come below the zero-field ground state.

## Checks

- `test/finite-field`: j/|B| against the current that the exporter computes
  from the orbitals themselves with explicit complex phases, for a common
  gauge origin and for London orbitals, with and without spin matrices (to
  10⁻⁸); a calculation in a field of 0.001 au against coupled linear
  response, at points and integrated through a plane; the difference from
  linear response at 0.010 and 0.005 au, whose ratio must be that of an
  error of second order (3.2 to 4.8; found 3.98); a London file with the
  gauge origin of its header moved by (2.3, −1.7, 0.8) bohr, which must give
  the same orbital, spin, total and integrated current, with a common-origin
  file as the control; a dry run; refusals and bad files.
  The London case uses the coefficients of a common-origin calculation read
  as London coefficients: it tests the evaluation, it is not a physical
  state.
- `tools/pyscf2gimic/check_xdensff.py` compares, in GIMIC, the finite-field
  current with linear response for a series of field strengths. The largest
  difference of j/|B| at 40 points, in atomic units (the current itself is
  up to 0.44 for Ne and 0.12 for H2O):

  | \|B\| / au | \|B\| / T | Ne HF | Ne PBE | H2O HF |
  |---|---|---|---|---|
  | 0.1   | 23505 | 1.8 · 10⁻⁴ | 1.7 · 10⁻⁴ | 3.1 · 10⁻⁴ |
  | 0.02  | 4701  | 7.2 · 10⁻⁶ | 7.0 · 10⁻⁶ | 1.3 · 10⁻⁵ |
  | 0.01  | 2351  | 1.8 · 10⁻⁶ | 1.7 · 10⁻⁶ | 3.1 · 10⁻⁶ |
  | 0.005 | 1175  | 4.5 · 10⁻⁷ | 4.4 · 10⁻⁷ | 7.9 · 10⁻⁷ |

  The differences fall as B², as they must. For Ne (cc-pVDZ, gauge origin on
  the nucleus, where London orbitals and the common origin coincide) the
  reference is the ordinary `XDENS` file of `pyscf2gimic.py` with GIAOs; for
  H2O (6-31G*, gauge origin off the atoms) it is the coupled response to
  ½ **B**·(**L** + **σ**) as an `XDENS_2C` file. With and without the spin
  Zeeman term the closed-shell currents are the same.
