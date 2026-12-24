# Two-component current densities: the `XDENS_2C` file format

Status: experimental, version 1. This document is the specification that the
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
densities cannot be mistaken for this one.

## Using it

    xdens2c.py hbr.xyz hbr --basis cc-pvdz-dk --producer x2c
    xdens2c.py hbr.xyz hbr --basis unc-cc-pvdz --producer x2c-giao --xc PBE0
    xdens2c.py hbr.xyz hbr --basis unc-cc-pvdz --producer 4c

and in `gimic.inp`, instead of `xdens`:

    basis="MOL"
    xdens2c="XDENS_2C"
    xdens2c_current=total        # or orbital, spin

`gimic-prepare` does not know the format yet: write the inputs by hand, or
replace `xdens=...` in those that it writes and remove `GIAO=on`.

Producers:

- `x2c`: Hartree–Fock with PySCF's one-electron spin–orbit X2C core, common
  gauge origin, with an X2C transformation that does not respond to the field.
  For development and tests. The currents depend on the gauge origin.
- `x2c-giao`: closed-shell Hartree–Fock or Kohn–Sham with the one-electron
  spin–orbit X2C Hamiltonian and London orbitals. The transformation is that
  of the one-electron Dirac equation with restricted magnetic balance and
  follows the field. The two-electron interaction is the untransformed Coulomb
  interaction, so the spin–orbit coupling is that of the bare nuclei, without
  the screening by the other electrons. The spin-density response of a
  functional is the noncollinear (triplet) kernel. `--spin-free` drops
  the spin-dependent part of the Hamiltonian after the decoupling. This is not
  the usual spin-free X2C, where it is dropped before: the total energies
  differ (0.04 hartree for HBr, 0.56 for HI, uncontracted STO-3G), the currents
  through the bond agree within 10⁻⁴ nA/T. The basis set must be uncontracted.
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
- Closed shells only. `openshell`, `calc=edens`, `diamag=off` and
  `paramag=off` are refused.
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
