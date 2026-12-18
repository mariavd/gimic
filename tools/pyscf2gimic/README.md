# pyscf2gimic

Writes the GIMIC input files `MOL` and `XDENS` from a [PySCF](https://pyscf.org)
calculation. PySCF computes the GIAO magnetically perturbed densities with the
NMR module of the `pyscf-properties` extension.

    pip install pyscf pyscf-properties
    pyscf2gimic.py benzene.xyz --basis def2-tzvp --xc b3lyp     # DFT
    pyscf2gimic.py benzene.xyz --basis def2-tzvp --hf           # Hartree-Fock
    gimic gimic.inp

The geometry is read in Ångström. From Python, after a converged SCF:

    import pyscf2gimic
    pyscf2gimic.run(mf, outdir='.')

## Scope

- Closed-shell RHF and RKS (pure and hybrid functionals). Open-shell (UHF/UKS)
  is not done yet.
- Spherical or Cartesian basis sets. GIMIC reads Cartesian functions, so
  spherical densities are written in the equivalent Cartesian basis.
- Up to h functions.

## Conventions (checked against the Turbomole data in `test/benzene`)

- The files use GIMIC's Turbomole layout: all s functions, then all p, and so
  on, with Turbomole's order of the Cartesian components.
- GIMIC normalises each contracted x^l function to (2l-1)!!; the densities are
  rescaled from PySCF's normalisation accordingly (Tr DS equals the number of
  electrons to 1e-10 with GIMIC's functions).
- The perturbed densities in XDENS are -2 times PySCF's dD/dB.
- The atom line of `MOL` is written as `%2s%2i` with the index 1, like
  turbo2gimic does. Older GIMIC versions read that line in fixed columns
  (coordinates from column 5) and silently misread other layouts.
- `pyscf-properties` 0.1.0 fails with recent PySCF versions in the GIAO
  response (`cannot reshape array`); the script replaces the routine that
  breaks.

## Validation

Benzene, B3LYP/def2-TZVP, same geometry as `test/benzene`:

| quantity | Turbomole (test data) | PySCF via pyscf2gimic |
|---|---|---|
| ring-current strength (`integration-gauss` input) | 11.80 nA/T | 12.04 nA/T |
| current density in the molecular plane, relative L2 difference | | 1.0% |
| current density 1 bohr above the plane, relative L2 difference | | 0.6% |

The 2% difference in the strength does not come from the VWN flavour of B3LYP
(B3LYP and B3LYP5 give the same strength) or from spherical versus Cartesian
functions; it is likely from settings of the Turbomole run that the test data
do not record. Hartree-Fock/def2-TZVP gives 12.93 nA/T.
