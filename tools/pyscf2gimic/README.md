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

## Currents induced by a nuclear magnetic moment

    pyscf2gimic.py molecule.xyz --basis def2-tzvp --xc b3lyp --nuclei 1,4
    pyscf2gimic.py molecule.xyz --basis def2-tzvp --xc b3lyp --nuclei all

writes in addition `XDENS_NUC`, the response of the density to the magnetic
moments of the listed nuclei (the paramagnetic spin-orbit perturbation
(r_K x p)/r_K^3 of spin-spin coupling theory, from PySCF's `ssc` module).
From Python: `pyscf2gimic.run(mf, nuclei=[0, 3])` (0-based).

Use a separate output directory (`--outdir`) for each calculation. If
`XDENS_NUC` already exists, a uniform-only export stops before changing
the files. Pass `--nuclei` to regenerate both responses together. The
command and `run()` finish both solves in a temporary directory before
replacing the output files. Do not run simultaneous writers in one directory.

Layout of `XDENS_NUC`: a line with the number of nuclei, a line with their
indices (1-based, the order of `MOL`), then the density matrix and three
perturbed density matrices (m_x, m_y, m_z) per nucleus, each written as in
`XDENS`. The densities are per unit of (r_K x p)/r_K^3, without the factor
alpha^2, in the same convention as the field-perturbed ones (-2 times
PySCF's). No London orbitals are involved, so there is no gauge origin.

GIMIC reads this file with `nucleus=K` in the input, or through
`gimic-prepare --nucleus K` (see doc/nuclear-moment.rst). `check_nuclear.py` verifies the file by reciprocity: contracted
with the orbital Zeeman operator it gives the paramagnetic shielding tensor
of the nucleus for a common gauge origin, which PySCF computes independently
from the field response. Agreement for HF and B3LYP: 1e-7 or better.

### Fermi-contact and spin-dipole parts of the spin-spin coupling

    pyscf2gimic.py molecule.xyz --basis pcJ-2 --xc b3lyp --nuclei all --coupling full

writes in addition `XDENS_NUC_SPIN`: for each listed nucleus the spin
density (alpha minus beta) that its magnetic moment induces in the
closed-shell molecule through the Fermi-contact interaction, the triplet
response to (8 pi/3) delta(r_K) s_z (PySCF's `ssc.rhf.make_h1_fc` and
`solve_mo1_fc`), and through the spin-dipole interaction, the six
responses to (3 r_a r_b - r^2 delta_ab)/r_K^5 s_z in the order xx, xy, xz,
yy, yz, zz (the integrals of `ssc.rhf._get_integrals_fcsd` without their
contact part). `--coupling fc` writes the contact response alone. From
Python: `pyscf2gimic.run(mf, nuclei=[0, 3], coupling='full')`.

Layout: a line with the number of nuclei, a line with their indices, a line
with the number of responses per nucleus (7, or 1 for `fc`), then the
density matrix and for each nucleus its real symmetric matrices, contact
first, each written as in `XDENS`. The
matrices are per unit of the operators above, without alpha^2 and with
g_e = 2; GIMIC applies alpha^4 (g_e/2)^2.

PySCF's Krylov solver stops at a relative residual of about 1e-7, so the
export solves again for the residual until it is below 1e-11, and stops with
an error if it stays above 1e-8 (with Hartree-Fock usually a triplet
instability; use DFT). `check_nuclear_spin.py` verifies the file: its value
at another nucleus gives the Fermi-contact coupling of `pyscf.prop.ssc`,
the seven responses give its Fermi-contact and spin-dipole tensor
(`make_fcsd`) to 1e-6, and the couplings from the two nuclei of a pair
agree to 1e-9.

## Orbital contributions

    pyscf2gimic.py benzene.xyz --xc b3lyp --orbitals "pi=17,20-21;sigma=1-16,18,19"
    pyscf2gimic.py benzene.xyz --xc b3lyp --orbitals all
    pyscf2gimic.py benzene.xyz --xc b3lyp --orbitals "core=1-6;valence=7-21" --occ-block canonical

writes, besides the total `MOL` and `XDENS`, the density matrices of each
group of occupied orbitals to `XDENSes/<name>/` (the layout of GIMIC's
`DensityDecomposition` section, so `calc=scangrid` and ordinary GIMIC runs
work on them). The orbitals are numbered from 1 in order of energy. `all`
makes one group per orbital and keeps degenerate orbitals together. Closed
shell only. From Python: `pyscf2gimic.run(mf, orbitals={'pi': [16, 19, 20]})`
(0-based) or `orbitals='pi=17,20-21'`.

`--occ-block` chooses the occupied-occupied part of the first-order orbitals:

- `symmetric` (default): U_ji = -S1_ji/2, the definition of Nasibullin et al.,
  Chem. Sci. 16, 8040 (2025), and the only one available for TURBOMOLE files.
- `canonical`: the perturbed canonical orbitals,
  U_ji = (F1_ji - e_i S1_ji)/(e_i - e_j). They diverge for degenerate
  orbitals and give huge cancelling currents for nearly degenerate ones
  (benzene: -185 and +187 nA/T for two orbitals 0.013 hartree apart). The
  script therefore checks the orbital energies first: if a group is
  separated from an occupied orbital that is closer than `--energy-window`
  (0.05 hartree by default) to one of its members and coupled to it by the
  field, it prints the pairs and writes nothing. Put such orbitals into the
  same group, where the choice of definition cancels, or use `symmetric`.
  The check covers all three field directions, since the files hold the
  densities for all three, so a grouping can be refused because of a
  direction that is not used afterwards.
  Benzene: `core=1-6;valence=7-21` and the sigma/pi split pass, `all` is
  refused because of orbitals 13 and 14.

Both give the same total. They differ in which groups have a current that is
free of sources, and with that a strength that does not depend on the
integration plane; the script prints this for every group and field
direction. See "Orbital contributions: what each program provides" in
`doc/input.rst`.

`check_orbitals.py` (water; HF, PBE, B3LYP) confirms that the pieces add up
to `XDENS` to 1e-10 with both definitions and that the canonical coefficients
equal (F1 - e S1)/(e_i - e_j) recomputed from the first-order Fock matrix.
Benzene B3LYP/def2-TZVP with the symmetric definition reproduces the
orbital strengths from the TURBOMOLE files of `test/benzene/density-decomposition`
to three decimals.

## NICS points and the induced magnetic field

    pyscf2nics.py benzene.xyz --basis def2-tzvp --ring 1-6          # NICS(0), NICS(1)
    pyscf2nics.py benzene.xyz --basis def2-tzvp --points points.txt
    pyscf2nics.py benzene.xyz --basis def2-tzvp --grid 0.5          # then nics2vti.py vti

`pyscf2nics.py` computes the shielding tensor at points without a nucleus, as
`mpshift` does for the `$nics` points of Turbomole, for the same methods as
`pyscf2gimic.py` (RHF, RKS, UHF, UKS; London orbitals). It is a separate
program and does not need GIMIC. See `doc/scripts.rst` and
`pyscf2nics.py --help`. From Python: `pyscf2nics.nics_tensors(mf, points)`.

## Relativistic densities (experimental)

`xdens4c.py` writes four-component (Dirac) densities and `xdens2c.py`
two-component, spin-orbit ones; see `doc/four-component-density-format.md` and
`doc/two-component-density-format.md`. `xdens4c.py --nuclei 1 2` writes the
four-component response to the magnetic moments of those nuclei
(`XDENS4C_NUC`; Dirac–Hartree–Fock, or Kohn–Sham with `--xc`, no meta-GGAs), from which GIMIC with `nucleus=K`
integrates the whole spin–spin coupling. `xdens4c_open.py` is the
four-component exporter for molecules with unpaired electrons
(Kramers-unrestricted Hartree–Fock, or Kohn–Sham with `--xc`; orbital and
Curie part of the current,
see "Version 3" in `doc/four-component-density-format.md`).
`xdens2c_open.py` does the same at the two-component level: an X2C
calculation with London orbitals (`--producer x2c`, by default with screened
spin-orbit coupling), or the two-component form of the four-component state
(`--producer 4c`); see "Version 2" in `doc/two-component-density-format.md`.
Both take `--xc` for LDA, GGA and global hybrids (GGA needs the `mcfun`
library and is slow), and `--spin N` for N unpaired electrons (doublets by
default; for triplets and higher the zero-field splitting must be small
against kT, and an estimate of it is written to the JSON file).
`check_xdens2c_open.py` checks the X2C producer.

The closed-shell X2C producer (`xdens2c.py --producer x2c-giao`) takes
contracted basis sets, and with `--picture-change` it writes its densities
in four-component form (`XDENS4C`), so that GIMIC applies the four-component
current operator to the X2C state. `gimic-prepare` recognises `XDENS_2C`.

## Finite magnetic fields (experimental)

`xdensff.py` runs the calculation in a finite magnetic field (complex
orbitals; London orbitals with the `pyscf.london` module of
https://github.com/mariavd/pyscf, or a common gauge origin with
`--common-origin`, for tests)
and writes the density matrix of that state; GIMIC then gives the current in
the field itself instead of its derivative at zero field. What GIMIC reports
is that current divided by the field strength, j/|B|; nothing else is
normalised, and the matrices in the file are those of the state. See
`doc/finite-field-density-format.md`. `check_xdensff.py` compares the result
with linear response for a series of field strengths, which is meaningful
for a closed shell that is not degenerate.

With `Essential.prop=on` (`gimic-prepare --mode shielding` in the directory
of the files) GIMIC integrates the finite-field current to its magnetic
field at the nuclei and its magnetic moment, see
`doc/finite-field-properties.rst`; `tools/finite-field-table.py` collects a
series of field strengths. `check_ff_properties.py` checks these numbers for
a common gauge origin against the derivative of the energy with respect to
the field and against expectation values from analytic integrals.

`export_london()` writes only orbitals that are converged for the present
field, geometry and functional: it recalculates the orbital gradient, whose
norm must be below 1e-4 hartree, and asks PySCF whether anything was changed
since the last `kernel()`. `check_london_export.py` tests this, and also
that `pyscf2gimic.py` refuses real `pyscf.london` calculations.

## Scope

- Closed-shell RHF and RKS, and unrestricted UHF and UKS (pure and hybrid
  functionals). ROHF/ROKS is not done. For an open shell give `--spin N`
  (N unpaired electrons), or pass a UHF/UKS object to `run(mf)`. XDENS then
  holds the alpha block (density and three perturbed densities) followed by
  the beta block, which GIMIC reads with `openshell=true`
  (`gimic-prepare --openshell`). Checked on the NH2 radical in a general
  orientation (UHF and UKS/B3LYP, def2-SVP): the full shielding tensors that
  GIMIC integrates agree with `pyscf.prop.nmr` UHF/UKS to 1e-4 ppm. The
  nuclear-moment densities (`--nuclei`, `--coupling`) of UHF and UKS are
  written as sums of alpha and beta (`XDENS_NUC`) and as the change of the
  spin density (`XDENS_NUC_SPIN`), in the closed-shell layouts: the direct
  coupling at fixed spin projection, see `doc/nuclear-moment.rst`. They need
  the Coulomb term in `pyscf.prop.ssc.uhf` (mariavd/pyscf-properties, pull
  request 17) only for a comparison with that module; the exporter solves the
  spin responses itself.
- Meta-GGA functionals, closed and open shell, with the fork
  https://github.com/mariavd/pyscf-properties (`PYSCF_EXT_PATH`), which has
  their response with London orbitals. `--tau-gauge dobson` (default,
  tau - |j_p|^2/2n, coupled to the induced current density) or `ms`
  (tau with the vector potential of the field); `run(mf, tau_gauge=...)`.
  `check_mgga.py`: water (RKS) and NH2 (UKS), TPSS/def2-SVP, both forms: the
  shieldings that GIMIC integrates agree with `pyscf.prop.nmr` to 2e-4 ppm.
  No nuclear-moment densities (`--nuclei`) for meta-GGAs.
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
  response (`cannot reshape array` in the CPHF solver, and an
  `AssertionError` in the DFT grid loop for small molecules); the script
  works around both.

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

## What `pyscf2gimic.py` refuses, and what it leaves behind

`XDENS` is the linear response of a real, field-free reference. A finite-field
calculation (an SCF object of `pyscf.london`, or complex orbitals from an SCF
in an explicit field) is refused before any file is written; its file is
`XDENS_FF`, written by `xdensff.py`.

The replacements that pyscf-properties 0.1.0 needs in `pyscf.prop.nmr` are
active only while the response is solved and are removed afterwards, so other
properties computed in the same interpreter are not changed by an export.
`check_reference.py` tests both points.
