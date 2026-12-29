Currents induced by a nuclear magnetic moment
=============================================

GIMIC can compute the current density that the magnetic moment of one
nucleus induces in the electrons, instead of the current induced by a
uniform external field. This current is what the other nuclei feel in the
orbital part of the indirect spin-spin coupling, and seen from the nucleus
itself it is the counterpart of the shielding density.

The moment :math:`\mathbf{m}_K` of nucleus *K* has the vector potential
(atomic units, :math:`\mathbf{r}_K = \mathbf{r} - \mathbf{R}_K`)

.. math::

   \mathbf{A}_K(\mathbf{r}) = \alpha^2\, \frac{\mathbf{m}_K \times
   \mathbf{r}_K}{r_K^3}

and the induced current has a paramagnetic part, from the response of the
orbitals to the operator :math:`(\mathbf{r}_K \times \mathbf{p})/r_K^3`
(the paramagnetic spin-orbit operator, PSO), and a diamagnetic part
:math:`-\rho\,\mathbf{A}_K`. The vector potential is fixed by the position of
the nucleus, so there is no gauge origin to choose and there are no London
orbitals: GIMIC switches ``GIAO`` off by itself.

Input
-----

Besides ``MOL``, a file with the perturbed densities of the PSO operator is
needed, three per nucleus. ``pyscf2gimic.py`` writes it (Hartree-Fock and
DFT; for molecules with unpaired electrons see "Molecules with unpaired
electrons" below):

::

    $ pyscf2gimic.py molecule.xyz --basis pcJ-2 --xc b3lyp --nuclei 1,4
    $ pyscf2gimic.py molecule.xyz --basis pcJ-2 --hf --nuclei all

This gives ``XDENS_NUC`` next to ``MOL`` and ``XDENS``. The atom numbers
are those of the xyz file, which are also those of ``MOL``. With
``--coupling full`` the script also writes ``XDENS_NUC_SPIN`` for the
Fermi-contact and spin-dipole parts of the couplings, see below.

Use a fresh output directory for each method. To replace a calculation
that already has ``XDENS_NUC``, regenerate both responses with ``--nuclei``.
When both files are present, ``gimic-prepare --nucleus`` checks that their
ground-state density matrices agree. A standalone ``MOL`` and ``XDENS_NUC``
pair is also supported.

In the GIMIC input, two keywords at the top level select the calculation:

nucleus=K
    Compute the current induced by the magnetic moment of nucleus *K* (the
    number of the atom in ``MOL``) instead of the current induced by a
    uniform field. The default 0 is the uniform field.

xdens_nuc=XDENS_NUC
    Name of the file with the densities. It may hold several nuclei; the
    run stops if *K* is not among them.

xdens_nuc_spin=XDENS_NUC_SPIN
    Name of the file with the spin densities that the nuclear moments
    induce (``pyscf2gimic.py --coupling full``). If the file exists and
    ``Essential.prop=on``, the Fermi-contact and spin-dipole parts of the
    couplings are computed as well; without the file the run is as before.

Everything else is used as before: ``magnet`` is now the direction of the
nuclear moment, and ``calc=cdens``, ``calc=integral`` and ``calc=divj``, the
grids and the output files work on the new current. Open-shell molecules are
not supported.

``gimic-prepare`` takes ``--nucleus K`` in two modes:

::

    $ gimic-prepare --mode 3d --nucleus 4 --field 0 0 -1
    $ gimic-prepare --mode shielding --nucleus 4 --nuclei 1 2

The first writes the current density in a box (``3D_nucleus4/jvec.vti``),
the second the couplings described below (``coupling_4/``). If
``XDENS_NUC_SPIN`` is in the directory, the second also computes the
Fermi-contact and spin-dipole parts, which complete the coupling.

Units
-----

The numbers that GIMIC prints in atomic units are per unit of
:math:`\alpha^2 m_K`, that is, the response to the vector potential
:math:`\mathbf{m} \times \mathbf{r}_K / r_K^3` with a unit vector
:math:`\mathbf{m}`. Where a uniform-field run prints nA/T, this one prints
pA per nuclear magneton (``pA/mu_N``):

.. math::

   1\ \text{au} \;\to\; \alpha^2 \mu_N \times 6.6236\ \text{mA} =
   96.0468\ \text{pA}/\mu_N

A real nucleus has a moment :math:`g_K \mu_N I_K`, so the currents are a
few picoampere. The vectors in ``jvec.vti`` and ``jvec.vtu`` are in the
atomic units above.

Couplings and the shielding by reciprocity
------------------------------------------

With ``Essential.prop=on`` and the grid of ``gimic-prepare --mode
shielding``, the current is integrated to two properties. Writing
:math:`\mathcal{J}^{m_{K\beta}}` for the current per unit of
:math:`\alpha^2 m_{K\beta}`:

*The orbital part of the spin-spin coupling.* The magnetic field that the
current makes at another nucleus *L* couples the two moments, :math:`E =
\mathbf{m}_L \cdot \mathbf{K}_{LK} \cdot \mathbf{m}_K`, with the reduced
coupling tensor

.. math::

   K_{LK,\alpha\beta} = -\alpha^4 \int \frac{\left[ \mathbf{r}_L \times
   \mathcal{J}^{m_{K\beta}}(\mathbf{r}) \right]_\alpha}{r_L^3}\, d^3r

This is the sum of the diamagnetic and paramagnetic spin-orbit terms (DSO
and PSO) of Ramsey's theory, the part of the coupling that can be traced to
a current, and where in space it arises. The Fermi-contact and spin-dipole
terms come from spin densities and not from currents; they are described
in the next section. GIMIC prints the tensor in :math:`10^{19}\ \text{T}^2\text{J}^{-1}`
(row: component at *L*, column: component of the moment of *K*), its
isotropic value with the contributions of positive and negative regions and
of the atomic grids, and the isotropic coupling constant in Hz,

.. math::

   J_{LK} = h\, \frac{\gamma_L}{2\pi} \frac{\gamma_K}{2\pi}\, K_{LK}
   = g_L\, g_K\, \mu_N^2\, K_{LK} / h

with the nuclear g factors of the usual NMR isotopes (:sup:`1`\ H,
:sup:`13`\ C, :sup:`17`\ O, ...). ``Properties.nuclear_g`` sets other
isotopes, one number per atom, 0 for the default. ``Properties.nuclei``
chooses the partner nuclei; the default is all of them.

The integrand is written to ``ssc_<L>_<K>.vtu`` with the arrays ``ssc_xx``,
``ssc_yy``, ``ssc_zz`` and their mean ``ssc``, in :math:`10^{19}\
\text{T}^2\text{J}^{-1}` per bohr\ :sup:`3`. It diverges at both nuclei, so
the colour range has to be set by hand in ParaView.

The Fermi-contact and spin-dipole parts
---------------------------------------

The moment of *K* also acts on the spins of the electrons, through the
Fermi-contact and the spin-dipole interaction (atomic units,
:math:`\mathbf{s}` the electron spin):

.. math::

   h_K = \alpha^2\, \frac{g_e}{2} \sum_{\gamma\beta} s_\gamma
   \left[ \frac{8\pi}{3}\, \delta(\mathbf{r}_K)\, \delta_{\gamma\beta}
   + \frac{3\, r_{K\gamma} r_{K\beta} - r_K^2\, \delta_{\gamma\beta}}
   {r_K^5} \right] m_{K\beta}

In a closed-shell molecule this creates no current and no change of the
electron density, but a spin density: near *K* the electrons of one spin
are favoured, and the polarisation is passed on through the bonds with
alternating sign. The same operator of another nucleus *L* acts on that
spin density, exactly as it acts on the spin density of a radical in the
hyperfine coupling (:doc:`hyperfine`). That is the spin part of the
coupling.

``pyscf2gimic.py --nuclei ... --coupling full`` writes the spin densities
:math:`\rho_\alpha - \rho_\beta` that these operators of each nucleus
induce (file ``XDENS_NUC_SPIN``; seven more response calculations per
nucleus, with the triplet kernel): :math:`n^{\mathrm{FC}}` for the contact
operator and :math:`n^{T}_{\gamma\beta}` for the six components of the
dipole operator :math:`T_{\gamma\beta}(\mathbf{r}_K) = (3\, r_{K\gamma}
r_{K\beta} - r_K^2\, \delta_{\gamma\beta}) / r_K^5`. The component
:math:`\beta` of the moment of *K* then polarises the spin along
:math:`\gamma` with the density :math:`n_{\gamma\beta} = n^{\mathrm{FC}}
\delta_{\gamma\beta} + n^{T}_{\gamma\beta}`, and the coupling with another
nucleus *L* is

.. math::

   K^{\mathrm{spin}}_{LK,\alpha\beta} = \alpha^4
   \left(\frac{g_e}{2}\right)^2 \left[ \frac{8\pi}{3}\,
   n_{\alpha\beta}(\mathbf{R}_L) + \sum_\gamma \int
   T_{\alpha\gamma}(\mathbf{r}_L)\; n_{\gamma\beta}(\mathbf{r})\, d^3r
   \right]

With the file GIMIC prints, after the orbital part, for each partner
nucleus *L* the four terms of this expression:

- **FC–FC**, the Fermi-contact term, :math:`\frac{8\pi}{3}
  n^{\mathrm{FC}}(\mathbf{R}_L)`: the spin density of the contact response
  at the nucleus *L*. It is isotropic, it is a point value and not an
  integral, and it does not depend on the grid. It is usually the largest
  part of the coupling constant.
- **SD–FC**, :math:`\int T_{\alpha\beta}(\mathbf{r}_L)\,
  n^{\mathrm{FC}}\, d^3r`: the dipole operator of *L* acting on the contact
  response of *K*. A tensor without trace, which adds to the anisotropy of
  the coupling and not to the coupling constant.
- **FC–SD**, :math:`\frac{8\pi}{3} n^{T}_{\alpha\beta}(\mathbf{R}_L)`: the
  spin densities of the dipole responses at the nucleus *L*; again point
  values without trace. It is the transpose of the SD–FC tensor of the run
  with the moment on *L*.
- **SD–SD**, :math:`\sum_\gamma \int T_{\alpha\gamma}(\mathbf{r}_L)\,
  n^{T}_{\gamma\beta}\, d^3r`: the spin-dipole term. It has a trace and
  adds to the coupling constant; it is usually small for couplings across
  single bonds (0.7 Hz of −90 Hz for O–H in the water example below) and
  larger for multiple bonds and for couplings that do not involve hydrogen.
- The total tensor, the sum of the orbital part and the four spin terms,
  and the coupling constant in Hz with its contact, spin-dipole and orbital
  parts. Together with DSO and PSO of the orbital part these are all terms
  of Ramsey's non-relativistic theory.

``--coupling fc`` writes the contact response alone, one response
calculation per nucleus instead of seven. GIMIC then prints FC–FC and
SD–FC, and says that the spin-dipole part is missing from the sums.

*The grid for the dipolar integrals.* FC–FC and FC–SD are point values. SD–FC
and SD–SD are integrals over :math:`1/r_L^3`, and at a hydrogen next to a
heavy atom the angular grid of that atom limits them: on the default grid
of ``gimic-prepare --mode shielding`` they are good to 4·10\ :sup:`-4`
relative (water: 0.002 Hz in the spin-dipole part of J(O–H)), and with
``--angular 86 1202 --radial-precision 1e-14`` to 4·10\ :sup:`-6`. The
run with the moment on the hydrogen integrates at the heavy atom instead,
where the default grid is good to 2·10\ :sup:`-6`, and gives the same
coupling constant.

The electron g factor is the full :math:`g_e = 2.00232`, as in the
hyperfine coupling and as in Dalton; PySCF sets :math:`g_e = 2`, which makes
its Fermi-contact terms 0.23 % smaller.

Two files show the result (grid of ``gimic-prepare --mode shielding``):

* ``sscspin_<K>.vtu``, array ``spin_fc``: the spin density induced by the
  contact operator, in atomic units per unit of :math:`\alpha^2 m_K`. The contact term has no
  integrand; this density is its picture, and its value at each other
  nucleus is that nucleus's contact coupling with *K*. It is large and
  negative at *K* itself (the contact interaction lowers the energy), so
  the colour range has to be set by hand.
* ``sscspin_<L>_<K>.vtu``, arrays ``sdfc_xx``, ``sdfc_yy``, ``sdfc_zz``:
  the integrand of the diagonal of the SD–FC tensor at *L*, in
  :math:`10^{19}\ \text{T}^2\text{J}^{-1}` per bohr\ :sup:`3`, and
  ``spin_fc`` again. With the spin-dipole responses also ``sd_xx``,
  ``sd_yy``, ``sd_zz`` and their mean ``sd``: the integrand of the diagonal
  of the SD–SD tensor, whose integral ``sd`` is the spin-dipole part of the
  coupling constant.

*Hartree–Fock and the triplet instability.* The spin density is a triplet
response. Hartree–Fock wave functions of molecules with multiple bonds
(ethene, ethyne, N\ :sub:`2`, CO) are close to or beyond a triplet
instability, and the spin terms are then far too large or meaningless.
``pyscf2gimic.py`` stops if the response does not converge, but a converged
Hartree–Fock number can still be useless. Use DFT for anything but tests.

*The basis set.* The contact term is the spin density at a point, where
Gaussian functions have no cusp: it needs tight s functions and converges
slowly in standard basis sets. This is one more reason for the basis sets
made for coupling constants (pcJ-n, aug-cc-pVTZ-J, ccJ-pVXZ).

*The shielding of K by reciprocity.* The magnetic moment of the induced
current, :math:`\frac{1}{2}\int \mathbf{r} \times \mathbf{j}\, d^3r`, is
:math:`-\mathbf{m}_K \cdot \boldsymbol{\sigma}_K`, with the shielding tensor
of *K* for a common gauge origin at the origin of the coordinates. GIMIC
prints this tensor in ppm (row: component of the field, column: component of
the moment). It is a check of the densities more than a result: it must
agree with a common-gauge-origin shielding calculation in the same basis
set, and it is not the GIAO shielding of the usual GIMIC run.

Validation
----------

Water, RHF/def2-SVP, against PySCF in the same basis set
(``pyscf.prop.nmr`` with a gauge origin, ``pyscf.prop.ssc``), on the
default grid of ``gimic-prepare --mode shielding``:

- Shielding by reciprocity: all elements of the tensors of O and H within
  0.0004 ppm, and the diamagnetic and paramagnetic parts separately.
- Reduced O–H and H–H couplings (DSO + PSO): diagonal elements and the
  symmetric part of the tensors within 2·10\ :sup:`-5` relative; the
  isotropic O–H coupling is 7.27788 against 7.27785, or −11.86 Hz.
- The coupling tensor :math:`K_{LK}` from the moment of *K* is the
  transpose of :math:`K_{KL}` from the moment of *L*, although the two runs
  use different densities and different integrands.

PySCF itself prints only the isotropic couplings. Up to now the
off-diagonal elements of its DSO and PSO tensors had the two nuclei in
opposite order, so their sum was not a coupling tensor, and the comparison
used DSO plus the transposed PSO. With the corrected DSO (branch
``claude/fix-ssc-tensor-order`` of mariavd/pyscf-properties) DSO + PSO
agrees with GIMIC directly. The diamagnetic tensor of GIMIC was also checked against a direct
numerical integration of the DSO formula.

The spin part, same molecule, cc-pVDZ:

- The contact term from GIMIC equals the analytic one of PySCF
  (``pyscf.prop.ssc``, scaled to the same :math:`g_e`) to 7·10\ :sup:`-7`
  relative, the precision of the files.
- The SD–FC tensor against analytic integrals over the same response:
  2·10\ :sup:`-6` relative at oxygen and 4·10\ :sup:`-4` at hydrogen on the
  default grid, where the grid of the neighbouring heavy atom limits the
  dipolar integral.
- FC–SD against the analytic integrals to 10\ :sup:`-6`, and SD–SD like
  SD–FC: 2·10\ :sup:`-6` at oxygen, 3·10\ :sup:`-3` at hydrogen on the
  default grid and 2·10\ :sup:`-5` with 1202 angular points (isotropic
  part). The whole spin tensor built from the file agrees with
  ``make_fcsd`` of PySCF to 10\ :sup:`-6`.
- The contact coupling from the moment of either nucleus is the same to
  10\ :sup:`-9`. ``pyscf2gimic.py`` refines the response for this: PySCF's
  own solver stops at a relative residual of about 10\ :sup:`-7`, which
  leaves its small H–H contact coupling uncertain by 10\ :sup:`-5`.

Against Dalton 2020.1, a program that shares no code with PySCF (water, O at
(0, 0, 0.1173) Å, H at (0, ±0.7572, −0.4692) Å, cc-pVDZ; B3LYP is the
variant with VWN3 correlation, ``B3LYPg`` in Dalton and ``b3lyp`` in PySCF).
Coupling constants in Hz for :sup:`17`\ O and :sup:`1`\ H:

=======  =====  ========  ========  ========  ========  ========  ========  =========  =========
method   pair   orbital   orbital   contact   contact   SD        SD        total      total
                GIMIC     Dalton    GIMIC     Dalton    GIMIC     Dalton    GIMIC      Dalton
=======  =====  ========  ========  ========  ========  ========  ========  =========  =========
HF       O–H    −11.9510  −11.9510  −78.8007  −78.8008  0.6814    0.6814    −90.0703   −90.0704
HF       H–H    −0.2498   −0.2497   −15.3673  −15.3673  1.0854    1.0854    −14.5317   −14.5317
B3LYP    O–H    −12.3023  −12.3023  −57.2330  −57.2330  0.0141    0.0141    −69.5212   −69.5212
B3LYP    H–H    0.4408    0.4408    −4.0119   −4.0119   0.7745    0.7744    −2.7966    −2.7967
=======  =====  ========  ========  ========  ========  ========  ========  =========  =========

The GIMIC numbers are from the run with the moment on a hydrogen, on the
default grid. The run with the moment on oxygen gives 0.6795 Hz (HF) and
0.0125 Hz (B3LYP) for the spin-dipole part of the O–H coupling on that
grid, see the note on the grid above. The elements of the total O–H tensor
(Hartree–Fock, moment on the hydrogen) agree with Dalton's within 0.001 of
up to 58 · 10\ :sup:`19` T\ :sup:`2` J\ :sup:`-1`, including the two
different off-diagonal elements.

``test/nuclear-moment`` repeats these checks for water in cc-pVDZ, the
spin part against PySCF. ``tools/pyscf2gimic/check_nuclear_spin.py``
checks the conversion of the file.

Comparison with experiment
--------------------------

Seven small molecules, B3LYP/pcJ-2 at B3LYP/def2-TZVP geometries, coupling
constants in Hz for :sup:`1`\ H, :sup:`13`\ C, :sup:`14`\ N, :sup:`17`\ O
and :sup:`19`\ F, the default isotopes of GIMIC (``Properties.nuclear_g``
sets others; for :sup:`15`\ N multiply the N–H coupling by −1.4028). The
spin-dipole and orbital parts are shown because they are what decides
whether the contact term alone is enough. "Experiment" is the measured
coupling constant and "equilibrium" the same after subtraction of a
calculated vibrational correction, which is what a calculation at the
equilibrium geometry should be compared with:

=========  ==============  ========  ========  =======  ========  ==========  ===========
molecule   coupling        orbital   contact   SD       total     experiment  equilibrium
=========  ==============  ========  ========  =======  ========  ==========  ===========
HF         1J(FH)          206.58    199.71    −3.66    402.63    500         538
H2O        1J(OH)          −12.91    −61.17    −0.52    −74.59    −80.6       −86.0
H2O        2J(HH)          2.34      −9.74     0.89     −6.52     −7.3        −8.2
NH3        1J(NH)          2.36      43.47     0.19     46.02     43.8        44.1
NH3        2J(HH)          1.07      −11.03    0.59     −9.37     −9.6        −10.3
CH4        1J(CH)          1.98      130.25    0.19     132.43    125.3       120.0
CH4        2J(HH)          0.29      −13.78    0.36     −13.13    −12.8       −12.1
C2H6       1J(CC)          0.13      32.99     1.21     34.33     34.6
C2H6       1J(CH)          1.91      129.05    0.14     131.09    124.9
C2H6       2J(CH)          0.05      −3.51     0.07     −3.38     −4.5
C2H6       3J(HH) average  −0.03     8.93      0.05     8.95      8.0
C2H4       1J(CC)          −10.11    80.29     4.08     74.26     67.6        66.7
C2H4       1J(CH)          1.00      163.52    0.31     164.84    156.3       151.2
C2H4       2J(CH)          −1.83     0.54      0.11     −1.18     −2.4        −1.2
C2H4       2J(HH)          0.38      2.25      0.39     3.02      2.3         2.0
C2H4       3J(HH) cis      −0.33     13.92     −0.05    13.53     11.7        10.5
C2H4       3J(HH) trans    −0.43     21.01     0.26     20.84     19.0        16.7
C2H2       1J(CC)          8.33      183.26    12.64    204.22    174.8       184.8
C2H2       1J(CH)          −0.57     270.69    0.54     270.66    247.6       243.0
C2H2       2J(CH)          4.84      50.22     1.25     56.31     50.1        53.1
C2H2       3J(HH)          1.27      8.90      0.65     10.82     9.6         9.7
=========  ==============  ========  ========  =======  ========  ==========  ===========

The experimental and the empirical equilibrium values are those of Table
VIII of Ruden, Lutnæs, Helgaker and Ruud, *J. Chem. Phys.* **118**, 9572
(2003), where the original measurements are cited and the vibrational
corrections were calculated with B3LYP. Those of ethane are from the
compilation of Sychrovský, Gräfenstein and Cremer, *J. Chem. Phys.*
**113**, 3530 (2000); its H–H value is the average over the rotating methyl
groups, compared here with the average of the two gauche and the one anti
coupling, and no equilibrium values are given for it.

For all seven molecules every term agrees with Dalton 2020.1 (B3LYP/pcJ-2,
same geometries) within 0.003 Hz, so the differences from experiment are
those of the method and not of the program. The B3LYP equilibrium values
of Ruden *et al.*, in another basis set and at other geometries, are also
within 1.3 Hz of the totals above for all couplings but that of HF (416.6
Hz there):

- The calculation is for the molecule at rest at its equilibrium geometry,
  the measurement for the vibrating molecule. The difference is up to 10 Hz
  for the one-bond couplings here and 38 Hz for HF.
- B3LYP overestimates the contact term of C–H and C–C couplings (by 10 % for
  the one-bond C–H couplings against the equilibrium values) and gives
  three quarters of the coupling in HF, as is known for this functional.
- The spin-dipole and orbital parts are small for couplings to hydrogen
  across single bonds, but not in general: 12.6 Hz of spin-dipole coupling
  between the carbons of ethyne, and half of the coupling in HF is orbital.

Molecules with unpaired electrons
---------------------------------

Experimental. ``pyscf2gimic.py --spin N --nuclei ... --coupling full`` writes
the same two files from a UHF or UKS calculation, and GIMIC reads them
unchanged, with ``openshell=false``: ``XDENS_NUC`` holds the sums of the
alpha and beta matrices, and ``XDENS_NUC_SPIN`` the change of the spin
density. ``gimic-prepare --nucleus K`` is used as for a closed shell
(without ``--openshell``).

What is computed is the direct coupling at a fixed spin projection of the
electrons: the second derivative of the energy of the UHF or UKS determinant
with respect to the two nuclear moments, with the electron spin along z in
the spin operators. In an open shell a spin-dependent perturbation changes
the alpha and beta densities by different amounts, so the charge density
responds as well and the induced potential has a Coulomb term, which a
closed shell does not need.

- For a doublet this is the response part of the coupling of the spin
  multiplet. For higher spin it is the value of the state with the largest
  spin projection, which is not the average over the multiplet.
- The part of the coupling that goes through the electron spin is a
  separate, temperature-dependent term; see "Coupling through the electron
  spin" below. The measured coupling is the sum of the two.
- The shielding that the run prints from reciprocity is the orbital part
  only.

Checks (NH2, 6-31G, not a production basis): the unrestricted response of
``pyscf.prop.ssc`` agrees with finite nuclear moments in the SCF to 3e-5
(UHF and LDA), after the Coulomb term was added to it
(mariavd/pyscf-properties, pull request 17). GIMIC against those analytic
values, in 10^19 T^2 J^-1:

.. list-table::
   :header-rows: 1

   * - coupling
     - UHF analytic
     - UHF GIMIC
     - PBE0 analytic
     - PBE0 GIMIC
   * - N-H orbital
     - -3.080056
     - -3.080064
     - -3.265076
     - -3.265083
   * - N-H contact + dipolar
     - 41.159900
     - 41.159898
     - 28.669395
     - 28.669394
   * - H-H orbital
     - -0.432359
     - -0.432369
     - -0.420708
     - -0.420718
   * - H-H contact + dipolar
     - -1.753170
     - -1.753187
     - -0.483811
     - -0.483823

The spin part is for the moment on H; with the moment on N the dipolar
integral at H is 2e-5 less accurate on the default grid. The analytic spin
values are scaled by (g_e/2)^2, which GIMIC includes.

Coupling through the electron spin
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

In a radical each nucleus is coupled to the electron spin by its hyperfine
tensor, :math:`\mathbf{S}\cdot\mathbf{A}_K\cdot\mathbf{I}_K`. Nucleus K
polarises the electron spin, and nucleus L feels that polarisation through
its own hyperfine coupling. With the electron spin in thermal equilibrium
the free energy contains

.. math::

   -\frac{S(S+1)}{3kT}\,
   (\mathbf{I}_L\cdot\mathbf{A}_L^{T})\cdot(\mathbf{A}_K\cdot\mathbf{I}_K),

a coupling between the two nuclei that adds to the direct one (P. J. Cherry,
S. A. Rouf and J. Vaara, *J. Chem. Theory Comput.* **13**, 1275 (2017),
doi:10.1021/acs.jctc.6b01080, eq. 6 with the dyadic of eq. 8; it is the
analogue of the hyperfine term of the shielding of Kurland and McGarvey,
with nucleus K in the place of the external field, and was put forward
before by J. Autschbach, *Annu. Rep. Comput. Chem.* **11**, 3 (2015)).
In reduced form, with the contact and dipolar field of the spin density at
a nucleus, :math:`T_K = (8\pi/3)\rho_s(\mathbf{R}_K) + \int \rho_s
(3\mathbf{r}\mathbf{r}^T - r^2)/r^5`,

.. math::

   K^{\rm spin}_{LK} = -\alpha^4 g_e^2\,\frac{S+1}{48\,S\,kT}\;
   T_L\,T_K^{T} .

``gimic-prepare --mode shielding --openshell --hyperfine`` (keyword
``hyperfine=on``) prints it for every pair of the chosen nuclei after the
hyperfine couplings, as "electron-spin coupling": the tensor, its isotropic
part, the part from the two contact terms alone, and J in Hz.
``--temperature`` sets T (298.15 K by default).

- It is not small. NH2, UHF/6-31G, 298.15 K: J(N-H) = +422 Hz and J(H-H) =
  -599 Hz through the electron spin, against +33 Hz and -26 Hz for the direct
  couplings. UHF in this basis overestimates the hyperfine couplings (74 and
  -132 MHz). For a doublet J = -A\ :sub:`L` A\ :sub:`K`/(4kT/h) with kT/h =
  6.2e12 Hz at 298 K: two couplings of 30 MHz give 36 Hz, two of 1 MHz
  0.04 Hz. Cherry et al. find up to 9.4 Hz for the carbon-carbon couplings
  of the ligand in Gd-DOTA (S = 7/2) and mostly below 2 Hz in 3d
  complexes, where the nuclei of interest are far from the spin.
- It does not depend directly on the distance between the two nuclei, only
  on the spin density at each, and it falls as 1/T.
- It assumes that kT is far above the hyperfine couplings and, for S > 1/2,
  above the zero-field splitting, which is not included (Cherry et al.
  give the general form, with the thermal average of S\ :sub:`a` S\ :sub:`b`
  over the zero-field-split levels in the place of S(S+1)/3), and that the
  electron spin relaxes fast compared with the hyperfine couplings. Whether
  a splitting is resolved is a different matter: the lines of paramagnetic
  molecules are usually broad.
- Non-relativistic hyperfine couplings (contact and dipolar) with the
  free-electron g factor. The spin-orbit corrections to the hyperfine
  tensors, which Cherry et al. include, are missing.

Check: GIMIC's values against the formula evaluated with analytic hyperfine
integrals of PySCF and SI constants, NH2 as above: 421.897 against 421.917
Hz (N-H) and -598.82 against -598.77 Hz (H-H); the difference is the
dipolar integral on the default grid. ``test/prepare-tool`` compares the
tensors with those from the hyperfine tensors of ``pyscf.prop.hfc``.

Four-component couplings
------------------------

Experimental. In the four-component (Dirac) theory the magnetic moment of a
nucleus enters through one operator, :math:`c\,\boldsymbol\alpha\cdot
\mathbf{A}_K`, and the current that it induces carries everything: the
magnetic field of that current at another nucleus is the whole coupling,
orbital, Fermi-contact and spin-dipole terms together and with the
relativistic effects on each. There is no separate spin density to add.

``xdens4c.py`` writes the response (closed-shell Dirac-Hartree-Fock in
PySCF; restricted magnetic balance unless ``--balance RKB``):

::

    $ xdens4c.py molecule.xyz outdir --basis unc-pcJ-2 --nuclei 1 2

This gives ``MOL``, ``XDENS4C_NUC`` and ``xdens4c_nuc.json`` in ``outdir``.
The JSON file holds the analytic couplings of PySCF for comparison. In
that directory

::

    $ gimic-prepare --mode shielding --nucleus 1

runs GIMIC with ``nucleus=1`` and ``xdens4c="../XDENS4C_NUC"`` and prints,
for every other nucleus, the coupling tensor, its isotropic value and J in
Hz under the heading "four-component (all terms)", with the contributions
of the atoms and the files ``ssc_<L>_<K>.vtu`` as above. ``--mode 3d
--nucleus K`` gives the current itself. The shielding by reciprocity is
not printed for a four-component current.

Reduced isotropic X–H couplings of the hydrides of group 16 in
10\ :sup:`19` T\ :sup:`2` J\ :sup:`-1` (Dirac-Coulomb Hartree-Fock, point
nuclei, uncontracted dyall.v2z in every program; RKB and RMB are restricted
kinetic and magnetic balance; GIMIC on a grid with 194 to 590 angular
points):

::

                                   H2O       H2S       H2Se      H2Te
    PySCF, RKB                     56.9571   38.8061   24.2727   -20.7081
    DIRAC, RKB                     56.9571   38.8061   24.2728   -20.7083
    PySCF, RMB, moment on X        57.0258   38.8392   24.3005   -20.6923
    PySCF, RMB, moment on H        57.0259   38.8393   24.3017   -20.6891
    ReSpect, RMB, moment on X      57.0248   38.8419   24.2948   -20.7497
    GIMIC, RMB, moment on X        57.0258   38.8385   24.3035   -20.6834
    non-relativistic (g_e = 2)     57.0672   39.7548   42.7918    67.1502

PySCF with kinetic balance and DIRAC agree to all digits, and GIMIC's
integral reproduces the analytic value of the density it was given. The
relativistic effect is −0.07 % for water, −2.3 % for H\ :sub:`2`\ S and
−43 % for H\ :sub:`2`\ Se, and the coupling of H\ :sub:`2`\ Te changes
sign.

Things to know:

- The Dirac equation has g\ :sub:`e` = 2, while the non-relativistic spin
  terms above use the full g\ :sub:`e`, which makes them 0.23 % larger.
  Compare four-component couplings with non-relativistic ones at
  g\ :sub:`e` = 2, otherwise a small relativistic effect is hidden.
- The magnetic balance of the PySCF module is an approximation and not
  exactly symmetric in the two nuclei: the couplings from the moment of X
  and from the moment of H differ by 2e-6 relative for water and 2e-4 for
  H\ :sub:`2`\ Te. GIMIC's integral for the moment on H lies between the
  two analytic values for the heavy hydrides (8e-5 from either for
  H\ :sub:`2`\ Te), for a reason not yet understood. ReSpect, which has
  its own treatment of the magnetic balance, differs from PySCF by up to
  3e-3 (H\ :sub:`2`\ Te). Kinetic balance is symmetric and agrees with
  DIRAC, but its anisotropic components are 2 to 3 % off in this basis set.
- The integrand now contains the contact interaction and varies more
  steeply at the nuclei than the orbital part alone. The default grid of
  ``gimic-prepare`` (numgrid, 86 to 302 angular points) gives all the
  isotropic couplings above within 1e-3 relative of the analytic values;
  the error grows with the nuclear charge (8e-4 for the moment on Te, 4e-4
  with ``--angular 194 590``). The positive and negative contributions
  printed separately depend on the grid much more than their sum.
- Hartree-Fock (with its triplet instabilities, see above) or Kohn-Sham
  with LDA, GGA and hybrid functionals: ``xdens4c.py ... --nuclei 1 2 --xc
  pbe0``. The comparison with DIRAC and ReSpect follows below. No
  meta-GGAs in the export: the PySCF module computes them (see below), but
  they contain a term that is not part of the current.

The same molecules with Kohn-Sham (spin density ψ\ :sup:`†`\ Σψ, as in
DIRAC and ReSpect, ``--spin-density sigma``; LDA is Slater with VWN5):

::

                                   H2O       H2S       H2Se      H2Te
    LDA   PySCF, RKB               36.0936   19.9648   -2.8243   -39.6349
          DIRAC, RKB               36.0936   19.9647   -2.8243   -39.6348
          PySCF, RMB, moment on X  36.1666   19.9975   -2.7958   -39.6191
          ReSpect, RMB, mom. on X  36.1615   19.9943   -2.8089   -39.6392
    PBE   PySCF, RKB               36.1623   18.7910  -13.9121   -61.7498
          DIRAC, RKB               36.1623   18.7911  -13.9118   -61.7507
          PySCF, RMB, moment on X  36.2342   18.8238  -13.8836   -61.7339
          ReSpect, RMB, mom. on X  36.2293   18.8212  -13.8975   -61.7588
    PBE0  PySCF, RKB               39.6568   22.6043   -5.1905   -51.4444
          DIRAC, RKB               39.6568   22.6044   -5.1906   -51.4452
          PySCF, RMB, moment on X  39.7277   22.6370   -5.1622   -51.4286
          ReSpect, RMB, mom. on X  39.7234   22.6349   -5.1775   -51.4661

PySCF and DIRAC agree to 3e-5 or better. ReSpect is within 5e-3, as for
Hartree-Fock (for PBE and PBE0 it needs ``noncollinearity: v2018``). GIMIC
reproduces the PBE0 values of PySCF to 3e-4 relative on the default grid,
except for H\ :sub:`2`\ Se (1.3e-3, and 5e-4 with ``--angular 194 590``),
whose coupling is small; use the finer grid for such couplings. The other
definition of the spin density, ψ\ :sup:`†`\ βΣψ (the default of PySCF),
changes the couplings by 5e-5 for water and 2e-3 for H\ :sub:`2`\ Te.
These basis sets are for comparing programs: from dyall.v2z to dyall.v3z
the coupling of H\ :sub:`2`\ Te changes by 15 % (TPSS).

Meta-GGA functionals (``pyscf.prop.ssc.dks`` only, not exported). With the
gauge-invariant kinetic energy density τ − \|j\|\ :sup:`2`/2n the vector
potential of the nuclear moment cancels for the total density, but not in
the τ of the spin density, which changes by A\ :sub:`K`·j\ :sub:`i` with
the spin current j\ :sub:`i` of the ground state. The module includes this
term (``nuclear_spin_tau``). Its size in the same basis set, magnetic
balance, moment on X; no other program was available for comparison:

::

                                         H2O       H2S       H2Se      H2Te
    TPSS    field-free tau               37.9781   28.2647   -6.2472   -58.1728
            Dobson, without the term     38.0434   28.2690   -6.2051   -58.0282
            Dobson, with the term        38.0408   28.2624   -6.2333   -58.0918
    r2SCAN  field-free tau               37.9239   27.1468  -10.1554   -82.3177
            Dobson, without the term     38.2536   27.2728   -9.9080   -81.7725
            Dobson, with the term        38.2541   27.2753   -9.8953   -81.7482

The term changes the X-H coupling by 0.11 % at most for H\ :sub:`2`\ Te
and by 0.46 % for the small coupling of H\ :sub:`2`\ Se (TPSS), with
opposite signs for the two functionals. It does not depend on the
integration grid (2e-5), and it is stable against added tight s and p
functions on the heavy atom (−0.0636, −0.0639, −0.0641 for H\ :sub:`2`\ Te
with none, one and two shells), although the integral of the perturbed τ
itself grows with them for a point nucleus. From dyall.v2z to dyall.v3z it
changes by 2 % (Se) and 9 % (Te).

Prior work: the four-component current induced by a nuclear moment and
the coupling density obtained from it with the Biot-Savart law were
introduced and visualised in ReSpect by S. Komorovsky, K. Jakubowska,
P. Świder, M. Repisky and M. Jaszuński, *J. Phys. Chem. A* **124**, 5157
(2020), doi:10.1021/acs.jpca.0c02807 (eqs. 2 and 5 to 11, with restricted
magnetic balance, for through-space Se-Se, Se-Te and Te-Te couplings).
GIMIC integrates the same quantity. Two differences: they plot the
isotropic density symmetrised over the two nuclei (their eq. 12), because
the density from the moment of M and the one from the moment of N differ
point by point although the isotropic integrals agree; GIMIC gives the
density for the moment the current was computed for. And their ring
currents around the nuclei, which they connect with the Fermi contact
term (their section 2.1), are part of the same four-component current
here and appear in ``--mode 3d --nucleus K``.

The file format and the checks are in
``doc/four-component-density-format.md``, "Version 4".

What to keep in mind
--------------------

**The basis set.** Near the other nuclei the vector potential of *K* is
large and almost uniform across the core, and a uniform vector potential
acts on the core orbitals like a change of gauge. Standard basis sets cannot
describe that response, exactly as they cannot for a uniform field whose
gauge origin is far away, and here there are no London orbitals to repair
it. The diamagnetic and paramagnetic currents are then both large near
those cores and do not cancel as they should. The divergence of the current
(``calc=divj``, which is zero for an exact current) shows it. Water, moment
of one hydrogen, largest \|div J\| on a grid of 0.25 bohr, which is found
next to the oxygen nucleus:

=====================================================  ===============
current                                                largest div J
=====================================================  ===============
moment of H, def2-SVP                                  15.2
moment of H, def2-QZVPP                                8.9
moment of H, pcJ-2                                     3.2
uniform field, gauge origin at that H, def2-SVP        50.1
uniform field, gauge origin at that H, def2-QZVPP      31.7
uniform field, London orbitals, def2-SVP               0.10
uniform field, London orbitals, def2-QZVPP             0.05
=====================================================  ===============

The integrated couplings are still exactly those of the analytic
calculation in the same basis set, but they converge slowly with it, and
pictures of the current close to the other heavy nuclei should not be
trusted in a standard basis set. Basis sets made for coupling constants,
with tight functions (pcJ-n, aug-cc-pVTZ-J, ccJ-pVXZ), are the better
choice.

**The singularity.** The diamagnetic current grows as :math:`1/r_K^2`
towards the nucleus *K*. A grid point on the nucleus gets a zero
diamagnetic term instead of an infinite one; integration planes through the
nucleus converge slowly.

**The direction.** The reversal of the "field" for a positive component
along the third axis of the grid (see ``magnet``) applies to the moment in
the same way.

**Not included.** Open-shell molecules and relativistic effects, which are
large for the contact term of heavy nuclei. The tropicity analysis and the
profile plots of ``gimic-prepare`` were written for uniform fields and have
not been tried with this current.
