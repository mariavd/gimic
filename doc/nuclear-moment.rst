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
needed, three per nucleus. ``pyscf2gimic.py`` writes it (closed-shell
Hartree-Fock and DFT):

::

    $ pyscf2gimic.py molecule.xyz --basis pcJ-2 --xc b3lyp --nuclei 1,4
    $ pyscf2gimic.py molecule.xyz --basis pcJ-2 --hf --nuclei all

This gives ``XDENS_NUC`` next to ``MOL`` and ``XDENS``. The atom numbers
are those of the xyz file, which are also those of ``MOL``. With
``--coupling fc`` the script also writes ``XDENS_NUC_SPIN`` for the
Fermi-contact part of the couplings, see below.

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
    induce (``pyscf2gimic.py --coupling fc``). If the file exists and
    ``Essential.prop=on``, the Fermi-contact part of the couplings is
    computed as well; without the file the run is as before.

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
Fermi-contact part.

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
terms come from spin densities and not from currents; the Fermi-contact
term, which usually dominates the coupling constant, is described in the
next section, and the spin-dipole response is not included. GIMIC prints the tensor in :math:`10^{19}\ \text{T}^2\text{J}^{-1}`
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

The Fermi-contact part
----------------------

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

``pyscf2gimic.py --nuclei ... --coupling fc`` writes the spin density
:math:`n^{K}(\mathbf{r}) = \rho_\alpha - \rho_\beta` that the contact
operator of each nucleus induces (file ``XDENS_NUC_SPIN``, one more
response calculation per nucleus, with the triplet kernel). With this file
GIMIC prints, after the orbital part, for each partner nucleus *L*:

.. math::

   K^{\mathrm{FC}}_{LK} = \alpha^4 \left(\frac{g_e}{2}\right)^2
   \frac{8\pi}{3}\, n^{K}(\mathbf{R}_L)
   \qquad
   K^{\mathrm{SD-FC}}_{LK,\alpha\beta} = \alpha^4
   \left(\frac{g_e}{2}\right)^2 \int \frac{3\, r_{L\alpha} r_{L\beta} -
   r_L^2\, \delta_{\alpha\beta}}{r_L^5}\; n^{K}(\mathbf{r})\, d^3r

- **FC–FC**, the Fermi-contact term: the induced spin density at the
  nucleus *L*. It is isotropic, it is a point value and not an integral,
  and it does not depend on the grid.
- **SD–FC**, the spin-dipole operator of *L* acting on the contact response
  of *K*: a tensor without trace, which adds to the anisotropy of the
  coupling and not to the coupling constant. Its counterpart **FC–SD** is
  the transpose of the SD–FC tensor of the run with the moment on *L*, so
  two runs give both cross terms.
- The sum of the orbital tensor, FC–FC and SD–FC, and the coupling constant
  in Hz from the orbital and the contact part.

**The spin-dipole response of K is not included**, so the SD–SD term is
missing from the coupling constant and FC–SD from the tensor of a single
run. SD–SD is usually small for couplings across single bonds (0.7 Hz of
−90 Hz for O–H in the water example below) and larger for multiple bonds
and for couplings that do not involve hydrogen.

The electron g factor is the full :math:`g_e = 2.00232`, as in the
hyperfine coupling and as in Dalton; PySCF sets :math:`g_e = 2`, which makes
its Fermi-contact terms 0.23 % smaller.

Two files show the result (grid of ``gimic-prepare --mode shielding``):

* ``sscspin_<K>.vtu``, array ``spin_fc``: the induced spin density, in
  atomic units per unit of :math:`\alpha^2 m_K`. The contact term has no
  integrand; this density is its picture, and its value at each other
  nucleus is that nucleus's contact coupling with *K*. It is large and
  positive at *K*, so the colour range has to be set by hand.
* ``sscspin_<L>_<K>.vtu``, arrays ``sdfc_xx``, ``sdfc_yy``, ``sdfc_zz``:
  the integrand of the diagonal of the SD–FC tensor at *L*, in
  :math:`10^{19}\ \text{T}^2\text{J}^{-1}` per bohr\ :sup:`3`, and
  ``spin_fc`` again.

*Hartree–Fock and the triplet instability.* The spin density is a triplet
response. Hartree–Fock wave functions of molecules with multiple bonds
(ethene, ethyne, N\ :sub:`2`, CO) are close to or beyond a triplet
instability, and the contact term is then far too large or meaningless.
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

The Fermi-contact part, same molecule, cc-pVDZ:

- The contact term from GIMIC equals the analytic one of PySCF
  (``pyscf.prop.ssc``, scaled to the same :math:`g_e`) to 7·10\ :sup:`-7`
  relative, the precision of the files.
- The SD–FC tensor against analytic integrals over the same response:
  2·10\ :sup:`-6` relative at oxygen and 4·10\ :sup:`-4` at hydrogen on the
  default grid, where the grid of the neighbouring heavy atom limits the
  dipolar integral.
- The contact coupling from the moment of either nucleus is the same to
  10\ :sup:`-9`. ``pyscf2gimic.py`` refines the response for this: PySCF's
  own solver stops at a relative residual of about 10\ :sup:`-7`, which
  leaves its small H–H contact coupling uncertain by 10\ :sup:`-5`.

Against Dalton 2020.1, a program that shares no code with PySCF (water, O at
(0, 0, 0.1173) Å, H at (0, ±0.7572, −0.4692) Å, cc-pVDZ; B3LYP is the
variant with VWN3 correlation, ``B3LYPg`` in Dalton and ``b3lyp`` in PySCF).
Coupling constants in Hz for :sup:`17`\ O and :sup:`1`\ H:

=======  =====  ============  ===========  ==========  ==========  =========
method   pair   orbital       orbital      contact     contact     SD–SD
                GIMIC         Dalton       GIMIC       Dalton      Dalton
=======  =====  ============  ===========  ==========  ==========  =========
HF       O–H    −11.9510      −11.9510     −78.8007    −78.8008    0.6814
HF       H–H    −0.2498       −0.2497      −15.3673    −15.3673    1.0854
B3LYP    O–H    −12.3023      −12.3023     −57.2330    −57.2330    0.0141
B3LYP    H–H    0.4408        0.4408       −4.0119     −4.0119     0.7744
=======  =====  ============  ===========  ==========  ==========  =========

The last column is what GIMIC does not have yet. The sum of the two cross
terms (SD–FC of the run with the moment on O plus the transposed SD–FC of
the run with the moment on H) agrees with Dalton's SD–FC tensor within
0.006 of elements up to 5.6 · 10\ :sup:`19` T\ :sup:`2` J\ :sup:`-1`, the
grid error named above.

``test/nuclear-moment`` repeats these checks for water in cc-pVDZ, the
Fermi-contact part against PySCF. ``tools/pyscf2gimic/check_nuclear_spin.py``
checks the conversion of the file.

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

**Not included.** Open-shell molecules, the spin-dipole response (the SD–SD
term of the coupling constant), and relativistic effects, which are large
for the contact term of heavy nuclei. The tropicity analysis and the
profile plots of ``gimic-prepare`` were written for uniform fields and have
not been tried with this current.
