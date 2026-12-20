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
are those of the xyz file, which are also those of ``MOL``.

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

Everything else is used as before: ``magnet`` is now the direction of the
nuclear moment, and ``calc=cdens``, ``calc=integral`` and ``calc=divj``, the
grids and the output files work on the new current. Open-shell molecules are
not supported.

``gimic-prepare`` takes ``--nucleus K`` in two modes:

::

    $ gimic-prepare --mode 3d --nucleus 4 --field 0 0 -1
    $ gimic-prepare --mode shielding --nucleus 4 --nuclei 1 2

The first writes the current density in a box (``3D_nucleus4/jvec.vti``),
the second the couplings described below (``coupling_4/``).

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
and PSO) of Ramsey's theory. **The Fermi-contact and spin-dipole terms are
not included**: they come from spin densities and not from currents, and
they usually dominate the coupling constant. What GIMIC gives is the part
of the coupling that can be traced to a current, and where in space it
arises. GIMIC prints the tensor in :math:`10^{19}\ \text{T}^2\text{J}^{-1}`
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

``test/nuclear-moment`` repeats these checks for water in cc-pVDZ.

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

**Not included.** Open-shell molecules, the Fermi-contact and spin-dipole
contributions, and relativistic effects. The tropicity analysis and the
profile plots of ``gimic-prepare`` were written for uniform fields and have
not been tried with this current.
