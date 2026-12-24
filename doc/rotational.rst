Rotational g tensor and spin-rotation tensors
=============================================

A rotating molecule has a magnetic moment, described by the rotational g
tensor, and its nuclei feel the magnetic field of the rotating charges,
described by the nuclear spin-rotation tensors :math:`\mathbf{M}_K`:

.. math::

   \Delta E = -\frac{\mu_N}{\hbar}\, \mathbf{B}\cdot\mathbf{g}\cdot\mathbf{J}
   \qquad
   \Delta E_K = -\mathbf{I}_K\cdot\mathbf{M}_K\cdot\mathbf{J}

Both are closely related to the magnetizability and to the nuclear
magnetic shieldings, and GIMIC obtains them from the same two ingredients:
the current density induced by a uniform magnetic field and the electron
density. No other input than the usual ``MOL`` and ``XDENS`` is needed.

Formulas
--------

In atomic units, with :math:`\mathcal{J}^{B_\beta}` the current density
induced by a unit field along :math:`\beta`, :math:`\rho` the electron
density, :math:`\mathbf{I}` the inertia tensor and all positions taken
from the centre of mass:

.. math::

   \mathbf{g} = m_p \left[ \sum_K Z_K \left( R_K^2 \mathbf{1} -
   \mathbf{R}_K \mathbf{R}_K^T \right) + \int \mathbf{D}(\mathbf{r})\,
   d^3r \right] \mathbf{I}^{-1}

.. math::

   D_{\alpha\beta}(\mathbf{r}) = -2 \left[ \mathbf{r} \times
   \mathcal{J}^{B_\beta}(\mathbf{r}) \right]_\alpha - \rho(\mathbf{r})
   \left( r^2 \delta_{\alpha\beta} - r_\alpha r_\beta \right)

For the nucleus *K*, with its g factor :math:`g_K`, the nuclear magneton
:math:`\mu_N = 1/(2 m_p)`, :math:`\mathbf{r}_K = \mathbf{r} -
\mathbf{R}_K` and :math:`\mathbf{R}_{LK} = \mathbf{R}_L - \mathbf{R}_K`:

.. math::

   \mathbf{M}_K = g_K \mu_N \alpha^2 \left[ \sum_{L \neq K} Z_L
   \frac{R_{LK}^2 \mathbf{1} - \mathbf{R}_{LK} \mathbf{R}_{LK}^T}{R_{LK}^3}
   + \int \frac{\mathbf{D}_K(\mathbf{r})}{r_K^3}\, d^3r \right]
   \mathbf{I}^{-1}

where :math:`\mathbf{D}_K` is :math:`\mathbf{D}` with :math:`\mathbf{r}_K`
in place of :math:`\mathbf{r}`.

The first term of :math:`\mathbf{D}` integrates to four times the
magnetizability (to twice the shielding tensor for :math:`\mathbf{D}_K`),
the second removes its diamagnetic part for the gauge origin at the centre
of mass (at the nucleus). These are Eqs. (34) and (35) of Gauss, Ruud and
Helgaker [1]_, who obtain them with rotational London orbitals:

.. math::

   \mathbf{g} = -4 m_p \left( \boldsymbol{\xi} -
   \boldsymbol{\xi}^{\mathrm{dia}}(\mathbf{R}_{CM}) \right) \mathbf{I}^{-1}
   + \mathbf{g}^{\mathrm{nuc}}
   \qquad
   \mathbf{M}_K = 2 g_K \mu_N \left( \boldsymbol{\sigma}_K -
   \boldsymbol{\sigma}_K^{\mathrm{dia}}(\mathbf{R}_K) \right)
   \mathbf{I}^{-1} + \mathbf{M}_K^{\mathrm{nuc}}

In a complete basis set the differences in parentheses are the
paramagnetic magnetizability and the paramagnetic shielding of Flygare's
relations [2]_. Because GIMIC works with the total current density of
gauge-including orbitals, the result does not depend on a gauge origin.

Conventions
-----------

* The first index of a tensor is the component of the magnetic moment (of
  the molecule, or of the nuclear spin), the second the component of the
  rotational angular momentum. The spin-rotation tensor is not symmetric.
* The sign of :math:`\mathbf{M}_K` is that of the energy expression above,
  as in refs. [1]_ and [2]_, Dalton and PySCF. Papers that write the
  coupling as :math:`+c\,\mathbf{I}\cdot\mathbf{J}` quote the opposite
  sign. The tensors are printed in kHz.
* The tensors are printed in the frame of the input and in the principal
  axes of inertia, A, B and C in the order of increasing moment of inertia.
  For a linear molecule the axis A is the molecular axis; it has no moment
  of inertia and its elements are zero.
* The molecule is rigid at the geometry given, see `Not available`_.

Isotopes
--------

The inertia tensor is built from the masses of the most abundant isotopes
(:sup:`1`\ H, :sup:`12`\ C, :sup:`16`\ O, ...). The nuclear g factor is
that of the usual NMR isotope of the element (:sup:`1`\ H, :sup:`13`\ C,
:sup:`14`\ N, :sup:`17`\ O, :sup:`19`\ F, ...), also when this is not the
isotope whose mass is used; the output lists both for every atom. This is
what Dalton and PySCF do. For another isotopologue give the masses and,
if needed, the g factors, one number per atom in the order of ``MOL``,
with 0 for the default. HDO with the deuteron as the second atom::

   Properties {
       rotational_g=on
       spin_rotation=on
       isotope_masses=[0.0, 2.01410178, 0.0]
       nuclear_g=[0.0, 0.8574382, 0.0]
   }

To reproduce the spin-rotation constant of :sup:`17`\ O in
:sup:`12`\ C\ :sup:`17`\ O exactly, give the mass of :sup:`17`\ O as well.
Published spin-rotation constants are those of the isotopologue that was
measured or calculated, usually the one with the NMR isotope of the nucleus
in question, so a comparison needs one run per isotopologue.

Accuracy
--------

The spin-rotation tensors are as accurate as the shieldings GIMIC
integrates: they agree with the analytic values of Dalton and PySCF to
about 0.001 kHz in any basis set, the error of the default grid.

The rotational g tensor is as accurate as the magnetizability integrated
from the current density. That integral reaches the analytic
magnetizability only in a large basis set, and g amplifies the difference,
since its electronic part is a small difference of large numbers. For HF
and H\ :sub:`2`\ O at the Hartree-Fock level the deviation from the
analytic g tensor is 4 to 6 % in cc-pVDZ, 0.3 % in aug-cc-pVTZ and below
0.1 % in aug-cc-pVQZ. Use a basis set with diffuse functions of at least
triple-zeta quality.

Running the calculation
-----------------------

With ``gimic-prepare`` (see :doc:`scripts`)::

   gimic-prepare --mode shielding --rotational-g --spin-rotation --yes

or in the input, together with a grid of ``gimic-prepare --mode
shielding``::

   Essential {
       prop=on
   }
   Properties {
       rotational_g=on
       spin_rotation=on
       nuclei=[2, 3]
   }

``nuclei`` chooses the nuclei of the spin-rotation tensors, as it does for
the shieldings.

Output
------

For the g tensor and for each spin-rotation tensor GIMIC prints the tensor
in the input frame (``g row``, ``M row``) and in the principal axes
(``principal row``), the diagonal elements split into the contribution of
the nuclei, of the current density and of the electron density, the contributions of the atoms of the integration grid
to the electronic part of each diagonal element and of their mean, and the
split of the electronic part into positive and negative contributions (for
the mean also atom by atom), as for the shieldings. The atom contributions
and the signs add up to the electronic part.

The densities are written to ``rotg.vtu`` and ``nsr_<N>.vtu`` for ParaView,
on the mesh of the shielding densities. The arrays ``rotg_aa``,
``rotg_bb`` and ``rotg_cc`` (``nsr_aa``, ...) are the integrands of the
electronic part of the diagonal elements in the principal axes, per
bohr\ :sup:`3`; ``rotg`` (``nsr``) is their mean. The contribution of the
nuclei is not a density and is only printed.

Spin-rotation constants
~~~~~~~~~~~~~~~~~~~~~~~

Tables of spin-rotation constants give :math:`\mathbf{C}_K =
-\mathbf{M}_K`, for the energy :math:`+\mathbf{I}_K\cdot\mathbf{C}_K
\cdot\mathbf{J}`, in the principal axes of inertia. GIMIC prints this
tensor after each :math:`\mathbf{M}_K` (``C row A``, ``C row B``, ``C row
C``) and its diagonal elements with their mean (``CAA, CBB, CCC, mean``),
in kHz::

    spin-rotation constants C = -M in kHz (energy +I.C.J)
    in the principal axes of inertia
    C row A      -24.781015        0.000000        0.000000
    C row B        0.000000      -19.519750       -0.000000
    C row C        0.000000       -0.000000      -13.257279
    CAA, CBB, CCC, mean:       -24.781015      -19.519750      -13.257279      -19.186015

For a linear molecule ``CBB`` and ``CCC`` are the constant, and the mean is
two thirds of it.

When moments of inertia are equal, the principal axes are not unique, and
the diagonal elements of a nucleus that is not on the symmetry axis depend
on the choice. GIMIC then chooses the axes for each nucleus, says so and
prints them (``C axis A``, ..., in the frame of the input):

* symmetric top with :math:`I_B = I_C` (prolate, as CH\ :sub:`3`\ F): B
  points from the axis A to the nucleus, C is perpendicular to both;
* symmetric top with :math:`I_A = I_B` (oblate, as NH\ :sub:`3`): A points
  from the axis C to the nucleus, B is perpendicular to both;
* spherical top (CH\ :sub:`4`): A points from the centre of mass to the
  nucleus, so ``CAA`` is the constant along that line and ``CBB`` and
  ``CCC`` those perpendicular to it.

A nucleus on the symmetry axis or at the centre of mass keeps the axes of
:math:`\mathbf{M}_K`. Moments of inertia count as equal when they differ by
less than :math:`10^{-5}` of the largest. Papers do not all use these axes
for symmetric and spherical tops; with the printed tensor and axes the
constants can be turned into any other.

Only the sign and the axes differ from :math:`\mathbf{M}_K`. The densities
and the contributions of the atoms are those of :math:`\mathbf{M}_K`.

Mass-free densities
~~~~~~~~~~~~~~~~~~~

The densities of g and M contain :math:`\mathbf{I}^{-1}`, and those of M
also :math:`g_K \mu_N \alpha^2`. A molecule with larger moments of
inertia therefore has smaller values everywhere, and one isovalue does not
compare molecules, isotopologues or different nuclei. With
``Properties.rotational_density=electronic`` (``gimic-prepare
--rotational-density electronic``) the files contain instead the same
integrands without these factors, in the units of familiar quantities:

* ``rotg.vtu``: ``xi_p_aa``, ``xi_p_bb``, ``xi_p_cc`` and their mean
  ``xi_p``, the density of :math:`\boldsymbol{\xi} -
  \boldsymbol{\xi}_\mathrm{dia}` with the gauge origin at the centre of
  mass, :math:`-\mathbf{D}/4`, in a.u. per bohr\ :sup:`3`;
* ``nsr_<N>.vtu``: ``sigma_p_aa``, ... and ``sigma_p``, the density of
  :math:`\boldsymbol{\sigma}_K - \boldsymbol{\sigma}_{\mathrm{dia},K}`
  with the gauge origin at the nucleus, :math:`\alpha^2
  \mathbf{D}_K/(2 r_K^3)`, in ppm per bohr\ :sup:`3`.

Here the diamagnetic part is the exact expectation value of the
diamagnetic operator, not GIMIC's ``diamag`` switch, so the
:math:`\sigma_\mathrm{p}` density is not the paramagnetic shielding
density of a ``paramag=on`` run. The components are still the diagonal
elements in the principal axes of inertia. Their integrals are printed in
both modes (``xi_p``, ``sigma_p``: AA, BB, CC, mean); multiplied by the
factors above they give the electronic part of g and M. Because
:math:`\mathbf{I}^{-1}` is diagonal in the principal axes, a single
component has the same shape in both modes and only the isovalue changes;
the mean differs, because :math:`\mathbf{I}^{-1}` weights the axis with
the smallest moment of inertia most.

Not available
-------------

* **Open-shell molecules.** GIMIC stops when ``rotational_g`` or
  ``spin_rotation`` is asked for with ``openshell=true``, and
  ``gimic-prepare`` refuses ``--openshell`` with these options. The
  formulas above hold for closed shells; with unpaired electrons the
  electron spin contributes as well.
* **Vibrational corrections.** The molecule is rigid at the geometry given:
  there is no vibrational averaging and no temperature dependence, and the
  Thomas precession term (zero at an equilibrium geometry) is left out. A
  comparison with experiment needs these corrections from elsewhere; a
  comparison with other calculations at the same geometry does not.
* **Relativistic effects.** GIMIC stops when these properties are asked for
  with four-component or two-component densities (``xdens4c``,
  ``xdens2c``). The formulas use the
  non-relativistic relations between g and the magnetizability and between
  the spin-rotation and shielding tensors, which do not hold in
  relativistic theory.

How to read the densities
-------------------------

* **They are not unique.** Only the integrals are observables. Anything
  that integrates to zero can be added to the integrand without changing
  the tensor, so a different but equivalent formula gives a different
  picture, just as for the shielding density. The densities written here
  are the integrands of the formulas above.
* **The electronic part is a small difference of large terms.** The
  current term and the density term have opposite signs and are each
  several times larger than their sum (HF, cc-pVDZ, g\ :sub:`BB`: 2.95
  and -3.21). The density therefore has positive and negative regions, its
  values near the nuclei hide everything else, and the colour range has to
  be set by hand in ParaView. The positive and negative contributions in
  the output show how much cancels.
* **The g density depends on where r is measured from.** The centre of
  mass is part of the definition of the g tensor (the molecule rotates
  about it), so the origin is not a free choice, but the density at a point
  grows with its distance from the centre of mass and does not look like a
  shielding density. In a finite basis the induced current is not exactly
  conserved, and measuring r from another point changes the current term
  slightly (about 1 % in cc-pVDZ); the formula above always uses the centre
  of mass.
* **The spin-rotation density is centred on its nucleus** and falls off as
  :math:`1/r_K^3` like the shielding density of that nucleus, so it is
  dominated by the region near it. A few points very close to the nuclei
  can be left out of the ParaView mesh (gimic-prepare says how many); they
  are still integrated.
* **The atom contributions are a partition of the grid**, given by the
  weights of the integration grid, not a physical partition of the
  molecule, as for the shieldings.
* **Only the diagonal elements in the principal axes are written as
  densities.** Off-diagonal elements, which a molecule of low symmetry can
  have also in the principal axes, are only printed.
* **The g tensor needs a large basis.** It is as accurate as the
  integrated magnetizability: a few per cent off in cc-pVDZ, below 0.1 %
  in aug-cc-pVQZ. The spin-rotation tensors are accurate in any basis.

.. [1] J. Gauss, K. Ruud, T. Helgaker, J. Chem. Phys. 105, 2804 (1996).
.. [2] W. H. Flygare, Chem. Rev. 74, 653 (1974).
