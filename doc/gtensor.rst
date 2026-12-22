EPR g tensor from the spin current
==================================

The Zeeman splitting of a free electron spin is given by
:math:`g_e = 2.0023`. In a molecule the splitting of the unpaired spin
depends on the direction of the field and is described by the g tensor,
:math:`H = \mu_B\, \mathbf{B} \cdot \mathbf{g} \cdot \mathbf{S}`. The
quantity of interest is the shift :math:`\Delta g = g - g_e`, a few hundred
to a few thousand ppm for radicals of light elements.

The shift is a current-density property. The field induces orbital
currents of the alpha and of the beta electrons. In an open-shell molecule
the two differ, and their difference is a spin current
:math:`\mathbf{j}_s = \mathbf{j}_\alpha - \mathbf{j}_\beta`. Spin-orbit
coupling ties the spin to the orbital motion around the nuclei, so that a
spin current circulating around the nuclei changes the energy of the spin
in the field. ``gtensor=on`` in the ``Properties`` section
(``gimic-prepare --mode shielding --openshell --gtensor``) integrates this.

What is computed
----------------

In atomic units, with :math:`S = (N_\alpha - N_\beta)/2`:

.. math::

   \Delta g_{ba} = \frac{\alpha^2}{2S} \sum_N Z_N \int
   \frac{[\mathbf{r}_N \times \mathbf{J}_s^{B_b}(\mathbf{r})]_a}{r_N^3}\, d^3r
   \;-\; \delta_{ab}\, \frac{\alpha^2}{S}
   \left( \langle T \rangle_\alpha - \langle T \rangle_\beta \right)

where :math:`\mathbf{J}_s^{B_b}` is the spin current density tensor for the
field component *b* as GIMIC computes it (the file ``jvecspindens.vtu``
holds it for the chosen field), :math:`\mathbf{r}_N` points from nucleus
*N*, and the sum runs over all nuclei. The index *b* is the component of
the field, *a* that of the spin.

The first term is the same Biot–Savart integral as for the nuclear magnetic
shielding, with two differences: the spin current takes the place of the
total current, and every nucleus contributes, weighted by its charge.
Where the shielding measures the field that the induced current makes at
one nucleus, the g shift measures how much spin current circulates around
the nuclei. It contains the cross term of the one-electron spin-orbit
operator with the orbital Zeeman operator (through the paramagnetic part of
the current) and the one-electron gauge correction (through the diamagnetic
part); with GIAOs it does not depend on the gauge origin. The second term
is the relativistic mass correction, the kinetic energy of the spin
density.

The spin-orbit charges
----------------------

The integral uses the one-electron spin-orbit operator. With the bare
nuclear charges it overestimates the shift, because the other electrons
screen the nuclei (the two-electron spin-same-orbit and spin-other-orbit
terms, typically a quarter to a third for second-row elements). By default
GIMIC therefore uses the effective charges of Koseki, Schmidt and Gordon,
*J. Phys. Chem.* **96**, 10768 (1992), for H to Ar, and the nuclear
charges for heavier elements. ``so_effective_charges=off`` takes the
nuclear charges throughout, and ``so_charges=[...]`` sets a charge for each
atom (0 for the default).

Input and output
----------------

::

    openshell=true

    Properties {
        gtensor=on
        so_effective_charges=on    # default
    }

GIMIC prints the spin-orbit part of :math:`\Delta g` as a tensor in ppm
(row = field component, column = spin component), the mass correction, the
total shift, the g tensor, and the isotropic spin-orbit part split by the
nucleus of the spin-orbit operator. The principal g values of an experiment
are the square roots of the eigenvalues of
:math:`\mathbf{g}\mathbf{g}^T`.

``gshift.vtu`` holds the integrands on the grid: ``gshift_xx``,
``gshift_yy`` and ``gshift_zz``, the diagonal of the spin-orbit part summed
over the nuclei, and ``gshift_mc``, the mass correction, in ppm per
bohr\ :sup:`3`. The density shows which atoms and which regions of the spin
current produce the shift and with which sign. It is steep at the nuclei,
so the colour range has to be set by hand in ParaView.

With ``hyperfine=on`` in the same run the spin part of the shieldings is
also printed with this g tensor in place of :math:`g_e` (see
:doc:`hyperfine`).

Limits
------

* The two-electron spin-orbit terms enter only through the effective
  charges, and the two-electron gauge correction not at all. For
  NH\ :sub:`2` (UHF/def2-TZVP) the largest principal shift is 4848 ppm with
  effective charges, 7529 ppm with nuclear charges and 4268 ppm with the
  full two-electron terms of PySCF: the effective charges remove most of
  the error of the bare operator but still overshoot by about 14 % here.
* First order in the spin-orbit coupling and no scalar relativistic
  effects: for light elements.
* The spin current is that of the unrestricted determinant, with its spin
  contamination.

Validation
----------

Densities from ``pyscf2gimic.py``, compared with ``pyscf.prop.gtensor``
restricted to the same terms (one-electron spin-orbit and gauge correction,
mass correction; GIAOs), UHF/def2-SVP in general orientations on the
default grid of ``gimic-prepare``: NH\ :sub:`2` with effective charges
within 0.0002 ppm, HCO with nuclear charges within 0.02 ppm and triplet
O\ :sub:`2` with effective charges within 0.01 ppm, all nine components.
HCO has a non-symmetric tensor, which fixes the order of the indices. The test
``prepare-tool`` checks NH\ :sub:`2`/6-31G. The expression is that of
C. J. Pickard and F. Mauri, *Phys. Rev. Lett.* **88**, 086403 (2002), who
use it for solids.
