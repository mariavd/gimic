Anapole magnetizability
=======================

A uniform magnetic field **B** induces an anapole (toroidal) moment
**a** = *a* **B** in a molecule. The tensor *a* is the anapole
magnetizability. The same tensor gives the magnetic dipole moment that is
induced by a magnetic field with a non-zero curl. Its isotropic part,
tr(*a*)/3, is a pseudoscalar: it is zero for achiral molecules and has
opposite signs for the two enantiomers of a chiral molecule.

GIMIC obtains *a* from the current density induced by the uniform field,
as one more moment of the current next to the magnetizability:

.. math::

   a_{\alpha\beta} = \frac{1}{6} \int \left[ \mathbf{r} \times
   \left( \mathbf{r} \times \mathcal{J}^{B_\beta}(\mathbf{r}) \right)
   \right]_\alpha \, d^3r

No other input than the usual ``MOL`` and ``XDENS`` is needed. The
expression follows from the energy of a current density in the field
:math:`\mathbf{B}(\mathbf{r}) = \frac{1}{2}\mathbf{C}\times\mathbf{r}`
(with the curl :math:`\mathbf{C}` and the vector potential
:math:`\mathbf{A} = -\frac{1}{3}\mathbf{r}\times\mathbf{B}`), which is
:math:`-\mathbf{C}\cdot\mathbf{a}`. For a conserved current it is equal to
:math:`-\frac{1}{4}\int r^2 \mathbf{J}\, d^3r` and to the toroidal dipole
moment :math:`\frac{1}{10}\int [(\mathbf{r}\cdot\mathbf{J})\mathbf{r} -
2r^2\mathbf{J}]\, d^3r`.

Running the calculation
-----------------------

With ``gimic-prepare`` (see :doc:`scripts`) one command in the directory
with ``MOL`` and ``XDENS`` builds the grid and the mesh, runs GIMIC and
prints the tensor::

    gimic-prepare --mode shielding --anapole --threads 8 --yes

``--anapole-origin X Y Z`` sets the point from which **r** is measured, in
bohr; the default is the centre of the nuclei (the mean of their
positions). ``--no-shielding --no-magnetizability`` leave only the anapole
magnetizability.

The integration uses the same numgrid grid as the shielding constants and
the magnetizability. In a hand-written input, set ``anapole=on`` in the
``Properties`` section in addition to ``prop=on``::

    Essential {
        prop=on
    }

    Properties {
        anapole=on
        # anapole_origin=[0.0, 0.0, 0.0]
    }

Output
------

* The tensor in atomic units. The row is the component of the anapole
  moment, the column the direction of the magnetic field. The sign
  convention of the current is that of the magnetizability printed above
  it.
* The isotropic anapole magnetizability, in atomic units and in
  J T\ :sup:`-2` m (1 au = 4.17576 x 10\ :sup:`-39` J T\ :sup:`-2` m),
  and the sums of the positive and of the negative contributions to it.
* The isotropic value with the origin moved by (1,1,1) bohr, and the
  change. See below.
* The contribution of the grid points of each atom to the isotropic value.
* With a tetrahedral mesh (``grid.1.ele``): ``anapole.vtu`` with the
  arrays ``anapole``, the density of the isotropic value, and
  ``anapole_xx``, ``anapole_yy`` and ``anapole_zz``, the densities of the
  diagonal elements.

Dependence on the origin
------------------------

Moving the origin by **d** changes the tensor by
:math:`-\frac{1}{2}\epsilon_{\alpha\gamma\delta} d_\gamma
\chi_{\delta\beta}`, where :math:`\chi` is the magnetizability. Since
:math:`\chi` is symmetric the isotropic value does not change. The other
elements, the contributions of the atoms and the densities in the ``.vtu``
files do depend on the origin, and the positive and negative contributions
too.

This holds exactly for a conserved current. In a finite basis set the
current is not exactly conserved, so the printed change of the isotropic
value with the origin should be small compared to the value itself. If it
is not, the basis set or the grid is not sufficient.

Basis sets
----------

The integrand weights the current with :math:`r^2`, so the outer region of
the molecule counts more than for shielding constants or ring currents, and
the isotropic value is usually a small remainder of large tensor elements
of opposite sign. Basis sets with diffuse functions are needed. For
H\ :sub:`2`\ O\ :sub:`2` at the Hartree-Fock level (dihedral angle
120°, origin at the O-O midpoint, atomic units):

=========================  =======  ======  =========  ===========
basis set                  xx       yy      isotropic  origin test
=========================  =======  ======  =========  ===========
def2-TZVP                  -0.2595  0.2311  -0.01501   31 %
def2-TZVPD                 -0.2618  0.2294  -0.01627   5.0 %
aug-cc-pVTZ                -0.2688  0.2345  -0.01744   2.1 %
aug-cc-pVQZ                -0.2679  0.2328  -0.01753   0.7 %
aug-cc-pVQZ, uncontracted  -0.2679  0.2328  -0.01754   0.6 %
def2-QZVPD                 -0.2679  0.2330  -0.01724   1.9 %
d-aug-cc-pVDZ              -0.2689  0.2332  -0.01695   17 %
d-aug-cc-pVTZ              -0.2687  0.2328  -0.01768   1.4 %
d-aug-cc-pVQZ              -0.2684  0.2329  -0.01760   0.4 %
=========================  =======  ======  =========  ===========

The origin test is the printed change of the isotropic value for an origin
moved by (1,1,1) bohr, relative to the value. It shrinks as the basis set
grows, because it measures how far the current of the finite basis set is
from being conserved. The tensor elements converge quickly once diffuse
functions are present (even d-aug-cc-pVDZ is within 1 % of d-aug-cc-pVQZ),
the isotropic value much more slowly: it is about -0.0176 au, and only
aug-cc-pVQZ and d-aug-cc-pVQZ have origin tests below 1 %. A second set of
diffuse functions helps the isotropic value more than going from
def2-TZVPD to def2-QZVPD. def2-TZVP without diffuse functions is not
sufficient. This is one molecule at one level of theory: check the origin
test of your own calculation.

.. note::

   ``MOL`` files written by Turbomole's ``mpshift`` for augmented basis
   sets can list the diffuse shells after the others. GIMIC assigns the
   angular momentum by position and stops with an error if the electron
   count is not a whole number; regenerate the file with ``turbo2gimic.py``
   in that case.

Comparison with published values
--------------------------------

Sen, Lange and Tellgren (arXiv:1803.04776) define the anapole moment as
:math:`-\frac{1}{3}\int \mathbf{r}\times(\mathbf{r}\times\mathbf{j})
\,d^3r` and put the field index first, so GIMIC's tensor corresponds to
half the transpose of theirs. For H\ :sub:`2`\ O\ :sub:`2` GIMIC agrees
with their tensor :math:`\mathcal{M}'` to 0.6 % in every element. Their
:math:`\mathcal{M}` and :math:`\mathcal{M}''` are 5.5 % and 7 % larger
in the xx and yy elements, by an amount that is the same in all basis sets
of their tables; the reason is not known.

The integrand is not unique: the three expressions above have the same
integral for a conserved current, but different densities.
