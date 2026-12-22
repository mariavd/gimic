Hyperfine couplings and paramagnetic shieldings
===============================================

For an open-shell molecule (``openshell=true``) the current density that
GIMIC integrates gives the orbital part of the nuclear magnetic shieldings
only. The NMR shielding of a paramagnetic molecule has a second,
temperature-dependent part that comes from the unpaired electrons and is
usually much the larger one. In the simplest approximation it is fixed by
the hyperfine coupling tensors, and those are integrals over the spin
density :math:`\rho_s = \rho_\alpha - \rho_\beta`, which GIMIC has on its
integration grid anyway. ``hyperfine=on`` in the ``Properties`` section
(``gimic-prepare --mode shielding --openshell --hyperfine``) computes both.

What is computed
----------------

The hyperfine coupling tensor of nucleus *K* to first order, without
relativistic corrections, in atomic units:

.. math::

   A_{K,ab} = \frac{\alpha^2 g_e g_K}{8 S m_p}
   \left[ \frac{8\pi}{3}\, \rho_s(\mathbf{R}_K)\, \delta_{ab}
   + \int \rho_s(\mathbf{r})\,
     \frac{3 r_{K,a} r_{K,b} - r_K^2 \delta_{ab}}{r_K^5}\, d^3r \right]

with :math:`\mathbf{r}_K = \mathbf{r} - \mathbf{R}_K`, the total spin
:math:`S = (N_\alpha - N_\beta)/2`, the electron g factor
:math:`g_e`, the nuclear g factor :math:`g_K` and the proton mass
:math:`m_p`. The first term is the Fermi contact coupling: the spin density
at the nucleus, evaluated from the density matrices. The second is the
spin-dipole coupling, a traceless tensor that is integrated on the grid.
Its integrand is what ``hfc_<N>.vtu`` holds. The tensors are printed in MHz.

The spin part of the shielding at the temperature *T* for a spin multiplet
with an isotropic g factor equal to :math:`g_e` and without zero-field
splitting (the Curie term):

.. math::

   \sigma^S_{K} = -\frac{g_e \mu_B\, S(S+1)}{3 k T}\,
   \frac{A_K}{g_K \mu_N}

which does not depend on the isotope. Its isotropic part is the contact
shift, its anisotropy comes from the dipolar coupling. GIMIC prints the
tensor, its isotropic part, and the sum with the isotropic orbital
shielding when the shieldings are computed in the same run.

With ``gtensor=on`` in the same run (see :doc:`gtensor`) the g tensor
computed from the spin current replaces :math:`g_e`:

.. math::

   \sigma^S_{K} = -\frac{\mu_B\, S(S+1)}{3 k T}\,
   \frac{\mathbf{g} \cdot \mathbf{A}_K}{g_K \mu_N}

Its isotropic part is then printed in two pieces: the contact shift with
the isotropic g value, and the pseudocontact shift, which comes from the
anisotropy of g together with the dipolar coupling. Both versions are
printed, and the sum with the orbital shielding uses the one with the g
tensor.

Input
-----

::

    openshell=true

    Properties {
        hyperfine=on
        temperature=298.15     # K
        nuclei=[1, 2]          # default: all
        nuclear_g=[0, 0.8574]  # optional: another isotope (here 2H for atom 2)
    }

``nuclear_g`` has one number per atom, 0 for the usual NMR isotope of the
element. With ``gimic-prepare``::

    $ gimic-prepare --mode shielding --openshell --hyperfine --temperature 298.15

The block that GIMIC prints is also appended to ``shieldings.txt``.

Output
------

For each nucleus: the spin density at the nucleus, the Fermi contact
coupling, the dipolar and the total tensor in MHz, the spin part of the
shielding tensor in ppm, and the isotropic orbital, spin and total
shielding. The rows of the tensors belong to the components of the nuclear
spin, the columns to those of the electron spin (A) or of the field
(shielding); both tensors are symmetric at this level.

``hfc_<N>.vtu`` holds four arrays on the integration grid: ``spin_density``
and ``hfc_dip_xx``, ``hfc_dip_yy``, ``hfc_dip_zz``, the integrands of the
diagonal of the dipolar tensor in MHz per bohr\ :sup:`3`. They show which
regions of the spin density a nucleus couples to, and with which sign. The
contact term has no density: it is a point value.

Limits
------

* First order and non-relativistic. The spin-orbit correction to the
  coupling (second order, needs the response of the wave function) is not
  included; it matters for heavier elements.
* The shielding formula holds for an isolated spin multiplet without
  zero-field splitting, which matters for :math:`S > 1/2`. Without
  ``gtensor=on`` it also assumes :math:`g = g_e`, which leaves out the
  deviation of the g tensor and its anisotropy (the pseudocontact shift).
  Programs that compute the g tensor give slightly different numbers for
  this reason.
* The spin density is that of the unrestricted determinant with
  :math:`M_S = S`. Spin contamination enters as it is.
* The contact term depends on the basis set at the nucleus much more
  strongly than the currents do; standard valence basis sets are often not
  enough for quantitative couplings.
* The dipolar integrand is steep at the nucleus (it falls off only as
  :math:`r^{-3}` times the anisotropy of the spin density). On the default
  grid of ``gimic-prepare`` the dipolar tensors agree with the analytic
  ones to about 0.01 MHz for hydrogen and better for heavier nuclei.

Validation
----------

NH\ :sub:`2` radical in a general orientation, densities from
``pyscf2gimic.py``: the tensors agree with the analytic first-order tensors
of PySCF (``pyscf.prop.hfc``, Fermi contact and spin dipole) to
:math:`10^{-6}` MHz for N and 0.01 MHz for H (UHF/def2-SVP and 6-31G). The
isotropic spin shieldings at 298 K agree with the hyperfine part printed by
TURBOMOLE's ``mpshift`` (UHF/def2-TZVP) to 0.1 % for N (−18717 against
−18736 ppm) and 0.02 % for H (2782.7 against 2782 ppm); ``mpshift`` uses
its computed g tensor, which differs from the one of :doc:`gtensor`. The test ``prepare-tool`` checks the PySCF numbers.

The picture of hyperfine couplings and paramagnetic shieldings as
Biot–Savart integrals over a spin current, the curl of the spin density,
is worked out in A. Soncini, *J. Chem. Theory Comput.* **3**, 2243 (2007)
and F. F. Summa, S. Coriani and A. S. P. Gomes, arXiv:2603.24467. The
integrals above are the same quantities written with the spin density
itself.
