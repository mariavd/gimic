Properties of a current in a finite magnetic field
==================================================

Experimental. For the density of a calculation in a finite magnetic field
(``xdensff``, see ``doc/finite-field-density-format.md``) GIMIC has the
current of that state itself, not its derivative with respect to the field.
``Essential.prop=on`` integrates it over the molecular grid of
``gimic-prepare --mode shielding`` to

* the magnetic field of the current at the nuclei, and
* the magnetic moment of the current.

Repeated for a series of field strengths, they show how the shielding and
the magnetizability along the field change with the field.

What is computed
----------------

With the particle current :math:`\mathbf{j}` of GIMIC (minus the charge
current), in atomic units:

.. math::

   \mathbf{B}_\mathrm{ind}(\mathbf{R}_K) = -\alpha^2 \int
   \frac{(\mathbf{r} - \mathbf{R}_K) \times \mathbf{j}(\mathbf{r})}
        {|\mathbf{r} - \mathbf{R}_K|^3}\, d^3r ,
   \qquad
   \mathbf{m} = -\frac{1}{2} \int \mathbf{r} \times \mathbf{j}(\mathbf{r})\, d^3r .

The first is the law of Biot and Savart, the second the magnetic moment
about the origin of the coordinates. Both are expectation values of the
state in the field :math:`\mathbf{B}`; nothing is expanded in the field.
They are vectors and need not be parallel to the field. GIMIC prints the
vectors and their components along the field, divided by the field strength:

.. math::

   \sigma_\parallel(B) = -\frac{\mathbf{B}_\mathrm{ind}(\mathbf{R}_K) \cdot
   \mathbf{B}}{B^2}, \qquad
   \xi_\parallel(B) = \frac{\mathbf{m} \cdot \mathbf{B}}{B^2} .

For a closed shell these become, as the field goes to zero, the shielding
:math:`\hat{\mathbf{b}} \cdot \boldsymbol{\sigma}_K \cdot \hat{\mathbf{b}}`
and the magnetizability :math:`\hat{\mathbf{b}} \cdot \boldsymbol{\xi} \cdot
\hat{\mathbf{b}}` of linear response for the direction
:math:`\hat{\mathbf{b}}` of the field. At a finite field they are secants,
not derivatives: the field that the nucleus feels is exactly
:math:`\mathbf{B} + \mathbf{B}_\mathrm{ind}`, so :math:`\sigma_\parallel(B)`
is what a resonance frequency in that field measures, while the derivative
:math:`-d B_\mathrm{ind}/dB` has three times the correction of order
:math:`B^2`. For a closed shell away from level crossings both are even in
the field,

.. math::

   \sigma_\parallel(B) = \sigma_\parallel(0) + c\, B^2 + \ldots

and :math:`c` is the field dependence of the shielding that N. F. Ramsey,
*Phys. Rev. A* **1**, 1320 (1970), pointed out and called :math:`\tau`
(see also J. Vaara, P. Manninen and J. Lounila, *Chem. Phys. Lett.* **372**,
750 (2003), doi:10.1016/S0009-2614(03)00502-5, for closed-shell atoms, and
J. Boyd, G. I. Pagola, M. C. Caputo, M. B. Ferraro and P. Lazzeretti,
*J. Chem. Theory Comput.* (2009), doi:10.1021/ct900034d). Vaara et al.
define the shielding at a finite field in the same way, as a secant, and
tabulate the derivatives of the energy :math:`\sigma^{(2)} = 3!\, c` and
:math:`\sigma^{(4)} = 5!\, d` for :math:`\sigma(B) = \sigma(0) + c B^2 +
d B^4`; one atomic unit of the field is :math:`2.35052 \cdot 10^5` T. In
the same way
:math:`\xi_\parallel(B) = \xi_\parallel(0) + \eta B^2/6 + \ldots` with the
hypermagnetizability :math:`\eta` of the energy expansion
:math:`E = E_0 - \xi B^2/2 - \eta B^4/24`.

Orbital and spin part
---------------------

When the file has the spin matrices, the orbital current and the spin
current :math:`\frac{1}{2} \nabla \times \mathbf{s}` are integrated
separately, and the sum is printed as the total.

The field of the spin current at a nucleus is the hyperfine field of the
spin density: the dipolar field plus the contact term
:math:`-\frac{4\pi}{3}\alpha^2 \mathbf{s}(\mathbf{R}_K)`, which the integral
contains (near the nucleus its integrand is the radial derivative of the
spin density, which the grid integrates without difficulty). The moment of
the spin current is :math:`-\frac{1}{2} \int \mathbf{s}\, d^3r`, one Bohr
magneton for each unpaired electron with its spin against the field.

The spin part is that of the state in the file, a single determinant at zero
temperature. It is not proportional to the field, so for it "ppm" and
"divided by \|B\|" are numbers that grow without limit as the field
decreases: read its field in tesla and its moment in Bohr magnetons. The
shielding of a paramagnetic molecule in an NMR experiment is a thermal
average over the spin states; that is :doc:`hyperfine` with a
linear-response density, not this.

Input
-----

In the directory with ``MOL`` and ``XDENS_FF``::

    $ gimic-prepare --mode shielding                  # asks for the nuclei
    $ gimic-prepare --mode shielding --nuclei 1 2 --threads 8 --yes

``gimic-prepare`` takes this route by itself when ``XDENS_FF`` is the only
density file there, or with ``--finite-field``. The options ``--nuclei``,
``--no-shielding``, ``--no-magnetizability``, ``--no-vtu``, ``--vtu-format``,
``--angular``, ``--radial-precision``, ``--grid-from``, ``--suffix``,
``--slurm`` and ``--rerun`` work as for a linear-response density. The field
is that of the file. The input that it writes::

    calc=cdens
    basis="../MOL"
    xdensff="../XDENS_FF"

    Grid(file) {
        file=gridfile.grd
    }

    Essential {
        prop=on
    }

    Properties {
        shielding=on          # the field at the nuclei
        magnetizability=on    # the magnetic moment
        nuclei=[1, 2]         # default: all
    }

``xdensff_current`` chooses the current of ``jvec.vtu`` only; the properties
are always printed for the orbital part, the spin part and the total.
``anapole``, ``rotational_g``, ``spin_rotation``, ``hyperfine`` and
``gtensor`` are refused: they are derivatives with respect to the field or
need the response to three field directions.

Output
------

For every nucleus the vector :math:`\mathbf{B}_\mathrm{ind}/|B|` in ppm with
its component along the field, the shielding along the field, and the
induced field in tesla. Then the magnetic moment in atomic units
(:math:`e\hbar/m_e`, two Bohr magnetons), in Bohr magnetons and in J/T, and
its component along the field divided by \|B\| in atomic units and in
J/T\ :sup:`2`. The same numbers with all digits are in
``ff_properties.json``, and ``gimic-prepare`` writes its table to
``shieldings.txt``.

``sigma_<N>.vtu`` holds ``sigma_par``, the integrand of
:math:`\sigma_\parallel` at nucleus *N* in ppm per bohr\ :sup:`3`, and
``intchi.vtu`` holds ``intchi_par``, the integrand of
:math:`\xi_\parallel`; with spin matrices also their orbital and spin parts
(``_orbital``, ``_spin``).

The last lines give the integral of the current itself, divided by \|B\|.
It vanishes for a current without sources that stays inside the molecule.
The current of a finite basis set is not quite free of sources, also with
London orbitals, and the moment then depends on the origin: about the point
:math:`\mathbf{a}` it is larger by :math:`\frac{1}{2} \mathbf{a} \times \int
\mathbf{j}\, d^3r`. For water in def2-SVP (London orbitals, 0.06 au) the
integral is 0.06 au, so that :math:`\xi_\parallel = -2.75` au changes by up
to 0.03 au for each bohr that the origin moves. The field at the nuclei has
no such freedom. Treat the size of this integral as a measure of the basis
set error of the moment; molecules with a centre of inversion have none.

A series of field strengths
---------------------------

One ``XDENS_FF`` file is one field. For a series, make one directory per
field strength, all with the field along the same direction, and collect
the results::

    $ for b in 0.01 0.02 0.05 0.10; do
          xdensff.py molecule.xyz B$b --basis aug-cc-pvtz --field 0 0 $b
          (cd B$b && gimic-prepare --mode shielding --yes --no-vtu)
      done
    $ finite-field-table.py B0.01 B0.02 B0.05 B0.10 --csv series.csv

``finite-field-table.py`` prints the shieldings along the field and the
moment divided by the field against the field strength and, with three or
more fields, fits :math:`a + c B^2` to each (``--fit 4`` adds a term
:math:`d B^4`): :math:`a` is the value at zero field, which a
linear-response calculation gives directly, and :math:`c` the first
correction. For neon (Hartree–Fock, aug-cc-pVTZ; the nucleus is the gauge
origin, which is the same as London orbitals for an atom):

.. code-block:: text

          B / a.u.      B / T   sigma Ne1 / ppm   m/B / a.u.
              0.01     2350.5         552.07367   -1.5674485
              0.02     4701.0         552.07555   -1.5673499
              0.05    11752.6         552.08868   -1.5666621
              0.10    23505.2         552.13530   -1.5642356
              0.20    47010.4         552.31791   -1.5549624

    a + c B^2 + d B^4:   sigma  552.07305 + 6.261 B^2 - 3.47 B^4
                         m/B     -1.56748 + 0.328 B^2 - 0.39 B^4

The coefficient 0.328 corresponds to :math:`\eta = 1.97` au, which is also
what the energies of the five calculations give. The fit means something
only while the state stays the same: at a level crossing or a change of the
spin state the curves break. The small fields need a tightly converged
calculation, because the current is divided by the field
(``doc/finite-field-density-format.md``). With the laboratory fields of NMR
(below :math:`10^{-4}` au) the correction is far below the precision of any
calculation: the series is for strong fields.

Limits
------

* The field at the nucleus and the moment are those of the electrons of the
  state in the file, non-relativistic, with a point nucleus.
* London orbitals are needed for results that do not depend on a gauge
  origin. A file for a common gauge origin is refused unless
  ``Advanced.allow_common_origin=on`` (``gimic-prepare
  --allow-common-origin``), which is for tests.
* With London orbitals the moment from the current is the expectation value
  of the moment operator. It is not exactly minus the derivative of the
  energy with respect to the field, because the basis functions depend on
  the field; the two agree in a complete basis set.
* No atomic contributions and no positive and negative parts are printed,
  and the offload to a GPU is not used.
* With spin matrices the current is evaluated twice on the grid.

Validation
----------

``test/finite-field-properties`` and
``tools/pyscf2gimic/check_ff_properties.py``, with numbers that do not come
from a current density on a grid:

* Weak field: for water at 0.001 au, :math:`-\mathbf{B}_\mathrm{ind}/|B|`
  agrees with the shielding tensors of coupled linear response contracted
  with the field direction to :math:`1.5 \cdot 10^{-4}` ppm, and the
  difference grows with the square of the field (ratio 4.1 between 0.010
  and 0.005 au).
* For a common gauge origin the basis set does not depend on the field or on
  a nuclear moment, so the Hellmann–Feynman theorem holds. Water and the
  water cation in a field of 0.06 au at an angle to all axes (6-31G*, gauge
  origin off the atoms): the moment about the gauge origin equals minus the
  derivative of the self-consistent energy with respect to the field to
  :math:`10^{-8}` au, with and without spin; the orbital and the spin part
  of the field at the nuclei equal the expectation values from the analytic
  integrals of PySCF to :math:`10^{-8}` (relative) at oxygen and
  :math:`10^{-5}` at hydrogen, where the grid of GIMIC limits the precision.
  The spin part at oxygen in the cation is a field of 17 T.
* London orbitals: the orbital and the spin part add up to the total, the
  spin moment of a doublet is one Bohr magneton, and nothing changes with
  the gauge origin in the header of the file.
* Neon against the literature. Vaara et al. (reference above) give for
  Hartree–Fock in a large uncontracted basis set :math:`\sigma(0) =
  552.256` ppm, :math:`\sigma^{(2)} = 0.6659 \cdot 10^{-9}\
  \mathrm{ppm/T^2}` and :math:`\sigma^{(4)} = -0.14 \cdot 10^{-18}\
  \mathrm{ppm/T^4}`, which is :math:`c = 6.13` and :math:`d = -3.6` ppm
  for fields in atomic units. The fit to five fields from 0.01 to 0.2 au
  gives, for aug-cc-pVTZ and for the uncontracted aug-cc-pVTZ, aug-cc-pVQZ
  and aug-cc-pV5Z sets, :math:`\sigma(0) = 552.073`, 552.108, 552.232 and
  552.272 ppm, :math:`\sigma^{(2)} = 0.680`, 0.687, 0.675 and 0.670 and
  :math:`\sigma^{(4)} = -0.137`, -0.134, -0.130 and -0.130 in the same
  units: within 0.6 % of the published :math:`\sigma^{(2)}` in the
  largest set.
* Density functionals: with PBE and B3LYP (water, 6-31G*, common gauge
  origin, 0.06 au) the moment equals minus the derivative of the energy to
  :math:`10^{-8}` au and the field at the nuclei the expectation values as
  for Hartree–Fock (``check_ff_properties.py --xc pbe``).
* London orbitals against the energy (``pyscf.london``, Hartree–Fock, field
  along (0.03, -0.02, 0.05), minus the derivative of the energy from a
  four-point difference): the difference of the moment along the field
  falls with the basis set, as does the integral of the current. Water at
  0.06 au: moment -0.16524 au and difference 0.00191 au in def2-SVP (1.1 %),
  0.00018 au in def2-TZVPP (0.1 %), 0.00006 au in uncontracted aug-cc-pVTZ
  (0.03 %); the integral of the current is 0.0038, 0.0010 and 0.00005 au.
  The difference is proportional to the field (0.02 to 0.06 au). In the
  water cation it is 0.00071, 0.00007 and -0.00003 au at 0.06 au and lies in
  the orbital part.
* The same with density functionals (PBE, PBE0 and the current-dependent
  cTPSS of ``pyscf.london``; fields of 0.02 to 0.06 au): the difference
  between the moment and minus the derivative of the energy is, in per cent
  of the orbital part, for Hartree–Fock / PBE / PBE0 / cTPSS 1.14 / 0.70 /
  0.84 / 0.73 in def2-SVP, 0.10 / 0.13 / 0.04 / 0.08 in def2-TZVPP and 0.03
  / 0.04 / 0.04 / 0.04 in uncontracted aug-cc-pVTZ for water, and 2.9 / 3.8
  / 3.8 / 2.8, 0.29 / 0.32 / 0.36 / 0.23 and 0.16 / 0.11 / 0.06 / 0.04 for
  the water cation, where the orbital part is only -0.03 au beside the spin
  part of 0.5 au. The integral of the current falls in the same way for all
  four methods (cTPSS, water, 0.06 au: 0.0044, 0.0013 and 0.00008 au), so
  the current-dependent term of the functional brings no error of its own.
* With London orbitals the field at the nuclei has no independent reference
  number: it rests on the check for a common gauge origin above, where the
  same integration is used.
