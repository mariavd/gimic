The stagnation graph
====================

The topology of a magnetically induced current density is carried by the
points where it vanishes: the stagnation graph. ``calc=stagnation`` traces it
in three dimensions. No grid is needed, only the direction of the field
(``magnet`` or ``magnet_axis``)::

    calc=stagnation
    basis="MOL"
    xdens="XDENS"
    magnet=[0.0, 0.0, 1.0]

    Stagnation {
    }

What is traced
--------------

Let **b** be the direction of the field. The lines that are traced are those
on which the current density has no component perpendicular to the field,

.. math::

   \mathbf{J} \cdot \mathbf{e}_1 = 0, \qquad \mathbf{J} \cdot \mathbf{e}_2 = 0,

with :math:`\mathbf{e}_1`, :math:`\mathbf{e}_2` and **b** an orthonormal
frame. On these lines the current is parallel to the field. They are the
centres of the vortices and the saddle points of the current pattern in every
plane normal to the field, followed from plane to plane, and are known as the
pseudo-stagnation graph [Monaco2019]_.

The stagnation graph proper, **J** = 0, is the part of these lines on which
the component along the field, :math:`J_\parallel = \mathbf{J}\cdot\mathbf{b}`,
vanishes too:

* whole lines where symmetry forces it. In a mirror plane that contains the
  field the current is normal to the plane, so a line in such a plane is a
  true stagnation line. The output marks these lines.
* isolated points elsewhere, where :math:`J_\parallel` changes sign along a
  line. They are searched on every line that is not a true stagnation line
  and listed with the rank and signature of the Jacobian of the current.

:math:`J_\parallel` is written out along every line, so that it can be seen
how far a line is from being a stagnation line.

How it is done
--------------

1. *Seeds.* In a set of planes normal to the field (``planes``) the
   perpendicular current is evaluated on a grid (``step``). A cell in which
   both of its components change sign starts a Newton search in the plane.
   The same is done in three planes that contain the field, at generic
   positions. They find the lines that run across the field, which a plane
   normal to the field may never cross (``across_field=off`` skips them).
2. *Tracing.* From each seed the line is followed in both directions: a step
   along the tangent, which is the cross product of the gradients of the two
   perpendicular components, and a Newton correction in the plane normal to
   the tangent. The Jacobian is taken by central differences of the analytic
   current. A line ends where it leaves the region, closes, or runs into a
   line that is already known.
3. *Types.* A point of a line is a vortex or a saddle point of the current in
   the plane normal to the field, from the sign of the determinant of the
   2×2 Jacobian there. A vortex is diatropic if its curl is along the field
   and paratropic otherwise. Where a line runs across the field (less than
   about 6° from the plane normal to it) that plane contains the line, and
   the type is given as undefined.
4. *Check.* In every seed plane the number of vortices minus the number of
   saddle points must equal the winding number of the perpendicular current
   on the boundary circle of the region. The zeros are counted from the
   crossings of the traced lines with the plane, so a mismatch means that
   lines are missing. The grid of a plane is refined (to a quarter of
   ``step``) until its own count closes.

Zeros in the far tail of the density, where the current is noise of the most
diffuse basis functions, are not traced (``rho_min``); their index is taken
out of the check.

Keywords
--------

``centre=[atoms]`` or ``centre_coord=[x, y, z]``
    Centre of the region: the centroid of the listed atoms, or a point
    (bohr). Default: the centroid of the atoms other than hydrogen.

``radius``
    The region is a cylinder along the field through the centre; its radius
    in bohr. Default: 3.5 bohr beyond the outermost atom.

``height``
    Half the height of the cylinder (bohr). Default: 6.

``planes=[z1, z2, ...]``
    Heights of the seed planes normal to the field, relative to the centre.
    Default: 0, ±0.75, ±1.5, ±2.5 and ±4 bohr.

``step``
    Step of the seed grids (bohr). Default: 0.1.

``rho_min``
    Zeros where the electron density is below this value are not traced.
    Default: 1e-4 electrons per bohr³.

``across_field``
    Seed also in planes that contain the field. Default: on.

Output
------

``stagnation.txt``
    The frame, the index count of every seed plane, one row per line (number
    of points, length, how its two ends terminated, its extent along the
    field, the largest :math:`|J_\parallel|` on it, whether it is a true
    stagnation line, and how many of its points are of each type), and the
    isolated stagnation points with the eigenvalues of the Jacobian.
    Positions are relative to the centre, along :math:`\mathbf{e}_1`,
    :math:`\mathbf{e}_2` and the field.

``stagnation.vtp``
    The lines for ParaView, with the point data ``kind`` (0 paratropic,
    1 diatropic, 2 saddle, 3 undefined), ``line``, ``true_stagnation_line``,
    ``J_along_B``, ``div_J``, ``tilt_deg`` (the angle between the line and
    the field) and ``electron_density``. Colour by ``kind`` with a
    categorical colour map, by convention red for paratropic, green for
    diatropic and blue for saddle lines; a Threshold on ``true_stagnation_line`` leaves
    the stagnation graph proper.

``stagnation_points.vtp``
    The isolated stagnation points with their ``rank`` and ``signature``.

Things to know
--------------

* A line that ends with "step failed" has reached a point where several
  lines meet, such as the point on the sixfold axis of benzene where the
  lines of the six mirror planes come together. The lines are still complete
  if the index count closes.
* A line is called a true stagnation line when :math:`|J_\parallel|` stays
  below 0.001 times the mean norm of the Jacobian along it. In a mirror plane
  :math:`J_\parallel` is zero only as far as the density has the symmetry: a
  density from a DFT calculation with a coarse quadrature grid gives
  :math:`10^{-5}` nA/T per bohr² instead of :math:`10^{-12}`.
* In a small basis set the current is not divergence free, and the type of a
  vortex (a centre, or a focus that the streamlines spiral into) is not
  reliable. ``div_J`` along the lines shows how large the error is.
* The current density of a London-orbital calculation and the CTOCD-DZ
  current used by other programs are different approximations to the same
  quantity. Compared at the same level (B3LYP/aug-cc-pVTZ; benzene,
  thiophene, N\ :sub:`2`, Li\ :sub:`2`), the two stagnation graphs have the
  same lines, at positions that differ by 0.1 to 0.15 bohr where they were
  measured.
* Only uniform fields: with ``nucleus`` the calculation stops.

.. [Monaco2019] G. Monaco and R. Zanasi, Magnetically Induced Current Density
   Spatial Domains, J. Phys. Chem. A 123 (2019) 1558-1569,
   doi:10.1021/acs.jpca.8b10836.
