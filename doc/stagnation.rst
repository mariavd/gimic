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

Current strengths
-----------------

The current that circulates around a stagnation line is the flux of the
current density through a surface that ends on the line. Such a surface is
an integration plane whose edge follows the vortex, also where the line is
tilted or curved. The flux is computed for every true stagnation line that
is closed or that runs through the whole region:

* *Closed line.* The surface spanned by the line (a fan from its centroid).
  The flux is the current that threads the loop; the normal is chosen so
  that the net flux is positive, and is printed.
* *Open line.* The surface swept by moving the line normal to the field,
  away from the centre of the region (or along ``direction``), until the
  density has died off. The sign is that of the integration planes of
  GIMIC: positive for a diatropic current around the line. For the line on
  the sixfold axis of benzene this is the ring-current strength, 11.8 nA/T
  with the test density, as from an integration plane that starts at the
  ring centre. The surface on the opposite side of the line is integrated
  as well. Both carry the same current if the current is conserved, and
  their difference is printed as the leak.

The positive and negative parts are given beside the net flux. A line that
passes through a nucleus, as the vortex line of an atom does, has the
current around that atom in its strength.

A flux needs a closed circuit of the graph: a loop, or an open line closed
at infinity. The weight of a single edge between two branch points is a line
integral of the induced magnetic field and is not available from the
current density alone.

The leak measures the basis set. For LiH with the field perpendicular to
the bond (B3LYP), the flux through the closed line at Li is 5.3 nA/T in
aug-cc-pVTZ and 4.7 nA/T in uncontracted aug-cc-pVQZ, where the leak falls
from 1.0 to 0.03 nA/T; the line at H gives 4.0 nA/T in both. The line
integrals of the induced field give 4.6 and 3.8 nA/T [Berger2022]_.

Strengths of single edges
-------------------------

The flux of the current density gives the strength of a whole vortex: one
number for a closed line. The parts of the line, the edges of the stagnation
graph, get their shares from the Ampère-Maxwell law: the flux through a
surface equals the integral of the induced magnetic field around its rim,
divided by :math:`\mu_0`, so the integral along one part of the rim is the
share of that part [Berger2022]_. GIMIC does not compute the induced field at
a point. Turbomole's ``mpshift`` does, as the shielding tensor at points
without a nucleus, and ``stagnation-edges.py`` carries the points of the
lines there and the tensors back::

    gimic gimic.inp                                    # calc=stagnation
    stagnation-edges.py points --control control       # $nics block into control
    mpshift > mpshift.out
    stagnation-edges.py integrate                      # stagnation_edges.txt

``points`` takes the true stagnation lines (``--all``: every traced line,
``--lines 3 7``: chosen ones). GIMIC and Turbomole must use the same
coordinates. ``integrate`` finds the points of the lines in ``nics_dft``
(``nics_rhf``, ...), reads the tensors from ``nicstensor_dft`` and writes one
row per edge. An edge is a stretch of a line with one type; the short
stretches where a line runs across the field and has no type are shared
between their neighbours. The weight of an edge is minus the integral of the
induced field along it, in the sense of the external field, over
:math:`\mu_0`: positive where the induced field opposes the external one
along the line, as on the axis of a diatropic vortex. One ppm of the
external field over one bohr is 0.042111 nA/T.

For a closed line the row ``loop`` is the integral once around, to compare
with the strength from the flux. The two agree only as far as the current
density is divergence-free: the induced field sees the divergence-free part
alone. An edge of a line that leaves the region is cut there and marked
``cut``; its weight lacks the part outside.

.. [Berger2022] R. J. F. Berger and M. Dimitrova, Phys. Chem. Chem. Phys.
   2022, 24, 23089, doi:10.1039/d2cp02262a.

Separatrix surfaces
-------------------

With ``separatrices=on`` the surfaces that divide the current into its
domains are drawn for the true stagnation graph. Across a true stagnation
line the current density vanishes linearly, and where the line is a saddle
the Jacobian in the plane normal to the line has one positive and one
negative eigenvalue. Streamlines leave the line along the eigenvector of the
first and reach it along that of the second; the two families of
streamlines are the separatrix surfaces of the line. Lines of the
pseudo-stagnation graph, along which the current flows, have none.

The streamlines start 0.002 bohr off the line, every 0.15 bohr along it, on
both sides, and are followed with the current (those that leave) or against
it (those that reach the line) for ``separatrix_length`` or to the edge of
the region, with steps that grow from 0.001 to 0.05 bohr. A point counts as
a saddle when the determinant of the Jacobian in the plane normal to the
line is below -0.01 times its squared norm. Where neighbouring streamlines move more than 0.3 bohr apart a
new one is started between them, until a saddle part has six times the
streamlines it began with; beyond 0.6 bohr the surface is left open.
Neighbouring streamlines are joined into triangles, written to
``separatrix.vtp``.

The surfaces are meant for looking at. A separatrix that reaches a vortex
winds around its line without end and is stretched as it does, so the
surfaces are cut off at the given length and can be ragged at their far
edge. ``stagnation.txt`` gives the mean component of the current normal to
the triangles over its length, which would be zero for an exact stream
surface: 0.08 for benzene with the test density, an angle of five degrees,
and above 0.1 on a fifth of the triangles. The surfaces of the saddle-type
isolated stagnation points are not drawn. For benzene the surfaces add 12 s
to a run of 6 s on four cores, and 24 MB of output.

Pictures of the graph
---------------------

Four outputs are meant for ParaView.

*Thickness from strength.* ``stagnation.vtp`` carries the current strength
of each line as ``strength`` and its magnitude as ``strength_magnitude``
(zero on lines without one). A Tube filter with *Vary Radius: By Scalar* on
``strength_magnitude`` draws the lines as thick as the current they carry.

*Stagnation points as arrows.* ``stagnation_points.vtp`` carries a vector
``axis`` for each isolated stagnation point: the eigenvector of the Jacobian
that stands alone, that is the real one beside a complex pair, or the one
whose eigenvalue has the other sign than the remaining two. The current
leaves the point along it where ``flow_along_axis`` is 1 and arrives along
it where it is -1; ``focus`` is 1 where the other two eigenvalues are a
complex pair and the current spirals in the plane across the axis. A Glyph
filter oriented by ``axis`` draws them.

*Streamlines around the vortex lines.* With ``streamlines=on`` six
streamlines start on a ring of the radius ``streamline_radius`` around each
line, every ``streamline_spacing`` along its diatropic and paratropic parts,
and are followed with the current until they close, leave the region or
reach ``streamline_length``. ``streamlines.vtp`` gives them the ``line``
they belong to and its ``kind`` there, so that they take the colour of
their vortex.

*Domains.* With ``domains=on`` the streamline through every point of a grid
(``domain_spacing``, along x, y and z) is followed until it returns to the
point, or for ``domain_length``. A closed streamline has a sense of
circulation about the field, written as ``tropicity`` (1 diatropic, -1
paratropic), and ``vortex`` is the number of the true stagnation line that
passes through the loop; if several do, the one with the largest current
strength. Both are 0 where the streamline does not close or no such line
passes through it; only closed lines and lines through the whole region
count. ``domains.vti`` is a regular grid for volume rendering, thresholds
and slices. This is the slow part: for benzene with the test density, 8869
points take 109 s on four cores, and 63 % of the streamlines close.

Running it
----------

The shortest way is ``gimic-prepare --mode stagnation`` (see
:doc:`scripts`), which writes the input below, runs it and prints the
current strengths. By hand, an input needs ``calc=stagnation``, the field
as ``magnet`` and, if the defaults do not fit, a ``Stagnation`` section.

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

``strengths``
    Compute the current strengths. Default: on.

``direction=[x, y, z]``
    Direction of the surfaces of the open lines; its part normal to the
    field is used. Default: away from the centre of the region, and
    :math:`\mathbf{e}_1` for a line through the centre.

``separatrices``
    Draw the separatrix surfaces of the true stagnation lines
    (``separatrix.vtp``). Default: off.

``separatrix_length``
    Length in bohr to which the streamlines of the separatrix surfaces are
    followed. Default: 4.

``streamlines``
    Write streamlines seeded around the vortex lines (``streamlines.vtp``).
    Default: off.

``streamline_radius``, ``streamline_spacing``, ``streamline_length``
    Distance of the seeds from the line (0.3 bohr), between the rings of
    seeds along the line (1 bohr), and the length to which the streamlines
    are followed (12 bohr).

``domains``
    Write the tropicity and the vortex of the points of a grid
    (``domains.vti``). Default: off.

``domain_spacing``, ``domain_length``
    Spacing of that grid (0.5 bohr) and the length within which a streamline
    has to close (40 bohr).

Output
------

``stagnation.txt``
    The frame, the index count of every seed plane, one row per line (number
    of points, length, how its two ends terminated, its extent along the
    field, the largest :math:`|J_\parallel|` on it, whether it is a true
    stagnation line, and how many of its points are of each type), the
    current strengths (net, positive and negative part, the normal of a loop
    or the direction of the surface of an open line, and for an open line
    the flux on the opposite side and the leak), and the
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

``mol-bohr.cml``
    The molecule in CML format with the coordinates in bohr, the unit of the
    two vtp files, for ParaView.

``streamlines.vtp``, ``domains.vti``
    With ``streamlines=on`` and ``domains=on``, see above.

``separatrix.vtp``
    With ``separatrices=on``: the separatrix surfaces as triangles, with the
    ``line`` they belong to, ``manifold`` (1 for the streamlines that leave
    the line, -1 for those that reach it) and the ``distance`` along the
    streamline from the line. ``stagnation.txt`` lists the saddle parts of
    the lines with their numbers of streamlines and triangles.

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
* The calculation runs in parallel with OpenMP (``OMP_NUM_THREADS``): the
  seeds of a plane are traced at the same time and merged in a fixed order,
  so that the result does not depend on the number of threads. Benzene at
  the B3LYP/aug-cc-pVTZ level with the current strengths takes 179 s on one
  core and 45 s on four. The last lines of the output give the wall time of
  the stages.

.. [Berger2022] R. J. F. Berger and M. Dimitrova, Phys. Chem. Chem. Phys. 24
   (2022) 23089-23095, doi:10.1039/d2cp02262a.

.. [Monaco2019] G. Monaco and R. Zanasi, Magnetically Induced Current Density
   Spatial Domains, J. Phys. Chem. A 123 (2019) 1558-1569,
   doi:10.1021/acs.jpca.8b10836.
