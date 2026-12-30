The current density integrated along the field
==============================================

A cut through the current density rarely shows closed flow lines: current
leaves the plane upwards or downwards, and a line of the vector field in the
plane may end nowhere near its start. Integrated along the magnetic field, the
current density is easier to read. With **b** the unit vector of the field and
x, y the coordinates perpendicular to it, let

.. math::

   \mathbf{K}(x,y) = \int \mathbf{J}_\perp(x, y, h)\,\mathrm{d}h ,

where only the two components perpendicular to the field are kept. What leaves
one layer arrives in another, so **K** has no sources or sinks when **J** has
none and vanishes at both ends of the integration. It then has a stream
function :math:`\psi`,

.. math::

   K_x = \frac{\partial\psi}{\partial y}, \qquad
   K_y = -\frac{\partial\psi}{\partial x}, \qquad
   \psi \to 0 \text{ far from the molecule,}

whose contour lines are the flow lines of **K**. They are closed, and the
difference of :math:`\psi` between two lines is the current that flows between
them. With contours at equal steps the same current flows between any two
neighbouring lines, so that a current strength is read by counting lines.

The value of :math:`\psi` at a point is the net current through a half plane
that starts there and extends along the field and outwards, in any direction:
the number that ``calc=integral`` gives for that plane, with the same sign,
diatropic positive. :math:`\psi` has a maximum at the centre of a diatropic
vortex and a minimum at the centre of a paratropic one. The zeros of **K** are
the extrema and saddle points of :math:`\psi`; the one in a ring is its vortex
origin (see "The vortex origin" in :doc:`grids`).

.. image:: streamfunction-benzene.png
   :width: 60 %

Benzene, 1 nA/T between neighbouring lines (the density of
``test/benzene``). Twelve lines lie between the centre of the ring and the
outside, whichever way one goes, if a line that is crossed uphill counts +1
and one crossed downhill −1: this is the net ring-current strength of
12 nA/T. It is made up of 16 nA/T diatropic current outside and 4 nA/T
paratropic current inside the vortex centres next to the C–C bonds.

``gimic-prepare --mode streamfunction`` writes the input, runs GIMIC and draws
the picture (see :doc:`scripts`).

Input
-----

::

    calc=streamfunction
    basis="MOL"
    xdens="XDENS"
    magnet=[0.0, 0.0, 1.0]

    Streamfunction {
        spacing=0.2
    }

No ``Grid`` section is needed. The field is given as a vector (``magnet``) or
as a Cartesian axis (``magnet_axis=x``, ``y`` or ``z``), or comes from the
density file (``xdensff``). In the map the field points towards the reader.
All keywords of the section have defaults:

xaxis=1.0, 0.0, 0.0
    Direction of the horizontal axis of the map; its part perpendicular to the
    field is used. By default the Cartesian axis that is the most
    perpendicular to the field. The y axis follows from it and the field.

margin=6.0
    The map reaches this far beyond the outermost nuclei (bohr).

xrange=-10.0, 10.0 and yrange=-10.0, 10.0
    The range of the map instead, along its own axes (the coordinates of the
    molecule projected on them, bohr). If current flows across the border of
    the map, the zero of the stream function is arbitrary and only differences
    are currents; GIMIC warns.

spacing=0.2
    Distance of the points of the map (bohr).

height=8.0
    The integration along the field reaches this far beyond the outermost
    nuclei (bohr).

height_spacing=0.1
    Average distance of the points of the integration along the field (bohr).

The run time grows with 1/spacing\ :sup:`2` and 1/height_spacing. In benzene
the defaults are converged to 0.03 nA/T. Close to the nuclei, where the current
varies fast, GIMIC uses shorter steps by itself. For CH with all spins parallel
in a field of 1 B\ :sub:`0` the defaults give 1.652 nA/T (orbital) and
−17.974 nA/T (spin) from the carbon nucleus to the outside, and half planes give
1.651 and −17.967 nA/T. For heavy atoms compare two runs.

The relativistic currents were checked in the same way, against the mean of
four half planes that start at the nucleus. These small test densities are far
from divergence free, and the single half planes scatter accordingly:

=====================================  ==============  =================  ================
nA/T                                   :math:`\psi`    mean of 4 planes   their range
=====================================  ==============  =================  ================
HOF, O, four-component (RMB, London)   −2.10           −2.09              −1.10 to −2.93
HOF, O, two-component, orbital + spin  6.54            6.71               6.03 to 7.54
HOF, O, two-component, spin only       −0.0461         −0.0462            −0.0462 to −0.0463
NH\ :sub:`2`, N, four-component         −3061.7         −3061.4            −3058.0 to −3064.5
NH\ :sub:`2`, N, two-component          −3062.0         −3061.7            −3058.3 to −3065.0
=====================================  ==============  =================  ================

NH\ :sub:`2` has an open shell; almost all of its current is the paramagnetic
(Curie) part at 298.15 K. When you compare with ``calc=integral``, let the
reference centre (``towards_coord``) lie a little beyond the end of the half
plane: if the plane ends exactly there, the diatropic sense is undefined and the
sign is that of the grid normal.

The current can come from any density that GIMIC reads: ``XDENS`` (for open
shells the total, alpha, beta and spin-density currents each get a map),
``xdens4c``, ``xdens2c`` and ``xdensff``. The orbital and the spin current of
the last two are chosen with ``xdens2c_current`` and ``xdensff_current``, one
run each. The current of a nuclear moment (``nucleus``) is refused, and
periodic systems are not covered: the current has to vanish at both ends.

Output and errors
-----------------

The output lists the vortices of **K** with their positions and strengths, as
interpolated between the points of the map, and the stream function at the
nuclei, which is integrated up to the nucleus. The spin current has its
strongest vortices there, with a sharp peak of :math:`\psi`: take the value at
the nucleus. The map is written to ``streamfunction.txt`` and, for ParaView, to
``streamfunction.vts`` (see :doc:`output`). The vector **K** has the direction
of the vectors in ``jvec.vti``.

In a finite basis set the current density is not exactly divergence free, and
no function reproduces **K** exactly. :math:`\psi` is the least-squares
solution for the currents through all edges of the grid, so it averages over
the directions of the half planes. GIMIC prints the largest difference that
arises when :math:`\psi` is summed up along two different paths. This is an
upper estimate of the error: 0.4 nA/T for the benzene map, where
:math:`\psi` at the centre is 11.95 nA/T and ``calc=integral`` along the x axis
gives 11.81 nA/T. Features weaker than that are not significant.

GIMIC stops without a map if this difference is larger than half the range of
:math:`\psi`, or, with a common gauge origin, larger than a tenth of it. Such a
map would look like a good one and mean nothing. In the test densities with
London orbitals the difference is almost always below 45 % of the range, even
in minimal basis sets; with a common gauge origin it is 200 to 370 % for a
closed shell. Use London orbitals (GIAOs). For an open-shell ``XDENS`` only
the affected alpha, beta or spin-density map is left out if that of the total
current is sound. Above a tenth of the range GIMIC warns. The output also holds the current that is left at the
border of the map and at the ends of the integration along the field.

Plotting
--------

``streamfunction-plot.py`` draws the figure above (it needs numpy, scipy and
matplotlib)::

    streamfunction-plot.py --step 1 -o benzene.png
    streamfunction-plot.py orbital/streamfunction.txt spin/streamfunction.txt --titles orbital spin

Regions whose innermost flow line is diatropic are blue, paratropic ones red,
darker where **K** is stronger. The arrowheads show the direction of the charge
current, clockwise for a diatropic vortex. This is opposite to the vectors in
the files. The lines lie at odd multiples of half the step (0.5, 1.5, ...
nA/T), so that none lies at zero, where :math:`\psi` far from the molecule is
only noise. ``--step`` is chosen for about twelve lines if it is not given, but
never below the error above, which is written under the picture (in red if it is
more than a tenth of the range);
several files are drawn side by side with a common step and colour scale.
``--kmax`` fixes the colour scale for comparisons between figures.

In ParaView, apply the *Contour* filter to ``psi`` in ``streamfunction.vts``.
