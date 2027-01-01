.. role:: math(raw)
   :format: html latex


Grids
=====

There are three possible grid topologies in gimic: 'std (or base)' which is
3-dimensional (although the extend in one direction may be zero), 'bond' which
is 2-dimensional, and 'file' which is an arbitrary set of points read from a
file. 'std' grids are especially useful for visualisations of an entire current
vector field. 'bond' grid are used to integrate the current that flows through
the grid.

For an 'std' or 'bond' grid one can specify the spacing (type) of points in
each dimension. The choices are 'even' for an equidistant grid, 'gauss' for a
Gauss grid and 'lobatto' for a Gauss-Lobatto grid.  The recommended choices are
'even' for 'std' and 'gauss' for 'bond'.  When a quadrature grid is specified
the order of the quadrature must also be specified with the ’gauss\_order’
keyword. The number of grid points in each direction is specified either
explicitly using either of the array keywords ’grid\_points’ or ’spacing’. If
the chosen grid is not a simple even spaced grid, the actual number of grid
points will be adjusted upwards to fit the requirements of the chosen
quadrature.

The shape of the grid can also be modified by the ’radius’ key, which
specifies a cutoff radius. This can be useful for integration. Sometimes
it’s practical to be able to specify a grid relative to a well know
starting point. The ’rotation’ keyword specifies Euler angles for
rotation according to the x->y->z convention. Note that the magnetic
field is not rotated, unless it is specified with ’magnet\_axis=i,j or
k’.

GIMIC automatically outputs a number of .xyz files containing dummy
points to show how the grids defined actually are laid out in space.

Basic grids
-----------

The ’std’ grid is defined by giving an ’origin’ and two orthogonal basis
vectors ’ivec’ and ’jvec’ which define a plane. The third axis is
determined from :math:`\vec k=\vec i\times\vec j`. The array ’lengths’
specifies the grid dimensions in each direction.

grid(std)
~~~~~~~~~

::

  type=even
  origin=-8.0, -8.0, 0.0
      Origin of grid
  
  ivec=1.0, 0.0, 0.0
      Basis vector i
  
  jvec=0.0, 1.0, 0.0
      Basis vector j ( k = i x j )
  
  lengths=16.0, 16.0, 0.0
      Lenthts of (i,j,k)
  
  spacing=0.5, 0.5, 0.5
      Spacing of points on grid (i,j,k)
  
  grid\_points=50, 50, 0
      Number of gridpoints on grid (i,j,k)
  
  rotation=0.0, 0.0, 0.0
      Rotation of (i,j,k) -> (i’,j’,k’) in degrees. Given as Euler angles
      in the x->y->z convention.

Bond grids
----------

The ’bond’ type grids define a plane through a bond, or any other
defined vector. The plane is orthogonal to the vector defining the bond.
The bond can be specified either by giving two atom indices,
’bond=[1,2]’, or by specifying a pair of coordinates, ’coord1’ and
’coord2’. The position of the grid between two atoms is determined by
the ’distance’ key, which specifies the distance from atom 1 towards
atom 2. For analysing dia- and paramagnetic contributions, the positive
direction of the bond is taken to be from atom 1 towards atom 2. Since
one vector is not enough to uniquely defining the coordinate system
(rotations around the bond are arbitrary), a fixpoint is specified using
the ’fixpoint’ atom index, the ’fixcoord’ keyword or the reference centre
’towards’; without any of them and with an explicit ’magnet’ vector the
plane is set upright along the field (see ’towards’ below). This triple of
coordinates is also used to fix the direction of the magnetic field when
’magnet\_axis=X’ is used.

The shape and size of the bond grid is specified by the keywords 'width' and
'height'.  Each of the four components is relative to a point on the line
connecting the two reference atoms/coordinates.  Typically (but not
necessarily) the first component of both ranges is negative and the second
component is positive.

::

    width=[-1.5, 5.0]
    height=[-5.0, 5.0]

grid(bond):
~~~~~~~~~~~

type=gauss\|lobatto
    Use uneven distribution of grid points for quadrature

bond=1,2
    Atom indices for bond specification

fixpoint=5
    Atom index to use for fixing the magnetic field and grid orientation

coord1=0.0, 0.0, 3.14
    Coordinate of atom 1

coord2=0.0, 0.0, -3.14
    Coordinate of atom 2

fixcoord=0.0, 0.0, 0.0
    Fixation coordinate

distance=1.5
    Place grid ’distance’ between atoms 1 and atom 2

gauss\_order=9
    Order for Gauss quadrature

spacing=0.5, 0.5, 0.5
    Spacing of points on grid (i,j,k) (approximate)

grid\_points=50, 50, 0
    Number of grid points on grid (i,j,k) (approximate)

height=-4.0, 4.0
    Grid size relative to grid center

width=-1.0, 6.0
    Grid size relative to grid center

radius=3.0
    Create a round grid by cutting off at radius

rotation=0.0, 0.0, 0.0
    Rotation of (i,j,k) -> (i’,j’,k’) in degrees. Given as Euler angles
    in the x->y->z convention.

towards=1, 2, 3, 4, 5, 6
    Optional. Reference centre: the centroid of these atoms (typically the
    ring the integration starts from). Two effects: for bond grids it is the
    default fixed point, so that the integration starts on its side of the
    bond, and the sign of the integrated current is chosen such that a current
    flowing in the diatropic sense around it is positive, whatever the order
    of the bond atoms or the sign of the field. If the plane reaches past the
    reference centre, the side that counts is the ``out`` edge of a bond grid
    and the edge farther from the centre of other grids. It does not set where the
    plane starts or ends: that is ``width`` and ``height`` as always, and the
    first component of ``width`` may well reach past the reference centre (a
    profile that starts a little beyond the ring centre shows the origin of
    the vortex as the point where the net current changes sign). With
    ``fixpoint`` or ``fixcoord`` instead, the sign is the flux along the bond
    direction. With none of them (an explicit ``magnet`` vector is then
    required) the fixed point defaults to the bond midpoint displaced by one
    bohr along B x bond: the plane is upright along the field, the
    integration starts on the side of the bond that the order of the two
    atoms implies (swap them for the other side, the dry run shows it in
    ``grid.xyz``), and that point is also the reference centre for the sign.
    See `Current profiles`_.

towards_coord=0.0, 0.0, 0.0
    The reference centre as a point instead of atoms.

slice_thickness=0.02, 0.0
    Current profile: thickness of the slices along the width and along the
    height of the plane in bohr (0 = not sliced). The thickness is exact; the
    far end of the plane (``out``, ``up``) is extended to a whole number of
    slices if needed. See `Current profiles`_.

Current profiles
----------------

The current through a plane can be resolved into slices in one run. The
quadrature grid of GIMIC is a composite Gauss rule, i.e. a sequence of blocks
of ``gauss_order`` points each, so with ``slice_thickness`` the number of grid points
along a sliced axis is set to one block per slice (``spacing`` and
``grid_points`` are ignored for that axis) and the current through each
slice is the sum over its block of the column integrals, with no extra cost.
The slices have exactly the requested thickness: when the length of the axis
is not a multiple of it, the far end of the plane (``out`` for the width,
``up`` for the height) is extended to the next whole slice. This is a
warning in the output (also of a dry run), and the interactive scripts say
so as soon as the slice thickness is chosen, because it moves the edge of the
plane: when a plane is meant to end exactly at a symmetry plane, e.g. half
of a fullerene to be doubled, choose ``out``/``up`` or the thickness such
that the length is a whole number of slices.
A profile with 500 slices of 0.02 bohr is therefore one calculation over the
whole plane instead of 500 calculations, and it is parallel with OpenMP over
the columns of the grid (set ``OMP_NUM_THREADS``; the ``gimic`` launcher
keeps BLAS single-threaded).

::

    magnet=[0.0, 0.0, -1.0]
    Grid(bond) {
        type=gauss
        bond=[1,2]
        towards=[1,2,3,4,5,6]     # the ring: fixed point and sign convention
        distance=1.3147
        gauss_order=9
        spacing=[0.025, 0.0, 0.0] # along the height; the width is set by the slices
        height=[-8.0, 8.0]
        width=[-2.6, 8.0]         # from the ring centre to 8 bohr outside
        slice_thickness=[0.02, 0.0]        # 530 slices along the width
    }

The sliced axis must use ``type=gauss`` or ``lobatto``. ``slice_thickness=[0.0, d]``
gives a vertical profile, ``slice_thickness=[dw, dh]`` a map of rectangles. Files
written: ``current_profile.dat`` (one line per slice, from the start of the
integration: distance, net, positive and negative current in nA/T; the format
of the current-profile scripts), ``vertical_profile.dat`` (the same for the
slices along the height), ``profile.dat`` (the same with the geometry,
the slice centres in space and the current per unit length at every Gauss
node), ``profile_points.dat`` (the maxima and minima of the net, diatropic and
paratropic current per bohr along the profile, the zero crossings of the net
current and the current integrated between them, also printed to the output),
and ``squares_profile.dat`` when both axes are sliced (a matrix, rows along the
height and columns along the width, followed by a list with coordinates). For open-shell calculations the files carry the suffixes
``_alpha``, ``_beta`` and ``_spindens``.

Sign convention. The integral is the flux of the current density through the
plane along its normal, which for a bond grid is the direction from atom 1 to
atom 2: with an explicit ``magnet`` vector the sign therefore flips with the
order of the two atoms, and the fixed point only decides on which side of the
bond the integration starts. With ``towards`` the normal is oriented such that
a current circulating around the reference centre in the diatropic sense is
positive, evaluated at the end of the profile (the "out" edge of a bond grid,
the edge far from the origin of a base grid); on the far side of the centre
the same circulation crosses the plane the other way and appears negative,
as it should. With ``magnet_axis=X`` the field follows the plane and the sign
is independent of the atom order already.

A profile over a plane in an arbitrary position is a base grid: ``origin`` is
one corner, ``ivec`` the edge along the field, ``jvec`` the edge along the
profile, ``lengths`` the two edge lengths, ``type=gauss`` and
``slice_thickness=[d, 0.0]``; the profile then runs from the origin along ``jvec``.


The vortex origin
-----------------

Where an integration plane starts matters. A plane that collects a ring
current runs from a point inside the ring through a bond to "infinity", and
its inner edge is a straight line along the field. Let **K** be the current
density integrated along the field, a two-dimensional vector field in the
plane perpendicular to the field. Moving the inner edge of the plane by
d\ **P** changes the current through the plane by (**b** x d\ **P**) . **K**,
with **b** the direction of the field, so the current strength is stationary
where **K** = 0. That point is the centre of the vortex of **K** inside the
ring, the *vortex origin*: a plane that starts there collects the whole ring
current, and the strength changes only to second order when the start is a
little off, by about \|curl **K**\| d\ :sup:`2`/4 for a distance d (0.03 nA/T
for 0.1 bohr and 0.3 nA/T for 0.3 bohr in thiophene).

In a ring with a centre of symmetry the vortex origin is the ring centre. In
other rings it is not the centroid of the ring atoms, and, more importantly, a
plane perpendicular to a bond does not pass through the middle of the ring
unless the bond is symmetric with respect to it. The plane perpendicular to a
C–S bond of thiophene misses the vortex origin by 0.3 bohr, whatever its
``width``, and gives a strength that is about 0.3 nA/T too large.

``calc=vortex`` searches for the zero of **K** with Newton's method::

    calc=vortex
    basis="MOL"
    xdens="XDENS"
    magnet=[0.0, 0.0, 1.0]

    Vortex {
        start=[1, 2, 3, 4, 5]   # the search starts at the centroid of these atoms
        height=[-8.0, 8.0]      # integration along the field, relative to the start
        radius=2.0              # the search stays within this distance of the start
    }

start=1, 2, 3, 4, 5
    Atoms whose centroid is the starting point of the search (the ring).

start_coord=0.0, 0.0, 0.0
    The starting point as coordinates instead.

height=-8.0, 8.0
    Range of the integration along the field, relative to the starting point,
    in bohr.

radius=2.0
    The search does not leave this distance from the starting point (bohr).

spacing=0.05
    Average distance of the quadrature points along the field (bohr).

No ``Grid`` section is needed, and the field must be given as a vector
(``magnet``) or as a Cartesian axis (``magnet_axis=x``, ``y`` or ``z``). The
result is printed and written to ``vortex_origin.dat``: the origin, its
distance from the starting point, the type of the zero from the Jacobian of
**K** (a vortex; a saddle point, which separates two vortices and is no place
to start a plane; or a node, which a divergence-free current cannot have and
which therefore signals a poor basis set), the sense of the vortex
(``paratropic`` or ``diatropic``; at the centre of the benzene ring it is
paratropic), the size of **K** at the starting point
and at the origin, and the curl and the divergence of **K** at the origin. If
the search from the starting point does not end at a vortex, **K** is scanned
within the search radius and the search is repeated from the minima of the
scan, nearest first; the output says so, and the vortex found should then be
checked against a plot of the current density. For open-shell molecules the
total current is searched. A run takes seconds.

Three things to keep in mind:

* The zero of **K** is not the stagnation line of the current density itself.
  That line is a curve in space which in general is neither straight nor
  parallel to the field (in thiophene it leans by 0.2 bohr within 2 bohr above
  the ring and ends there, where it meets a saddle line), whereas the edge of
  an integration plane is straight. The zero of **K** is the best position of
  that straight edge. When the stagnation line is strongly tilted, a single
  plane is a poor tool, and the stagnation graph has to be analysed.
* The plane has to be turned, not only moved: a bond grid is perpendicular to
  its bond. To start it at the vortex origin **O** and let it cross the bond
  at its midpoint **M**, give the plane by two points instead of two atoms:
  with **w** the unit vector from **O** to **M** and **t** = **b** x **w**,
  ``coord1`` = **M** - **t**, ``coord2`` = **M** + **t**, ``distance=1.0``,
  ``towards_coord`` = **O** and ``width=[-|OM|, out]``. ``gimic-prepare
  --origin vortex`` does the search and writes this input.
* With a finite basis set the current is not exactly conserved. The
  strengths through the different bonds of a ring then differ even when all
  planes start at the vortex origin (by 0.7, 0.3 and 0.06 nA/T for thiophene
  in double-, triple- and quadruple-zeta basis sets), and the strength of a
  single plane is stationary at a point slightly different from the zero of
  **K**. No placement removes this; the spread between the bonds is a measure
  of the basis-set error.
