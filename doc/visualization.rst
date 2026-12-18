
Vector plots
------------

The information needed for vector plots is in the
file "jvec.{vti,vtu}" and can be visualised using
ParaView (https://www.paraview.org/).

For the visualisation of the current vector field we use two different file
formats.  'vti'/ImageData for grids that consist of orthogonal basis vectors in
two or three dimensions and evenly spaced grid points, and
'vtu'/UnstructuredGrid for arbitrary sets of points.  vti/vtu files consist of
nodes (grid points) and cells.  In vti files the node positions are defined by
a range and spacing in each dimension and the (cuboid) cells are defined
implicitly.  In vtu files, the grid point coordinates are given explicitly and
each cell is defined by a cell type (10 for tetrahedral) and the indices of the
defining nodes.   For each node we write down a vector (the induced current)
while the cells are not assigned a value for typical visualisations (ie, the
value can be set to 0.0).  However, cells need to be defined---paraview
interpolates the values given at grid points within each cell.

In case of vti files, all required information is given by the grid and no
further input is required.

The vti files are written in binary, so that large grids load quickly. If the
values at the grid points are needed as text, convert the file with
``vti2csv jvec.vti``, or set ``vti_format=ascii`` in the Advanced section of
the input (see :doc:`input` and :doc:`output`). In a binary ``jvec.vti`` each
cell also carries the norm of the current averaged over its corners, as the
cell array ``norm``.

.. note::

   A vti file stores only the first grid point and one spacing along each of
   x, y and z, so it can only describe a grid whose basis vectors point along
   the Cartesian axes: ``ivec`` along x, ``jvec`` along y, and the third
   vector along z. Two kinds of grid do not fit this:

   * A rotated grid, that is one whose basis vectors do not point along x, y
     and z in this order, for example ``ivec=[1.0, 1.0, 0.0]``, a grid with
     ``ivec`` along y, or most bond grids. The values in the file are correct
     and in the order of the grid points, but ParaView and ``vti2csv`` place
     them at the wrong positions. Use a grid along the Cartesian axes for
     plots, or take the positions from the grid definition.
   * A grid along the axes that runs towards smaller values, for example
     ``origin=[8.0, -8.0, 0.0]`` with ``ivec=[-1.0, 0.0, 0.0]``. The binary
     files describe such a grid correctly, with a negative spacing. The text
     files written with ``vti_format=ascii`` give the whole length of the grid
     as the spacing in that direction, which stretches the plot; use the
     binary files for these grids.

In case of vtu files GIMIC needs a tetrahedral mesh of the grid points, the
file 'grid.1.ele'.  For the numgrid grids of the shielding densities,
``gimic-prepare --mode shielding`` makes the grid and the mesh itself (with
SciPy) and no other program is needed; see the section on shielding densities
in :doc:`scripts`.  For a grid of your own the mesh comes from an external
program.  One choice for such a program is TetGen
(http://wias-berlin.de/software/index.jsp?id=TetGen&lang=1).  The workflow is:

1. obtain a grid of your choice.  The file format should be: no header entries,
each line contains xyz of a grid point.  That is, the number of lines equals
the number of grid points.  A grid can for example be obtained from the numgrid
library (but those grids will typically be more expensive than necessary for
visualisation purposes), or by writing a short script to generate a custom grid
for a class of molecules.  A universally useful grid can be generated with the
provided script 'unstructured_grid_gen.py'.

2. run 'grd2node.sh <grid file>' to obtain 'grid.node' which can be read by
tetgen.

3. run 'tetgen grid.node' to obtain 'grid.1.ele'. This file contains one
quadruple of indices for each tetrahedral cell.

4. run your gimic job to obtain 'jvec.vtu'.  The generated 'grid.1.ele' is read
automatically.  The file is binary by default; ``vtu_format=ascii`` in the
Advanced section gives a text file.

(What we cannot do yet: it might for some systems be useful to visualise
properties not in a volume but on a surface, as for example the surface of a
fullerene.  This can also be done using vtu-files, but one needs to write a new
output routine.  For that it will be required to find the cell type of a
triangle, and find the 'tetgen' command for 2D Delaunay triangulations. ETA:
one day.)

Check also the section on the interpretation of GIMIC
results and the Youtube examples.

Streamlines
-----------

Follow the instructions under ``/examples/benzene/ParaView-README``

File needed: "jvec.vti"
ParaView also needs the molecule in a format it can read, with the
coordinates in bohr like those of jvec.vti. ``gimic-prepare --mode 3d``
(see the section on the scripts) writes it as ``mol-bohr.cml`` next to
``jvec.vti``. For a calculation set up by hand, export mol.xyz to mol.cml
with for example Avogadro (https://avogadro.cc/) and convert the
coordinates in mol.cml to bohr.

Note that animations are also possible using ParaView.

(Signed) modulus density plots
------------------------------

This is possible with ParaView using the file "jmod.vti".

ACID plots
------------------------------

This is possible with ParaView using the file "acid.vti".

Current profiles over the current density
------------------------------------------

A current profile (``gimic-prepare``, or ``slice_thickness`` in the input)
writes ``profile_plane_1.2.vtp`` and ``profile_line_1.2.vtp`` (named after
the bond atoms) next to its data files.
They show where the integration plane lies and what it cuts through when
loaded into ParaView together with the ``jvec.vti`` of a separate 3D
calculation of the same molecule (both in bohr): colour the plane by
``net`` to see the current through each slice, or make it translucent and
colour the line by ``net per bohr`` to see the profile itself; the vertices
of the line are the sign changes of the net current, ``marker`` 1 being the
vortex origin. A Slice filter on ``jvec.vti`` with the plane's origin and
normal (printed in ``profile.dat``) gives the vector field in the plane, and
a Surface LIC or Glyph representation of it shows which vortices the profile
crosses, and where their centres lie relative to the bond.

``gimic-prepare`` writes this pipeline as ``paraview_profile_1.2.py`` next to
the data (``--jvec path/to/jvec.vti`` includes the slice of the current
density): run ``paraview --script=paraview_profile_1.2.py``, or load it in
the Python shell of ParaView, and save a state file from there if you want
one. The profile is a single polyline in ``profile_line_1.2.vtp``, so it is
drawn as a continuous line (a tube in the script); no programmable filter
is needed.
