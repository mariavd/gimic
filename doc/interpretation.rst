

Interpretation of the results of GIMIC calculations
=====================================================

For the thorough interpretation of the induced current densities in a molecule
it is recommended to do both visual and quantitative investigation. It is
recommended to get a feeling of the molecule by running 3D calculations first.
After that, one can choose suitable locations for the integration planes that
will quantify the observed vortices.

It is important to keep that when placing an integration plane, we can only
determine whether the current flow to the left or to the right at each grid
point. This is caused by the fact that tropicity is a non-local property - i.e.
one needs to follow streamlines obtained with path integration in order to
determine whether the current flow is clockwise (diatropic) or counterclockwise
(paratropic) with respect to the magnetic field vector. When integrating
through a whole benzene molecule, there are two symmetric pairs of positive and
negative contributions exactly because the current flow on one side of the
vortex origin is going to the left with respect to the integration plane and
then as it returns, it looks as if it is flowing to the right.

There are two ways to deal with this. The first is intuition: inside every
molecular ring there is a paratropic current, which we call negative by
convention, and around every molecule (aromatic, non-aromatic, or
antiaromatic) there is a diatropic current, which we call positive. The
second is to let GIMIC follow the streamlines: with ``tropicity=on``
(``gimic-prepare --tropicity``) the current through the plane is split into
its diatropic and paratropic parts, see :doc:`scripts` and the ``tropicity``
keyword in :doc:`input`. The stagnation graph (``calc=stagnation``, see
:doc:`stagnation`) shows the vortices and the lines that separate them.

There is a YouTube channel with some of the basics:
https://www.youtube.com/channel/UC_5dN4qhYTOtr-itnsjoE0w/videos. The videos
were recorded with the older interactive scripts (``3D-run.sh``,
``current-profile-cluster.sh``), which ``gimic-prepare`` has replaced; the
work in ParaView is the same.

3D integration
-----------------

A current density calculation can be performed using the ``cdens`` set of
keywords in the input file. The command ``gimic-prepare --mode 3d`` defines a box around the molecule, asks for the
distance between the grid points and runs the calculation, see the section
on the scripts. We recommend to use Paraview to visualise the results
(https://www.paraview.org/). Our recommended setup for Paraview can be seen in
this video (https://www.youtube.com/watch?v=NngG1g3Bb7Q&t=5s). 

The ``jvec.vti`` files is what concerns us the most. ParaView also needs the
molecular coordinates in CML format and bohr units: ``gimic-prepare --mode 3d``
writes them as ``mol-bohr.cml`` next to ``jvec.vti``.

It is possible to do streamline plots using the StreamTracer tool. Slices on a
plane can be done using the Surface LIC (line integral convolution) plug-in to
show the direction of the current flow. 

Streamline (spaghetti) plots 
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

In this video (https://www.youtube.com/watch?v=Pjy_0jucmGQ&t=28s) we present in
short how to create the streamline "spaghetti" plots using Paraview. A
pre-requisite is to have performed a current density calculations and that the
jvec.vti and mol-bohr.cml files exist. Both are written by
``gimic-prepare --mode 3d``.

After the two files are loaded on the blank board we see the molecule and a
rectangular object which shows the boundaries of the defined integration grid
for the calculation. Then we apply the Stream Tracer tool. What is does is to
define some points in space and calculates their trajectory as if they were
particles moving in the vector field. It simply does path integration along the
direction defined by the vector field at each point. By default it uses a line
(High Resolution Line Source) as a seed type. It has to be changed to Point
Source from the drop-down menu. The next step is to change the radius of the
sphere. Usually a small sphere works better to distinguish different current
loops. The length of the field line can be defined to match the size of the
molecule. An important parameter is the Integration Direction. Forward or
backward directions can be used to visually determine the tropicity of the
current flow. One needs to check the magnetic field direction defined in the
calculation and then look at the molecule along that axis. For example when the
field points to the negative Z direction, then one needs to rotate the
molecule, so that the view is towards the negative Z axis. Setting forward
integration direction produces the correct tropicity direction according to the
convention. It is accepted that diatropic current flow clockwise, while
paratropic currents - counterclockwise. In any molecule on the outside, far
from the nuclei, there is diatropic flow with strength determined by the
magnetic response. Also, in the vicinity of the atomic nuclei there also are
diatropic currents flowing clockwise. Inside molecular rings there is a
paratropic counterclockwise current pathway, irrespective of whether the ring
is aromatic or antiaromatic. 

It appears that our job is already finished here, however we have not
considered yet the current strength. Many of the curves turn out to be very
weak and negligible. The lines can be made thicker by applying the Tube filter
and a suitable colour scheme can be set with a suitable range of values. We
typically use the Blackbody radiation scheme with range [1e-6; 0.1], however
based on the particular investigated molecule the range may need to be
adjusted. With that done one can freely explore the streamlines in the
molecule. It is sometimes useful to make a very small sphere but with many
points. When the result looks good the view can be saved as PNG, for example.
It is recommended to export high-resolution images with high quality
compression in case of JPG format. 

Line integral convolution on a surface
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: LIC.jpg
   :width: 200px

The line integral convolution (LIC) shows the direction of the current in a
plane as a texture, as in the picture. Load the *Surface LIC* plug-in of
ParaView (Tools, Manage Plugins), apply a *Slice* filter to ``jvec.vti``
and choose the representation *Surface LIC* for the slice. The state file
``tools/Visualization/3D-LIC.pvsm`` sets this up, together with arrows for
the direction of the current: it asks for ``jvec.vti`` and ``mol-bohr.cml``
when it is loaded (see "The current density in 3D" in :doc:`scripts`).


Integration planes 
-------------------

.. image:: benzene-plane-basis-vectors.jpg
   :width: 200px


Current profile integration
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A current profile is set up with ``gimic-prepare`` in the directory with the
``MOL`` and ``XDENS`` files; :doc:`scripts` describes every question and
option, and :doc:`quick-start` has the example of benzene. This section
explains the choices.

*The bond.* The plane is laid across a bond of the ring, given by the numbers
of its two atoms. The numbers are those of the ``MOL`` file, which GIMIC
writes as ``mol.xyz`` at the start of every calculation; the first atom has
the number 1. Note that some viewers, such as VMD, count from 0. The command
prints the two atoms with their symbols and coordinates, so a wrong number is
seen at once.

*The position along the bond.* Unless there is a particular reason, the plane
crosses the midpoint of the bond. A reason to shift it would be, for example,
another current vortex nearby that interferes with the one of interest.

.. image:: intplane.jpg
   :width: 200px

*Where the plane starts and ends.* To get the strength of a ring current, the
plane starts at the centre of the vortex inside the ring and ends where the
current density has vanished. Give the atoms of the ring (``--ring``): their
centroid is proposed as the start. For symmetric molecules, such as benzene,
this is the vortex origin. Otherwise the vortex is not centred either: start
a little further inside, so that the profile reaches past the vortex origin,
which shows as the first sign change of the net current, or let GIMIC search
for the vortex origin with ``--origin vortex``. In practice the current
density has vanished 8 bohr away from the molecule, and this is the default
for the end of the plane (``--out``) and for its extent above and below the
molecule (``--up``, ``--down``).

*The slices.* A slice thickness of 0.02 bohr gives a smooth profile. All
slices are computed in one run of GIMIC.

*The magnetic field.* The strongest ring currents are induced when the field
is perpendicular to the molecular ring. For a molecule in the xy plane this is
B = (0, 0, -1), the default. If the ring is not in the xy plane, or the
molecule is not planar, use ``--field ring``, which takes the normal of the
plane through the ring atoms. Other directions can be given as three
components; a field in the plane of the ring and perpendicular to a bond, for
example, shows the current around that bond.

*Checking the plane.* Before the calculation starts, the command shows a dry
run and writes ``grid.xyz`` with the molecule, the corners of the plane and
the direction of the field. Look at it in a molecular viewer (see "Inspecting
the plane" in :doc:`scripts`) before running a long calculation.

*The sign.* A diatropic ring current comes out positive, whatever the order
in which the two bond atoms are given.

The results are described in the "Results" section of :doc:`scripts`.
