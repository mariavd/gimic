Quick start
===========

The directory ``examples/benzene`` holds the ``MOL`` and ``XDENS`` files of
benzene (B3LYP/def2-TZVP, from TURBOMOLE). For your own molecule, make the two
files first, see :doc:`usage`. The commands below assume that the ``bin``
directory of the installation is on the ``PATH`` (:doc:`installation`).

The ring current of benzene
---------------------------

Copy ``MOL`` and ``XDENS`` into an empty directory and run there::

   $ gimic-prepare --bond 1 2 --ring 1 2 3 4 5 6 --yes

This lays an integration plane through the middle of the bond between the
carbon atoms 1 and 2, perpendicular to the ring, from the centre of the ring
(the centroid of atoms 1 to 6) to 8 bohr outside the molecule, with the
magnetic field perpendicular to the ring. It writes the input, shows the dry
run, runs GIMIC and plots the result; on four cores this takes about 20
seconds. The last lines of the output of GIMIC give the strength of the ring
current::

       Induced current (nA/T)  :    11.808164

The directory ``current_profile_1.2`` then holds, among others:

* ``gimic.inp`` and ``gimic.out``: the input that was written and the output,
* ``grid.xyz``: the molecule with the corners of the plane, to check in a
  molecular viewer where the plane lies,
* ``current_profile.png``: the current through the plane as a function of the
  distance from the ring centre,
* ``profile_points.dat``: the strengths of the separate contributions, here
  -4.0 nA/T inside the ring and 15.8 nA/T outside it.

Without ``--yes`` the command asks for everything that was not given, with the
default in brackets. See :doc:`scripts` for all options.

The current density in 3D
-------------------------

In the same directory::

   $ gimic-prepare --mode 3d --yes

computes the current density on a grid in a box around the molecule (less than
a second for benzene) and writes ``3D/jvec.vti`` and ``3D/mol-bohr.cml``. Open
both in ParaView, see :doc:`visualization` and :doc:`interpretation`.

Writing the input by hand
-------------------------

``gimic-prepare`` writes an ordinary GIMIC input file, which can also be
written by hand and run with ``gimic gimic.inp > gimic.out``. A complete
example is ``examples/benzene/int/gimic.inp``; all keywords are described in
:doc:`input` and :doc:`grids`. The rest of this section explains the grid of
such an input.

Suppose we want the strength of the current that passes the bond between two carbon atoms of benzene.

I will employ the bond type grid. I have to specify the indices of the atoms through which the plane will cross. They are specified by the keyword ``bond=[a1,a2]`` where a1 and a2 are the indices of the atoms according to the XYZ file. Note that the counting starts from 1.

Any plane is defined by three points. Two of them are the atomic coordinates. The third point will define one of the infinitely many points which pass through the chemical bond. A physically meaningful choice is to specify the plane which is perpendicular to the benzene ring. We call this point ``fixpoint``.

Typically, the plane is placed such that it passes through the midpoint of the chemical bond. This is defined through the ``distance`` keyword. With this the integration plane is fully specified.

However, we cannot perform calculations on an infinitely big integration plane. We need to choose a rectangle on the plane such that the current density vanishes from all sides. We call ``height`` the distance above and below the molecule. This is the side of the rectangle perpendicular to the benzene ring. The other side of the rectangle is parallel to the molecular ring. It is called ``width``.

In the minimal example, we also need to provide the ``spacing`` between the grid points on the integration plane. Three numbers are required, one for each spatial dimension. The numerical integration is performed using Gauss quadrature. This is specified with the keyword ``type=gauss``. The order of the Gauss quadrature is given as ``gauss_order=9``.

Minimal example for the definition of a bond grid:

.. code-block:: none

   Grid(bond) {                    # define grid orthogonal to a bond
       type=gauss                  # gauss distribution of grid points for the integration
       bond=[1,2]                  # the two atoms
       fixpoint=4                  # the third point defining the plane
       distance=1.32               # place grid 'distance' between atoms

       gauss_order=9               # order for gauss quadrature

       height=[-5.0, 5.0]
       width=[-2.2, 5.0]

       spacing=[0.02, 0.02, 0.02]     # spacing of points on grid (i,j,k)
   }
