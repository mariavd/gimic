Current profiles, the 3D current density and shielding densities: gimic-prepare
===============================================================================

Introduction
----------------------------

The command ``gimic-prepare``, which is installed together with ``gimic``,
prepares the common calculations: it writes the input, shows the dry run,
runs GIMIC or submits the job, and plots the result. Current profiles (the
current through an integration plane resolved into thin slices) are its
default; ``--mode integral`` integrates over the plane without slices, and
``--mode 3d`` computes the current density in a box around the molecule (see
the section on the current density in 3D below), ``--mode stagnation`` traces
the stagnation graph, ``--mode streamfunction`` draws the closed flow lines
of the current density integrated along the field, ``--mode lorentz`` finds the critical points of the
isotropically averaged Lorentz force density, and ``--mode shielding``
the nuclear magnetic shieldings and the magnetizability with their spatial
contributions (see the section on shielding densities below). GIMIC computes all slices of a profile in
one run (keyword ``slice_thickness``, see the grids section), in parallel with
OpenMP over the columns of the integration grid, so a profile is one
calculation on a laptop or one batch job on a cluster.

The command needs ``MOL`` and ``XDENS`` in the working directory (see
:doc:`usage` for how to obtain them). The geometry is taken from the
Turbomole ``coord`` file (bohr) if present, otherwise from ``coord.xyz``
(Ångström) or from the coordinates in ``MOL``, so nothing else has to be
prepared.

Quick summary
-----------------------------

::

   gimic-prepare                                   # asks for everything, defaults in brackets
   gimic-prepare --bond 4 5 --ring 1 2 3 4 5 6     # asks only what is missing
   gimic-prepare --bond 4 5 --ring 1 2 3 4 5 6 --in 2.9 --slice 0.02 --threads 8 --yes
   gimic-prepare --mode squares --bond 4 5 --ring 1 2 3 4 5 6 --slice 0.25 --slurm --time 4 --submit
   gimic-prepare --rerun current_profile_4.5/profile.json --slice 0.01 --suffix fine
   gimic-prepare --plot current_profile_4.5 --zero origin --mark "7 8 9 10 11 12"
   gimic-prepare --help

The questions
-----------------------------

Every parameter is an option; whatever is not given is asked for, with the
default shown in brackets, and Enter accepts it. With ``--yes`` nothing is
asked and all defaults are taken. Lengths are in bohr, or in Ångström with
``--angstrom`` (a typed value may also carry a unit: ``2.5 A``, ``1.3 bohr``).

1. **The bond**: the two atoms perpendicular to whose connection line the
   plane lies (``--bond``). The atoms are echoed with their symbols and
   coordinates, so a wrong index is caught at once. Two atoms farther apart
   than 1.25 times the sum of their covalent radii are treated as reference
   points rather than a bond (the plane still passes through the point
   ``--distance`` from the first along their connection line, the midpoint
   by default) and are labelled so. The atoms within 0.6 bohr of the plane
   are listed with their position along the profile and marked in the
   plots: that is what the profile cuts through.
2. **The position of the plane along the bond** (``--distance``), by default
   the midpoint.
3. **The start of the integration**: either the indices of the atoms of the
   ring (``--ring``), whose centroid then is the reference centre, or a
   distance from the bond (``--in``). With a ring, the centroid distance is
   proposed as the start; for a non-symmetric ring increase it a little, so
   that the profile reaches past the vortex origin, which then shows up as the
   first zero crossing of the net current (reported in ``profile_points.dat``
   and usable as the zero of the plot with ``--zero origin``). The reference
   centre fixes the side of the bond on which the integration starts and the
   sign convention (diatropic currents positive), whatever the order of the
   two bond atoms; it does not set where the plane starts or ends.
4. **out, up, down** (``--out``, ``--up``, ``--down``): the end of the
   integration beyond the bond and the extent of the plane along and against
   the field; 8 bohr by default, which is "infinity" for practical purposes.
5. **The slice thickness** (``--slice``): 0.02 bohr by default (0.25 for the
   squares profile). The slices have exactly this thickness; when the width
   (or height) of the plane is not a multiple of it, GIMIC extends ``out``
   (or ``up``) to the next whole slice, and the command says so before
   anything runs, because it moves the edge of the plane.
6. **The grid spacing** along the height (``--spacing``), with a tested
   default derived from the slice thickness.
7. **The magnetic field** (``--field``): ``0 0 -1`` by default, ``ring`` for
   the normal of the plane through the ring atoms, three components, or ``X``
   for ``magnet_axis=X``.

``--origin`` turns the plane. By default the plane is perpendicular to the
bond, and it then passes through the middle of the ring only if the bond is
symmetric with respect to it. With ``--origin vortex`` the vortex origin is
searched from the ring centroid (``calc=vortex``, see "The vortex origin"
in the chapter on grids; it takes seconds, and its files are kept in the
subdirectory ``vortex``), and the plane is laid through the field line
through the vortex origin and the point where it crosses the bond; it starts
at the vortex origin unless ``--in`` is given. ``--origin centroid`` does the
same with the ring centroid, without a search, and ``--origin X Y Z`` with a
given point. The command reports where the origin is, how far it is from the
ring centroid, the sense of the vortex and by how many degrees the plane is
turned. Use it for rings without a centre of symmetry (heterocycles, fused
rings); for all bonds of one ring the planes then start at the same point,
and the spread of their strengths shows the basis-set error. ::

   gimic-prepare --mode integral --bond 1 2 --ring 1 2 3 4 5 --origin vortex --field ring --yes

``--mode vertical`` slices the plane along its height instead, ``--mode
squares`` along both axes (a map of the current through rectangles),
``--mode integral`` computes the plane without slices. ``--rotation`` and
``--rotation-origin`` rotate the plane; ``--fixpoint`` or ``--fixcoord``
replace the ring centroid as reference centre.

What happens then
-----------------------------

A directory ``current_profile_4.5`` (``vertical_profile_``,
``squares_profile_``, ``bond_int_``; ``--suffix`` adds a suffix) is created
with ``gimic.inp`` for the whole plane. A dry run prints the number of grid
points and slices, the warnings, the estimated run time on one core and on
the available threads, and the corners of the plane; ``grid.xyz`` in the
directory holds the molecule, the four corners (X) and the field direction
(Be) for inspection, e.g. in VMD (see below). All settings, including the
derived ones, are recorded in ``profile.json``; ``--rerun profile.json``
repeats a run with any option changed, ``--dry-run`` stops after the dry run.

Locally, GIMIC then runs with ``--threads`` OpenMP threads (all cores by
default), the progress is printed, and the results are plotted. With
``--slurm`` a job script ``job.sh`` is written instead, from the ``#SBATCH``
header in ``~/.gimic/jobscript-header`` (copy and edit
``share/gimic/jobscript-header`` of the installation, or give
``--slurm-header``), and submitted with ``--submit``; the job asks for one
task with ``--threads`` cores and ``--time`` hours.

Results
-----------------------------

* ``current_profile.dat``: one line per slice from the start of the
  integration: distance, net, positive and negative current (nA/T). A plane
  cannot tell the tropicity of a current; by the sign convention a diatropic
  ring current comes out positive.
* ``tropicity_profile.dat``, with ``--tropicity`` (``tropicity=on`` in the
  ``Essential`` section of the input): one line per slice with the distance,
  the net current and its diatropic, paratropic and undefined parts (nA/T),
  which add up to the net current. Here the tropicity is assigned by
  following the streamline through every grid point until it has made one
  turn around the field, see the ``tropicity`` keyword in the input
  chapter. A current that circulates locally, around a bond or an atom,
  crosses the plane twice and cancels in these columns, whereas it is
  counted once as positive and once as negative in
  ``current_profile.dat``. The vertical and the squares profile write
  ``tropicity_vertical_profile.dat`` and ``tropicity_squares_profile.dat``.
  ``tropicity_profile.png`` and ``.pdf`` are the plot. The run takes much
  longer, since every grid point costs some hundreds of evaluations of the
  current density, and it is available for closed-shell molecules only.
  The functions ``antropicity`` and ``revtropicity`` in
  ``jobscripts/useful-aliases`` sum the columns between two distances and
  reverse their sign.
* ``profile_points.dat``: maxima and minima of the current per bohr, the
  zero crossings of the net current with the current integrated between
  them, and the blobs of the positive and the negative contribution with
  their boundaries, peaks and integrated currents, i.e. the strength of
  each feature. Also printed at the end of the run.
* ``profile.dat``, ``vertical_profile.dat``, ``squares_profile.dat``: see
  the description of the output files.
* ``profile_plane_1.2.vtp`` and ``profile_line_1.2.vtp`` (named after the
  bond atoms): the plane and the profile for ParaView, to be laid over the current density of a separate 3D
  calculation (``jvec.vti``, see the visualisation chapter). The plane is
  made of one quad per slice (per rectangle for the squares profile) with
  the current through it as cell data (``net``, ``positive``, ``negative``,
  also per area); the line runs along the middle of the plane with the
  current per unit length as point data and carries the sign changes of the
  net current as vertices (``marker`` 1 is the first one, the vortex
  origin). Coordinates in bohr, like ``jvec.vti``. ``paraview_profile_1.2.py``
  assembles them in ParaView (``paraview --script=...``), together with the
  molecule (``mol-bohr.cml``, written into the profile directory) and a
  slice of the current density of a 3D calculation in the plane of the
  profile. The current density is taken from ``3D/jvec.vti`` next to the
  profile directory, where ``gimic-prepare --mode 3d`` writes it, or from
  the file given with ``--jvec FILE``. The script looks for the file when
  it runs, so the 3D calculation can also be done after the profile.
* ``current_profile.png`` and ``.pdf`` (``vertical_profile.*``,
  ``squares_profile.*``): the plots, made with matplotlib if it is
  installed. ``current_profile_annotated.*`` adds the strengths of the
  features: for every positive and every negative blob (a range where the
  contribution is above 1% of its largest value) its boundaries are marked
  by short lines at the axis and its integrated current is written at the
  peak; the net current between consecutive zero crossings is written
  along the bottom. With ``--compare``, ``compare_net.*`` shows the net
  currents of the profiles and ``compare_contributions.*`` their positive
  and negative contributions. ``gimic-prepare --plot DIR`` plots again: ``--zero origin``
  puts x = 0 at the vortex origin, ``--zero bond`` at the bond,
  ``--mark 7 "9 10 11"`` marks atom 7 and the centroid of atoms 9, 10 and
  11 along the profile (also at run time; the marks are kept in
  ``profile.json``), ``--no-atom-marks`` drops the automatic marks of the
  atoms the plane passes through, ``--compare DIR2 DIR3`` adds the
  comparison figures, ``--yrange`` sets the y range, ``--angstrom`` labels
  in Ångström.

Examples: benzene, bond 1-2, start 0.4 bohr past the ring centre, 0.02 bohr
slices (``--zero origin``); the squares profile with 0.25 bohr squares; and
the vertical profile with 0.1 bohr slices.

.. image:: current-profile-benzene.png
   :width: 600px

.. image:: current-profile-benzene-annotated.png
   :width: 600px

.. image:: squares-profile-benzene.png
   :width: 360px

.. image:: vertical-profile-benzene.png
   :width: 600px

Inspecting the plane
-----------------------------

VMD is a highly recommended tool for visualisation of molecules, in
particular the integration planes: open ``grid.xyz`` of the profile
directory. A useful representation of the plane can be done using the procedure below, which has to be placed in the ``~/.vmdrc`` file. It actually draws the integration planes for all the opened molecule in VMD.  

::

   proc intplanes {} {
   
       set loadedMolecules [molinfo list]
   
   	foreach molid $loadedMolecules {

        mol showrep $molid 0 off
        mol modselect 0 $molid "all not element X Be"
        set xel [atomselect $molid "element X"]
        set coords [$xel get index]

        for {set i 0} {$i < 4} {incr i} {
        lassign $coords i1 i2 i3 i4
        }

        set c1 [atomselect $molid "index $i1"]
        set c2 [atomselect $molid "index $i2"]
        set c3 [atomselect $molid "index $i3"]
        set c4 [atomselect $molid "index $i4"]

        lassign [$c1 get {x y z}] pos1
        lassign [$c2 get {x y z}] pos2
        lassign [$c3 get {x y z}] pos3
        lassign [$c4 get {x y z}] pos4

        draw color red
        set LINEWIDTH 6
        draw line $pos1 $pos2 width $LINEWIDTH
        draw line $pos3 $pos4 width $LINEWIDTH
        draw line $pos1 $pos3 width $LINEWIDTH
        draw line $pos2 $pos4 width $LINEWIDTH

        set posHalf1 [ vecscale 0.5 [ vecadd $pos1 $pos2 ] ]
        set posHalf2 [ vecscale 0.5 [ vecadd $pos3 $pos4 ] ]

        set LINEWIDTH 3 
        draw line $posHalf1 $posHalf2 width $LINEWIDTH
        }

        mol representation CPK 0.600000 0.300000 50.000000 50.000000
        mol color Element
        mol material Opaque
        mol addrep $molid
   	mol modselect 1 $molid "all not element X Be"
   }


The magnetic field vector can be drawn using the following VMD procedure:

::

   proc arrow {start ending scaling} {
       set end [ vecscale $scaling $ending]
       set middle [vecadd $start [vecscale 0.8 [vecsub $end $start]]]
       draw cylinder $start $middle radius [ expr 0.08*$scaling]
       draw cone $middle $end radius [ expr 0.15*$scaling ]
   }



The current density in 3D
-----------------------------

``gimic-prepare --mode 3d`` computes the current density on a grid in a box around the whole molecule,
for ParaView::

   gimic-prepare --mode 3d
   gimic-prepare --mode 3d --spacing 0.5 --threads 8 --yes
   gimic-prepare --mode 3d --field molecule --margin 10 10 5 --slurm --time 2 --submit
   gimic-prepare --rerun 3D/settings.json --spacing 0.25 --suffix fine

With ``--tropicity`` the current density is also split into its diatropic,
paratropic and undefined parts (``jvec_dia.vti``, ``jvec_para.vti``,
``jvec_undef.vti``, ``tropicity.vti``; closed-shell molecules only). See the
``tropicity`` keyword in the input chapter.

Like a profile it needs ``MOL`` and ``XDENS`` in the working directory and
takes the geometry from ``coord``, ``coord.xyz`` or ``MOL``. It needs no
bond. What is not given as an option is asked for:

1. **The field** (``--field``): three components (default ``0 0 -1``),
   ``molecule`` for the normal of the mean plane of all atoms, or ``ring``
   for the normal of the plane of the atoms given with ``--ring``. The
   vector is used as a direction and normalised, since the currents are per
   unit field strength.
2. **The margin** (``--margin``): how far the box extends beyond the
   outermost atoms, one value for all sides or three for x, y and z. The
   default is 8 bohr, and 4 bohr along the field when the field is along
   x, y or z (for a planar molecule with the field along its normal the
   current density has died off sooner in that direction).
3. **The spacing** (``--spacing``): the distance between the grid points,
   0.5 bohr by default and 1 bohr for molecules of more than 100 atoms.
   Less than 0.5 bohr is rarely needed, unless for close-up views. The
   lengths of the box are rounded up to a whole number of spacings, the
   extra shared between the two sides.

The box generated by ``gimic-prepare`` always runs along the Cartesian
axes x, y and z, including for oblique fields. To orient the box yourself,
set the origin, lengths and basis vectors in ``Grid(base)``. See the note
about ``Direction`` in :doc:`visualization`.

For a grid along x, y and z GIMIC reverses a field that has a positive z
component (it reports "Left handed coordinate system, reversing magnetic
field"), so that the current density is that of the opposite field. The
command says so when the field given is affected; the normal of the
molecule or the ring is chosen with a negative z component for that reason.

Before anything is calculated the command shows the dry run: the box, the
number of grid points, the estimated run time for the chosen number of
threads, and the size of ``jvec.vti`` (16 bytes per grid point). With
``--dry-run`` it stops there. The calculation runs in parallel with OpenMP
(``--threads``, all cores by default), or as a SLURM job with ``--slurm``,
as for the profiles. An open-shell density is given with ``--openshell``;
the alpha, beta and spin-density files are then written as well.

The directory ``3D`` (``3D_suffix`` with ``--suffix``) then holds:

* ``jvec.vti``: the current density, in bohr.
* ``mol-bohr.cml``: the molecule in CML format with the coordinates in
  bohr, for ParaView, which cannot read XYZ files. It is written directly;
  Open Babel or Avogadro are not needed. The bonds are the pairs of atoms
  within 1.25 times the sum of their covalent radii, all written as single
  bonds.
* ``gimic.inp``, ``gimic.out``, ``grid.xyz`` (the corners of the box and the
  molecule, in Ångström) and ``settings.json``, the record of the settings
  that ``--rerun`` takes.

In ParaView, load ``jvec.vti`` and ``mol-bohr.cml``. The provided state
file ``tools/Visualization/3D-LIC.pvsm`` asks for the location of the two files and presents
the line integral convolution (LIC) representation. In the *Slice* filter
changing the z component of the origin permits exploring the current
densities vertically. The number of arrows illustrating the current
direction is adjusted from the *Glyph* filter. In the *Masking* group the
selected Glyph Mode is *Every Nth Point*. Change the stride according to
your preference. The length of the arrows is adjusted from the Scaling
group, the *Scaling Factor* value.

The ParaView script of a profile made in the same working directory lays
the plane and the profile over this current density (see above).

The stagnation graph
--------------------

``gimic-prepare --mode stagnation`` runs ``calc=stagnation`` (see
:doc:`stagnation`) in the directory ``stagnation``::

   gimic-prepare --mode stagnation
   gimic-prepare --mode stagnation --field ring --ring 1 2 3 4 5 --threads 8 --yes
   gimic-prepare --mode stagnation --field 0 0 1 --height 8 --slurm --time 1 --submit
   gimic-prepare --rerun stagnation/settings.json --radius 12 --suffix wide

It needs no bond. ``--field`` is the magnetic field as in ``--mode 3d``.
The searched region is a cylinder along the field: ``--ring`` (the centroid
of these atoms) or ``--fixcoord`` sets its centre, by default the centroid
of the atoms other than hydrogen; ``--radius`` its radius, by default all
atoms plus 3.5 bohr; ``--height`` its half height, 6 bohr by default;
``--planes`` the heights of the seed planes normal to the field.
``--no-strengths`` skips the current strengths of the true stagnation
lines, and ``--direction`` sets the direction of the surface through which
the strength of an open line is integrated. ``--separatrices`` also draws
the separatrix surfaces of the true stagnation lines (``separatrix.vtp``),
optionally with the length of their streamlines in bohr. ``--streamlines``
writes streamlines seeded around the vortex lines (``streamlines.vtp``) and
``--domains`` the tropicity and the vortex of every point of a grid
(``domains.vti``, optionally with the grid spacing; slow).

The script prints the number of lines, the result of the index count and
the table of current strengths. The directory holds ``stagnation.txt``,
``stagnation.vtp``, ``stagnation_points.vtp`` and ``mol-bohr.cml``, all in
bohr, and ``paraview_stagnation.py``, which opens them in ParaView with the
lines as tubes coloured by type: paratropic red, diatropic green, saddle
blue (``paraview --script=stagnation/paraview_stagnation.py``).

The current density integrated along the field
----------------------------------------------

``gimic-prepare --mode streamfunction`` runs ``calc=streamfunction`` (see
:doc:`streamfunction`) in the directory ``streamfunction`` and draws the flow
lines::

   gimic-prepare --mode streamfunction
   gimic-prepare --mode streamfunction --field molecule --step 1 --threads 8 --yes
   gimic-prepare --mode streamfunction --field 0 1 0 --xaxis 1 0 0 --slurm --time 1
   gimic-prepare --rerun streamfunction/settings.json --spacing 0.1 --suffix fine

It needs no bond. ``--field`` is the magnetic field as in ``--mode 3d``, by
default 0 0 1; it points towards the reader in the picture. ``--xaxis`` sets the
direction of the horizontal axis, ``--margin`` how far the map reaches beyond
the outermost nuclei (6 bohr), ``--spacing`` the distance of its points
(0.2 bohr), ``--height`` how far beyond the outermost nuclei the current
density is integrated along the field (8 bohr), and ``--step`` the current
between neighbouring lines in nA/T (by default a round number that gives about
twelve lines, not below the error of the map). Densities in ``XDENS4C`` and ``XDENS_2C`` work with the same
options as in ``--mode 3d``. For a finite-field density (``xdensff``) write the
input by hand.

The script prints the errors, the vortices with their strengths and the stream
function at the nuclei. The directory holds ``streamfunction.png``,
``streamfunction.txt``, ``streamfunction.vts``, ``mol-bohr.cml`` and
``paraview_streamfunction.py``, which shows the flow lines in ParaView
(``paraview --script=streamfunction/paraview_streamfunction.py``). With
``--openshell`` the files of the alpha, beta and spin-density currents are there
too, drawn side by side in ``streamfunction_spin.png``. The pictures need
matplotlib and SciPy; without them, or after a batch job, run
``streamfunction-plot.py`` in the directory later.

Critical points of the Lorentz force density
--------------------------------------------

``gimic-prepare --mode lorentz`` runs ``calc=lorentz`` (see
:ref:`lorentz-critical-points`) in the directory ``lorentz``::

   gimic-prepare --mode lorentz
   gimic-prepare --mode lorentz --spacing 0.05 --threads 8 --yes
   gimic-prepare --rerun lorentz/settings.json --margin 6 --suffix wide

No field and no bond are needed. ``--margin X`` sets how far the searched
box reaches beyond the outermost nuclei (default 4 bohr), ``--spacing X``
the spacing of the starting points (default 0.1 bohr) and ``--rho-min X``
the electron density below which critical points are left out (default
0.001). The script prints the number of critical points of each kind and
the sum of their indices. The directory holds ``lorentz_cp.txt``,
``lorentz_cp.vtp`` and ``mol-bohr.cml``, all in bohr, and
``paraview_lorentz.py``, which shows the points as spheres: attractors
green, repellers red, saddles blue
(``paraview --script=lorentz/paraview_lorentz.py``).

The field itself is written by ``--mode 3d`` runs with ``lorentz=on``
added to the input, or on the numgrid grid with
``gimic-prepare --mode shielding --lorentz`` (see below).

``stagnation-edges.py`` gives the strengths of single edges of the graph
from the induced magnetic field that Turbomole's ``mpshift`` computes along
the lines: ``stagnation-edges.py points --control control`` after the GIMIC
run, then ``mpshift``, then ``stagnation-edges.py integrate`` (see
:doc:`stagnation`).

Shielding densities and magnetizability
---------------------------------------

``gimic-prepare --mode shielding`` computes the nuclear magnetic shielding
constants and the magnetizability by integrating the current density, and
writes the integrands, the shielding densities, as ``.vtu`` files for
ParaView::

   gimic-prepare --mode shielding
   gimic-prepare --mode shielding --nuclei 1 7 --threads 8 --yes
   gimic-prepare --mode shielding --no-magnetizability --no-vtu --slurm --time 2 --submit
   gimic-prepare --rerun shielding/settings.json --nuclei 3 --suffix C3

With the density of a calculation in a finite magnetic field (``XDENS_FF``
and no other density file, or ``--finite-field``) the same mode computes the
magnetic field of the current at the nuclei and its magnetic moment for that
field; see :doc:`finite-field-properties`.

The shielding of a nucleus is the integral over space of the current
density induced by the field, weighted with the Biot-Savart factor
:math:`(\mathbf{r}-\mathbf{R}_K)/|\mathbf{r}-\mathbf{R}_K|^3` of that nucleus;
the magnetizability is the corresponding integral with
:math:`\frac{1}{2}\mathbf{r}` in place of the Biot-Savart factor. The
integrand shows where in the molecule the shielding comes from; see
R. K. Jinger, H. Fliegl, R. Bast, M. Dimitrova, S. Lehtola and D. Sundholm,
*J. Phys. Chem. A* **125**, 1778 (2021) for the shieldings and S. Lehtola,
M. Dimitrova, H. Fliegl and D. Sundholm, *J. Chem. Theory Comput.* **17**,
1457 (2021) for the magnetizabilities. GIMIC computes the diagonal elements
xx, yy and zz, and from them the isotropic values.

The mode needs ``MOL`` and ``XDENS`` in the working directory and two Python
packages that the rest of GIMIC does not use, ``numgrid`` (version 2 or
later) for the integration grid and ``scipy`` for the mesh of the ``.vtu``
files: ``pip install numgrid scipy``. Everything about the molecule is read
from ``MOL``, so that the atom numbers are those of GIMIC, and nothing is
written outside the run directory. For an open-shell density add
``--openshell``: the shieldings and the magnetizability are then those of the
total (alpha + beta) current, which is the orbital part only. The
temperature-dependent hyperfine part of the shielding of a paramagnetic
molecule, usually much the larger one, is added with ``--hyperfine``.
``--nucleus``, ``--rotational-g`` and ``--spin-rotation`` are for closed
shells only.

Options, each with its default:

``--nuclei N [N ...]``
    The nuclei whose shieldings are computed, as atom numbers in the order
    of ``MOL``. Default: all. This is asked for when not given.
``--no-shielding``, ``--no-magnetizability``
    Leave out one of the two parts. Both are computed by default.
``--anapole``, ``--anapole-origin X Y Z``
    Also compute the anapole magnetizability and write its density to
    ``anapole.vtu`` (see :doc:`anapole`). The origin is given in bohr and
    defaults to the centre of the nuclei; giving it implies ``--anapole``.
``--rotational-g``, ``--spin-rotation``
    Also compute the rotational g tensor and the nuclear spin-rotation
    tensors of the chosen nuclei, and write their densities to ``rotg.vtu``
    and ``nsr_<N>.vtu`` (see :doc:`rotational`).
``--isotope-masses M [M ...]``, ``--nuclear-g G [G ...]``
    For these two: the isotope mass (u) and the nuclear g factor of each
    atom in the order of ``MOL``, 0 for the default.
``--hyperfine``, ``--temperature T``
    With ``--openshell``: also compute the hyperfine coupling tensors of
    the chosen nuclei (Fermi contact and spin-dipole part, MHz) and the
    spin part of their shieldings at the temperature ``T`` (K, default
    298.15), and write the dipolar densities to ``hfc_<N>.vtu`` (see
    :doc:`hyperfine`). ``--nuclear-g`` sets other isotopes.
``--gtensor``, ``--nuclear-so-charges``, ``--so-charges Z [Z ...]``
    With ``--openshell``: also compute the EPR g tensor from the spin
    current and write its density to ``gshift.vtu`` (see :doc:`gtensor`).
    The one-electron spin-orbit operator uses effective nuclear charges
    unless ``--nuclear-so-charges`` is given; ``--so-charges`` sets one
    charge per atom, 0 for the default. Together with ``--hyperfine`` the
    spin part of the shieldings is also printed with this g tensor.
``--rotational-density tensor|electronic``
    What ``rotg.vtu`` and ``nsr_<N>.vtu`` contain: the densities of g and of
    the spin-rotation tensors (``tensor``, the default), or those of
    :math:`\xi - \xi_\mathrm{dia}` and :math:`\sigma - \sigma_\mathrm{dia}`
    without the inertia tensor and the nuclear factors (``electronic``),
    which compare between molecules and isotopologues.

``--no-vtu``
    Do not build the mesh. GIMIC then writes no ``.vtu`` files, only the
    numbers. Asked for when not given.
``--vtu-format binary|ascii``
    Format of the ``.vtu`` files, binary by default.
``--field B``
    The magnetic field, as in ``--mode 3d``; default ``0 0 -1``. Only
    ``jvec.vtu`` depends on it: the shieldings and the magnetizability use
    the whole current density tensor.
``--lorentz``, ``--tensor-trace``
    Also write the isotropically averaged Lorentz force density
    (``lorentz.txt``, ``lorentz.vtu``, a vector field) and a third of the
    trace of the current density tensor (``jtrace.txt``, ``jtrace.vtu``) on
    the same grid and mesh; see :ref:`tensor-parts`.

``--angular MIN MAX``, ``--radial-precision X``
    The numgrid grid: the fewest and the most angular points per radial
    shell (default 86 and 302) and the radial precision (default 1e-12).
``--grid-from DIR``
    Take the grid, and its mesh if there, from the run directory of an
    earlier ``--mode shielding`` run of the same molecule instead of making
    it. This reuses one grid for several runs, and it helps where numgrid
    cannot be installed: ``pip`` has ready-made numgrid packages for recent
    Linux systems only (glibc 2.34 or later), and compiles it elsewhere,
    for example on RHEL 8 or Rocky 8 clusters, which needs a Rust
    toolchain. Make the grid on another machine (``--dry-run`` stops after
    the grid and the input are written), copy the directory, and give it
    with ``--grid-from``.

``--threads``, ``--slurm``, ``--submit``, ``--time``, ``--slurm-header``,
``--suffix``, ``--overwrite``, ``--yes``, ``--dry-run`` and ``--rerun`` work
as in the other modes. The grid and the mesh are always made by
``gimic-prepare`` itself, before the job; the job only runs GIMIC.

**The choice of nuclei saves disk space, not time.** The run time goes into
the current density tensor on the grid, which all nuclei share; the
integral for one more nucleus costs next to nothing. Choosing fewer nuclei
shortens the output and saves one ``.vtu`` file per nucleus. For benzene
with the default grid (202 692 points, about 1.4 million tetrahedra) each
binary file is 34 MB; the command prints the estimate for the run at hand
before it starts.

The directory ``shielding`` (``shielding_suffix`` with ``--suffix``) then
holds:

* ``shieldings.txt``: the table that is also printed: for each nucleus
  ``sigma_xx``, ``sigma_yy``, ``sigma_zz``, the shielding constant (their
  mean) and its positive and negative contributions in ppm, then the
  magnetizability in atomic units and in J/T². The contributions of the
  grid points of each atom are in ``gimic.out``, and so is the full
  3 x 3 shielding tensor of each nucleus with its anisotropy,
  sigma_33 - (sigma_11 + sigma_22)/2 of the principal values of the
  symmetric part. The rows of the tensor are the components of the
  nuclear moment and the columns those of the field; PySCF prints the
  transpose.
* ``sigma_<N>.vtu``, one per chosen nucleus *N*: the integrands of
  ``sigma_xx``, ``sigma_yy`` and ``sigma_zz`` of that nucleus as three
  arrays of those names, in ppm per bohr³. The shielding density, whose
  integral is the shielding constant, is their sum divided by 3.
* ``intchi.vtu``: the integrands of the magnetizability, arrays
  ``intchi_xx``, ``intchi_yy`` and ``intchi_zz``, in atomic units. They
  depend on the origin of the coordinates, see
  :ref:`below <magnetizability-density-origin>`.
* ``jvec.vtu``: the current density for the field of ``--field`` on the
  same mesh, array ``vectors``.
* ``mol-bohr.cml``: the molecule in bohr for ParaView.
* ``gridfile.grd``, ``grid_w.grd``, ``nelpts.info``, ``coord.au``: the grid
  points, their integration weights, the number of points of each atom,
  and the nuclei; ``grid.1.ele``: the mesh.
* ``gimic.inp``, ``gimic.out`` and ``settings.json``, the record of the
  settings that ``--rerun`` takes.

In ParaView, open ``sigma_<N>.vtu`` and ``mol-bohr.cml``; both are in bohr.
The *Calculator* filter with ``(sigma_xx + sigma_yy + sigma_zz)/3`` gives
the shielding density, the *Contour* filter its isosurfaces and the *Slice*
filter a cut through the molecule. The integrand grows as the inverse
square of the distance from the nucleus, so set the range of the colour map
by hand (for example -10 to 10) instead of taking the range of the data.

.. _magnetizability-density-origin:

**The magnetizability density depends on the origin.** The magnetizability
is the integral of :math:`\frac{1}{2}\mathbf{r}\times\mathbf{J}`, and GIMIC
measures :math:`\mathbf{r}` from the origin of the coordinates in ``MOL``.
With :math:`\mathbf{r}` measured from another point :math:`\mathbf{O}` the
density changes at every point:

.. math::

   \frac{1}{2}(\mathbf{r}-\mathbf{O})\times\mathbf{J} =
   \frac{1}{2}\mathbf{r}\times\mathbf{J}
   - \frac{1}{2}\mathbf{O}\times\mathbf{J}

* The magnetizability does not change, because the integral of the current
  density over all space is zero for a bound molecule. In a finite basis
  set this holds only approximately.
* The density in ``intchi.vtu``, the positive and negative contributions
  and the contributions of the atoms do change. They have no meaning
  without the origin they refer to.

For the benzene molecule of ``test/benzene/magnetizability``, whose centre
is at the origin and whose ring lies in the xy plane, the same current
density gives (atomic units; atoms 1 and 4 are carbon atoms on opposite
sides of the ring):

==================  ================  ========  ========  ======  ======
origin (bohr)       magnetizability   positive  negative  atom 1  atom 4
==================  ================  ========  ========  ======  ======
(0, 0, 0)           -11.795           1.368     -13.163   -1.167  -1.167
(1, 0, 0)           -11.795           1.476     -13.271   -0.969  -1.365
(5, 0, 0)           -11.795           3.627     -15.422   -0.178  -2.156
==================  ================  ========  ========  ======  ======

For a single symmetric molecule centred at the origin the choice is natural
and easily overlooked. It matters for molecules without such a centre, for
dimers and other complexes, and when a fragment is compared in two different
positions. Compare magnetizability densities only for the same choice of
origin relative to the molecule, and state that origin with the picture.

To choose the origin, place the molecule accordingly in the
quantum-chemical calculation that produces ``MOL`` and ``XDENS``, and check
the coordinates in ``MOL``, since the program may have moved the molecule.
Do not shift the coordinates in ``MOL`` afterwards: with GIAOs the perturbed
density matrices in ``XDENS`` belong to the original coordinates, and the
shieldings and the magnetizability come out wrong.

GIAOs do not remove this dependence. They make the current density
independent of the *gauge* origin, whereas :math:`\mathbf{r}` in the
expression above is a separate factor that multiplies the current density.
The shielding densities have no such freedom, because their distances are
measured from the nucleus :math:`\mathbf{R}_K`. The origin dependence of the
magnetizability density is also pointed out by M. Orza, F. F. Summa,
R. Zanasi and G. Monaco, *Molecules* **29**, 4502 (2024), who use the
isotropically averaged Lorentz force density instead. It carries the same
information without an origin, and GIMIC writes it with ``lorentz=on``
(see :ref:`tensor-parts`). For the anapole
magnetizability see :doc:`anapole`.

**The grid points left out of the mesh.** ParaView draws contours and
slices of values given at scattered points only on a mesh, here the
Delaunay triangulation of the grid points by SciPy (Qhull). The numgrid
grid has radial shells down to about 1e-6 bohr from each nucleus, on a grid
tens of bohr across. Such points are closer together than the rounding
error of the triangulation can tell apart, and it leaves them out of the
mesh: for benzene about 3100 of the 202 692 points, all within 2e-5 bohr of
a nucleus. This affects the pictures only, and there only a region far
smaller than a contour or a slice can show:

* The integration uses the grid points and their weights and never the
  mesh. Every point is computed and integrated; the shieldings and the
  magnetizability are the same with and without the mesh.
* The values at the points left out are still in the ``.vtu`` files. Those
  points are just not the corner of any tetrahedron, and the shells further
  out close the mesh around the nucleus.

``gimic-prepare`` reports the number of points left out and the largest
distance of any of them from the nearest nucleus, and records both in
``settings.json`` (``mesh_points_left_out`` and
``mesh_left_out_max_distance``, in bohr). The exact number depends on the
version of SciPy. If a point further than 0.001 bohr from every nucleus
were left out, the command would warn that the pictures may show a gap
there.

The grid can be used without ``gimic-prepare`` too: the keywords are
described in the Properties section of :doc:`input`. The script
``tools/NumGrid/mk_grid.py`` is the earlier way to make the same grid
files by hand; ``gimic-prepare --mode shielding`` replaces it.

The induced magnetic field: nics2vti
------------------------------------

The current density induces a magnetic field of its own, :math:`\mathbf{B}_\mathrm{ind}`,
which is what a nucleus feels as shielding. GIMIC does not compute this field
on a grid, but Turbomole's ``mpshift`` does: it evaluates the shielding tensor
at any point without a nucleus (a "NICS point"). ``nics2vti.py`` writes a
regular grid of such points and turns the result into a file for ParaView, as
a companion to the current density of ``gimic-prepare --mode 3d``. The
induced magnetic field as a probe of electron delocalisation was introduced
by Merino, Heine and Seifert, *Chem. Eur. J.* **10**, 4367 (2004),
doi:10.1002/chem.200400457; see also Islas, Heine and Merino, *Acc. Chem.
Res.* **45**, 215 (2012), doi:10.1021/ar200117a. The program Aromagnetic
(Orozco-Ic, Cabellos and Merino, Cinvestav-Mérida, 2016) computes it in the
same way, from the shielding tensors at a grid of points. Usage::

   nics2vti.py grid --margin 6 --spacing 1.0 --control control
   mpshift > mpshift.out
   nics2vti.py vti --field 0 0 1

``grid`` puts a ``$nics`` block with the points into ``control`` (the old file
is kept as ``control.before-nics``; without ``--control`` the block goes to
the file ``nics.grid``). The box reaches ``--margin`` beyond the outermost
nuclei of ``coord``, or is given with ``--origin X Y Z`` and
``--counts NX NY NZ``; lengths are in bohr. Nothing else is needed on top of
a well converged SCF calculation (``$scfconv 8`` or tighter and a tight
``$denconv``). ``mpshift`` solves the response equations and then takes time
in proportion to the number of points, so start with a coarse grid.

``vti`` reads the points from ``nics_dft`` (``nics_rhf``, ...) and the tensors
from ``nicstensor_dft`` and writes ``b_ind.vti`` with the arrays

``Bind_x``, ``Bind_y``, ``Bind_z``
    The induced field (a vector) for a unit external field along x, y and
    z, in ppm of the external field.

``Bind``
    The same for the direction given with ``--field``.

``Bind_along_x``, ``Bind_along_y``, ``Bind_along_z``, ``NICS``
    The component of the induced field along the external field for the
    three directions (minus the diagonal shielding elements, often called
    NICS\ :sub:`zz` and so on), and a third of their sum, the isotropic
    NICS value. Negative means that the induced field opposes the external
    one (shielding).

The lengths are in bohr, like the ``.vti`` files of GIMIC, so that the file
can be laid over ``jvec.vti``; ``--angstrom`` writes Ångström. The molecule
is written as ``mol-bohr.cml``. Points that do not form a regular box are
written as ``b_ind.vtp`` (points). In ParaView, streamlines or glyphs of
``Bind_z`` show the field lines of the induced field for a field along z.

NICS points from PySCF: pyscf2nics
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``pyscf2nics.py`` does with PySCF what ``mpshift`` does with the ``$nics``
block: an SCF calculation, the response to the magnetic field with London
orbitals, and the shielding tensors at the chosen points. It handles
Hartree-Fock and DFT for closed and open shells (``--spin``), and needs PySCF
and pyscf-properties, but no other part of GIMIC. Usage::

   pyscf2nics.py benzene.xyz --basis def2-tzvp --ring 1-6
   pyscf2nics.py benzene.xyz --basis def2-tzvp --points points.txt
   pyscf2nics.py benzene.xyz --basis def2-tzvp --grid 0.5 --margin 3
   nics2vti.py vti --coord nics.coord --field 0 0 1

``--ring ATOMS``
    Points above the centre of a ring, on the normal of its plane: NICS(0)
    and NICS(1), or the distances given with ``--heights``. Atoms are numbered
    from 1 as in the xyz file (``1-6``, ``1,2,5,7``). The option can be
    repeated for several rings. The printed table has a column for the tensor
    component along the normal, the NICS\ :sub:`zz` of a ring in the xy plane.

``--points FILE``
    One point per line, or the ``$nics`` block of a file written by
    ``nics2vti.py grid`` or of a ``control`` file, to repeat a Turbomole
    calculation at the same points.

``--grid H``
    A regular box with this spacing that reaches ``--margin`` beyond the
    nuclei. ``nics2vti.py vti`` turns the result into ``b_ind.vti``.

Unlike in ``nics2vti.py``, lengths are in Ångström, like the xyz file, unless
``--bohr`` is given; a ``$nics`` block is always in bohr. The results are
written in the layout of Turbomole and with the same sign (minus the
shielding): ``nics_pyscf`` (isotropic values and diagonal elements),
``nicstensor_pyscf`` (full tensors) and the molecule as ``nics.coord``. For
HOF with B3LYP/def2-SVP the tensors at 60 points agree with those of
Turbomole 8.0.1 within 0.001 ppm. Use ``--xc b3lyp5`` for such a comparison,
because PySCF's ``b3lyp`` contains another form of the VWN correlation
functional than Turbomole's ``b3-lyp``.

Conventions
~~~~~~~~~~~

Conventions, checked for Turbomole 8.0.1 (closed-shell DFT) with the
condition that the induced field has no divergence: both files hold minus
the shielding tensor in ppm, and in ``nicstensor_dft`` the row is the
component of the induced field and the column the direction of the external
field. The blocks printed in ``mpshift.out`` have the opposite sign and are
transposed.

Relativistic densities
----------------------

The experimental two- and four-component densities (``XDENS_2C`` and
``XDENS4C``, see ``xdens2c`` and ``xdens4c`` in :doc:`input`) are selected with
these options. GIMIC refuses the calculations that a density cannot be used
for, see :doc:`input`.

``--four-component``
    Read ``XDENS4C`` instead of ``XDENS``. This is the default when
    ``XDENS4C`` is in the directory and ``XDENS`` is not.
``--two-component``
    Read ``XDENS_2C`` instead of ``XDENS``. This is the default when
    ``XDENS_2C`` is there and ``XDENS`` and ``XDENS4C`` are not.
``--pauli-part total|orbital|spin``
    With ``XDENS_2C``: the whole current, only its orbital part, or only its
    spin part (``xdens2c_current`` in the input).
``--part total|orbital|curie``
    For open-shell ``XDENS4C`` and ``XDENS_2C`` files: the thermal average of
    the current at ``--temperature``, its temperature-independent part, or
    the part proportional to 1/T (``xdens4c_part``, ``xdens2c_part``).
``--allow-common-origin``
    Run with a density that was computed with a common gauge origin, which
    GIMIC otherwise refuses because currents integrated from it can be
    completely wrong. For tests of the code only.

When ``XDENS`` is in the directory as well, it is used unless one of these
options is given.

Other options
-------------

``--no-plot``
    Do not make the plots after the run.
``--origin-radius X``
    With ``--origin vortex``: the search for the vortex origin stays within
    this distance of the ring centroid (default 2 bohr).

The old script names
--------------------

Earlier versions of GIMIC came with a set of interactive shell scripts:
``current-profile-local.sh``, ``current-profile-cluster.sh``,
``vertical-profile-*.sh``, ``squares-profile-*.sh``, ``gimic-run.sh``,
``plot-current-profile.sh``, ``crit_pts.sh`` and ``3D-run.sh``. They ran one
GIMIC calculation per slice and are replaced by ``gimic-prepare``. The names
are still installed next to ``gimic``, so that existing job scripts keep
working, but each of them only passes its arguments on to ``gimic-prepare``
(``3D-run.sh`` to ``gimic-prepare --mode 3d``). Use ``gimic-prepare`` in new
work.

========================================  =====================================
Old name                                  Now
========================================  =====================================
``current-profile-local.sh``              ``gimic-prepare``
``current-profile-cluster.sh``            ``gimic-prepare --slurm``
``vertical-profile-local.sh``             ``gimic-prepare --mode vertical``
``vertical-profile-cluster.sh``           ``gimic-prepare --mode vertical --slurm``
``squares-profile-local.sh``              ``gimic-prepare --mode squares``
``squares-profile-cluster.sh``            ``gimic-prepare --mode squares --slurm``
``gimic-run.sh``                          ``gimic-prepare --mode integral``
``3D-run.sh``                             ``gimic-prepare --mode 3d``
``plot-current-profile.sh``               ``gimic-prepare --plot``
``crit_pts.sh``                           see ``profile_points.dat``
========================================  =====================================

Some tips and advice
-----------------------------

**TIP:** A dry run shows the integration plane without doing the calculation:
``gimic-prepare --dry-run`` stops after it, and for an input written by hand
``gimic --dryrun`` writes ``grid.xyz``. Open ``grid.xyz`` in a molecular
viewer (see "Inspecting the plane" above).


Choosing integration planes can be tricky. One way to get a better feeling for the current densities in a molecule is to start with the 3D calculation of the current density and to explore it in ParaView, see the section on the current density in 3D above.

The 3D visual inspection help identifying which current vortices are interesting and where the integration plane would cross as few other vortices as possible. 


