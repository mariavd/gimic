

The GIMIC input file
====================

The GIMIC input file is parsed by the ``getkw`` python parser, which
defines a grammar system based on sections and keywords in a recursive
manner. The input is in principle line oriented, but lines may be 
continued using a pipe symbol ``|`` at the end of a line. Furthermore, 
blanks and tabs are insignificant, with the exception of strings. 
Lines may be commented until end-of-line with a hash sign (#).

Sections are delimited by curly brackets ``section{...}``, and may have 
a keyword argument enclosed in parentheses ``section(argument){...}``.

Keywords come in two different types; simple keywords consisting of
integers, reals or strings (enclosed in double quote marks ``"string"``), 
and array keywords. Array keywords are enclosed in square brackets and the 
elements – integers, reals or strings – are delimited by a comma, e.g. 
``keyword = [0,1,2]``.

Keywords
--------

The top level section defines a few global parameters:

calc=cdens,integral,divj,edens,vortex,streamfunction,stagnation,lorentz
    This keyword determines what is to be calculated.
    The possible options are: ’cdens’ – calculate current densities,
    ’integral’ – integrate the current flow through a cut-plane,
    ’divj’ – calculate the divergence of the current density in every
    grid point, ’edens’ – calculate the electron density in every grid
    point (see below for both), ’vortex’ – search for the vortex origin,
    the point where an integration plane should start (it needs no grid;
    see “The vortex origin” in the chapter on grids), ’streamfunction’ –
    the current density integrated along the field, as a map with closed
    flow lines (no grid either; see :doc:`streamfunction`), ’stagnation’ – trace
    the stagnation graph of the current density (no grid either; see the
    chapter “The stagnation graph”), ’lorentz’ – find the critical points
    of the isotropically averaged Lorentz force density (no grid and no
    field; see :ref:`lorentz-critical-points`). Each of these options
    have their own respective sections to specify options and grids.

title
    Useless keyword, but since every program with a bit of self respect
    has a title, GIMIC also has one…

basis=MOL
    Name of the MOL file (eg. MOL or mol or whatever). A relative path can also be given.

density=XDENS
    Name of the density file (eg. XDENS). A relative path can also be given.
    A file with one number per line, as the interfaces write it, is read by
    all OpenMP threads; any other layout is read more slowly.

nucleus=K
    Compute the current induced by the magnetic moment of nucleus K (atom
    number in MOL) instead of the current induced by a uniform field; see
    :doc:`nuclear-moment`. ``magnet`` is then the direction of the moment.
    Default 0: uniform field.

xdens\_nuc=XDENS\_NUC
    Name of the file with the densities for ``nucleus`` (written by
    ``pyscf2gimic.py --nuclei``).

xdens\_nuc\_spin=XDENS\_NUC\_SPIN
    Name of the file with the spin densities induced by the nuclear moments
    (written by ``pyscf2gimic.py --nuclei ... --coupling full``). Used with
    ``nucleus`` and ``Essential.prop=on`` when the file exists: the
    Fermi-contact and spin-dipole parts of the spin-spin couplings, see
    :doc:`nuclear-moment`.

xdens4c=XDENS4C
    Experimental. Compute the current from four-component (Dirac–Coulomb
    HF; restricted magnetic or kinetic balance, London orbitals or a common
    gauge origin, as the file says) first-order
    densities in the ``XDENS4C`` format, written by
    ``tools/pyscf2gimic/xdens4c.py``; see
    ``doc/four-component-density-format.md``. ``GIAO=on`` and
    ``spherical=on`` are errors (London orbitals are used when the file is
    for them), and
    ``openshell``, ``calc=edens`` and the rotational
    properties are refused. With ``nucleus=K`` the file must hold the
    four-component response to nuclear magnetic moments (``XDENS4C_NUC``,
    written by ``xdens4c.py --nuclei``): the field of the induced current
    at the other nuclei is then the whole spin-spin coupling, see
    :doc:`nuclear-moment`. Default: empty, not used.

xdens4c\_part=total
    For ``XDENS4C`` files of open-shell molecules (format version 3, written
    by ``tools/pyscf2gimic/xdens4c_open.py``): ``total`` is the thermal
    average of the current density at ``Properties.temperature``,
    ``orbital`` its temperature-independent part and ``curie`` the part
    proportional to 1/T, which comes from the unequal population of the
    spin states in the field. Anything but ``total`` is an error for a
    closed-shell file.

xdens2c=XDENS\_2C
    Experimental. Compute the Pauli current (orbital current plus half the
    curl of the induced spin density) from two-component, spin-orbit
    densities in the ``XDENS_2C`` format, written by
    ``tools/pyscf2gimic/xdens2c.py``, or by ``xdens2c_open.py`` for
    molecules with unpaired electrons; see
    ``doc/two-component-density-format.md``. The current operator is the
    non-relativistic one, so do not trust the current close to heavy nuclei.
    ``GIAO=on`` and ``spherical=on`` are errors, and ``openshell``,
    ``nucleus``, ``calc=edens`` and the rotational properties are refused.
    Default: empty, not used.

xdens2c\_current=total
    With ``xdens2c``: ``total``, or only the ``orbital`` or the ``spin``
    part of the current.

xdens2c\_part=total
    With an open-shell ``XDENS_2C`` file (format version 2): ``total`` gives
    the thermal average of the current at ``Properties.temperature``,
    ``orbital`` the temperature-independent part and ``curie`` the part
    proportional to 1/T, as ``xdens4c_part``. Anything but ``total`` is an
    error for a closed-shell file.

xdensff=XDENS\_FF
    Experimental. Compute the current density in a finite magnetic field
    from the complex density matrix of a calculation in that field, in the
    ``XDENS_FF`` format, written by ``tools/pyscf2gimic/xdensff.py`` or,
    from a TURBOMOLE calculation, by ``turbo2xdensff.py``; see
    ``doc/finite-field-density-format.md``. The field is that of the file:
    ``magnet`` and ``magnet_axis`` can be left out and must agree with it
    if given (a bond grid without a fixed point still needs ``magnet`` for
    its orientation). If the ``xdensff.json`` of the exporter is in the
    directory of the file, the density and the basis file are compared
    with the SHA-256 sums in it. All currents are j/\|B\|, the current in that field per unit
    field; they are not derivatives. ``Essential.prop=on`` gives the magnetic
    field of the current at the nuclei and its magnetic moment
    (:doc:`finite-field-properties`). ``Essential.acid=on``, ``openshell``,
    ``nucleus``, ``calc=edens``, ``GIAO=on`` and ``spherical=on`` are refused.
    Default: empty, not used.

xdensff\_current=total
    With ``xdensff``: ``total``, or only the ``orbital`` or the ``spin``
    part of the current. The spin part needs the spin matrices in the file.

debug=1
    Set debug level. The higher the number, the more useless output one
    gets.

openshell=false
    Open-shell calculation. For file grids with a mesh, ``jvec.vtu``
    contains the total current. The separate spin outputs are
    ``jvecalpha.vtu``, ``jvecbeta.vtu`` and ``jvecspindens.vtu``.
    With ``prop=on`` the properties refer to the total current: the
    orbital part of the shielding, without the hyperfine part of a
    paramagnetic molecule. The density file holds the four alpha matrices
    and then the four beta ones. GIMIC stops if the file does not match
    the keyword: an open-shell file read with ``openshell=false`` would
    otherwise give the current of the alpha electrons alone, without any
    other sign. The numbers of alpha and beta electrons, tr(DS), are
    printed.
    
magnet=[Bx,By,Bz] 
    Define the direction of the external magnetic field by its vector 
    components. Only the direction counts: GIMIC scales the vector to unit
    length (and says so in the output), so the currents are always per
    tesla, also for a field that is not along a Cartesian axis.

magnet\_axis=z
    Specify the magnetic field along a defined axis. Valid
    options are: i,j,k or x,y,z or X. “i,j,k” are the directions of the
    basis vectors defining the integration plane.
    “x,y,z” are the absolute fixed laboratory axis. 
    Note that ``magnet\_axis=X`` is used to specify the magnetic field 
    along the direction which is orthogonal to the molecular plane, but 
    parallel to the integration plane.

    .. warning::

       ``magnet\_axis=X`` is not recommended. The field is not derived from
       the molecule but from the definition of the bond grid: it is
       perpendicular to the plane through the two bond atoms and the
       fixpoint. Its direction, and with it the sign of the integrated
       current, therefore depends on which atoms are chosen and in which
       order they are given, and it differs between integration planes of
       the same molecule unless these three atoms always lie in the same
       plane. In a non-planar molecule it is in general not the direction
       one has in mind. For reproducible results give the field explicitly
       with ``magnet=[Bx,By,Bz]`` (or ``magnet\_axis=x``, ``y`` or ``z``) and
       quote it together with the results.

Grid section
-----------------

Grid types
~~~~~~~~~~~~
The currently implemented grids are

even
    The grid points are spaced uniformly 

base
    Uniformly distributed grid points in 2D or 3D. Used in current-density 
    calculations

bond
    Defining an integration plane passing through a particular chemical bond. 
    Used for the integration of the current strength. 

Custom grids can also be employed. 

Definition 
~~~~~~~~~~~~

A grid can be defined in the following manner:


::

    Grid(type) {
      ...
    }


Bond grid
~~~~~~~~~~~

The keywords specific to the **bond** type grid employed in the integration of the 
strength of the current density are:

bond=[a,b]
    Define the integration plane to cross the bond betweens atoms *a* and *b*. 
    The indices are chosen according to the MOL file (``coord`` file from Turbomole 
    calculations). Alternatively, two Cartesian coordinates can be employed via the 
    keywords ``coord1`` and ``coord2``.
    
coord1 = [x1,y1,z1]
    and
coord2 = [x2,y2,z2]
    Specify a pair of Cartesian coordinates instead of atomic indices. 
    The integration plane will cross the line between the two points. Alternatively, 
    use atomic indices using the keyword ``bond=[a,b]``.

fixpoint=c
    Specify an atomic index to use as the third point defining the integration plane. 
    Alternatively, specify an arbitrary point using the keyword ``fixcoord``.

fixcoord=[x, y, z]

    Alternatively, specify the atoms of the ring the integration starts from with ``towards``: their centroid is then the fixed point, and the sign of the current is chosen such that diatropic currents are positive, whatever the order of the bond atoms (see the section on grids).

towards=[1, 2, 3, 4, 5, 6]
    Specify an arbitrary point in 3D as the third point defining the integration plane.
    Alternatively, specify an atomic index using the keyword ``fixpoint``.
    
distance=r
    Define the distance between the two atoms or two Cartesian coordinates 
    between which the integration plane will cross. 
    
height=[-a, b]
    Specify the distance *a* between the bottom vertex of the integration plane 
    and the bond using the number *-a*. Specify the distance *b* between the top 
    vertex of the integration plane and the bond using the number *b*.
    
width=[-a,b]
    Specify the lengths *a* and *b* on both sides of the chemical bond.

type=gauss                  
    Use Gauss distribution of grid points for the Gauss quadrature
    
gauss_order=9               
    The order of the Gauss quadrature

Base grid
~~~~~~~~~~~~~~

The keywords for the **base** type grid employed in current-density calculations are:

origin=[x, y, z]
    This keyword specified the Cartesian cooridnate of the bottom left 
    corner of the plane or cube used during the current-density calculation. 

ivec=[x, y, z] 
    The direction of the vertical basis vector for the plane or cube.

jvec=[x, y, z] 
    The direction of the horizontal basis vector for the plane or cube. 
    The third vector specifying the cube is calculated as k = i × j, 
    therefore it is not given explicitly. 

length=[a, b, c] 
    The length of each side of the plane or cube. 

Universal keywords
~~~~~~~~~~~~~~~~~~~~

The following keywords are valid for both base and bond grids.

spacing=[a, b, c] 
    The distance between the grid points in the three directions (the basis 
    vectors i, j, and k). One should specify either ``spacing`` 
    or ``grid_points``.

grid_points=[a, b, c] 
    The specific number of grid points in each direction. One should specify either 
    ``spacing`` or ``grid_points``.

rotation=[a, b, c] 
    The angles of rotation in space.

rotation_origin=[x, y, z] 
    The point in space around which to rotate. If not specified, the rotation is 
    done at the middle of the bond for a bond grid and at the centre of the grid 
    for a base grid.

Grid from a file
~~~~~~~~~~~~~~~~~~

An arbitrary set of points can be read from a file with

::

    Grid(file) {
      file=points.grd
    }

file=points.grd
    Name of a text file with one grid point per line, given as the three
    Cartesian coordinates ``x y z`` in bohr. Results are written in the
    order of the points in the file.

A grid of this type has no basis vectors, so the magnetic field has to be
given with ``magnet=[Bx,By,Bz]`` or ``magnet_axis=x,y,z``; it is used exactly
as given. Note that for base and bond grids GIMIC reverses the field if it
has a positive component along the third basis vector of the grid, which
changes the sign of the current density and of its divergence. A component
below 1e-10 of the length of the field counts as zero, so that rounding
errors in the input do not decide the sign.

Density decomposition section
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The **DensityDecomposition** block defines the decomposition of the total density matrices **XDENS**
into user-defined groups of molecular orbitals and optionally performs the *cdens* calculation for each partial density.
The decomposed density matrices are located in the XDENSes folder in the corresponding subfolders.
To start calculation in addition to **XDENS** and **MOL**, file with MO coefficients in Cartesian AO basis produced
by tool **tm2aomix** from Turbomole package (``t2aomix`` in Turbomole 8; it asks two questions, which a batch job
can answer with empty lines: ``printf "\n\n\n" | t2aomix``).

cdens_calc=``on`` / ``off``
    When ``on``, a *cdens* run is launched inside each ``XDENSes/<group>/`` directory.

mofile="aomix.in"
    Path to the file containing MO coefficients in Cartesian AO basis produced by ``tm2aomix``,
    or to Turbomole's own ``mos`` file. GIMIC recognises a ``mos`` file by its first line
    (``$scfmo``) and transforms the orbitals from Turbomole's spherical functions to the
    Cartesian functions of **XDENS** itself, so that ``tm2aomix`` is not needed. This works
    for s to h functions, but only for calculations without point-group symmetry
    (``$symmetry c1``), because the ``mos`` file of a symmetric calculation holds
    symmetry-adapted functions.
    In such a calculation every orbital carries the label ``a``. The irreps
    needed for choosing the groups can be taken from a calculation of the same
    molecule with symmetry: the orbitals are numbered by energy in both, so
    the numbers carry over if the orbital energies of the two calculations
    agree. Orbitals of a degenerate level must stay together in one group,
    because without symmetry Turbomole returns an arbitrary mixture of them.

groups=$groups
       pi=[17, 20-21] # Grouped density pi orbitals of benzene
       sigma=[1-16, 18, 19] # sigma orbitals, core orbitals included
       $end

The decomposition is defined for closed-shell Hartree--Fock and Kohn--Sham
densities with s, p, d, f, g and h basis functions. Turbomole's AOMix export does
not write functions beyond g (it reports an error and leaves no file), so
basis sets with h functions need the ``mos`` file as ``mofile``. The run stops
with a message for ``openshell=true``, for basis functions beyond g in a file of
``tm2aomix`` or beyond h in a ``mos`` file, and when **XDENS** is not
the density of doubly occupied orbitals of the ``mofile`` (for example a
correlated density, or files from two different calculations).

**Which groups have a strength that does not depend on the integration plane.**
The current density of a single orbital, or of a group of orbitals, is in
general not divergence free, so its strength depends on where the integration
plane is placed. The magnetic field mixes the occupied orbitals with each
other, and in the decomposition every pair of occupied orbitals shares its
mixing term equally. The current of a group is free of sources from this term
only if the group is *closed*: no orbital of the group is mixed by the field
with an occupied orbital outside the group. Which orbitals mix follows from
symmetry: an orbital of irreducible representation :math:`\Gamma` mixes with
the occupied orbitals of :math:`\Gamma \otimes \Gamma(R)`, where
:math:`\Gamma(R)` is the representation of the rotation about the field
direction.

* In a planar molecule in a perpendicular field the set of all sigma orbitals
  and the set of all pi orbitals are closed.
* Core and valence orbitals of the same symmetry are not closed. For benzene
  (B3LYP/def2-TZVP) the strength of the six core orbitals alone is between 7.5
  and 0.1 nA/T for integration planes rotated by 0 to 30 degrees about the
  ring axis, and the valence sigma orbitals show the opposite change. Keep the
  core orbitals in the sigma group, as in the example above.
* A single orbital is in general not closed, even when it is the only occupied
  orbital of its irreducible representation, and neither is one member of a
  degenerate pair.

For groups that are not closed the strength has to be averaged over the
position of the plane with ``calc=scangrid``, and the average depends on the
rotation axis and on the range of angles.

This section uses the symmetric definition of the orbital contributions; see
the next section for what that means for the choice of groups, and for the
route through PySCF.

Orbital contributions: what each program provides
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The contribution of an occupied orbital to the current density is the
current of that orbital and of its first-order orbital. The part of the
first-order orbital that lies in the virtual space is fixed by the response
equations. The part that lies in the other occupied orbitals is a matter of
definition, because it cancels in the total. Two definitions are available,
and which of them can be used depends on the program that made the density.

+------------------------------+--------------------------------+--------------------------------------+
|                              | TURBOMOLE                      | PySCF                                |
+==============================+================================+======================================+
| How                          | ``DensityDecomposition``       | ``pyscf2gimic.py --orbitals``        |
|                              | section of the GIMIC input     |                                      |
+------------------------------+--------------------------------+--------------------------------------+
| Needs                        | ``XDENS``, ``MOL`` and the     | nothing besides the PySCF            |
|                              | ``tm2aomix`` or ``mos`` file   | calculation                          |
+------------------------------+--------------------------------+--------------------------------------+
| Symmetric definition         | yes                            | yes (``--occ-block symmetric``,      |
|                              |                                | the default)                         |
+------------------------------+--------------------------------+--------------------------------------+
| Canonical definition         | no                             | yes (``--occ-block canonical``)      |
+------------------------------+--------------------------------+--------------------------------------+
| Report of the orbitals a     | no                             | yes                                  |
| group is tied to             |                                |                                      |
+------------------------------+--------------------------------+--------------------------------------+
| Result                       | ``XDENSes/<group>/XDENS`` and ``MOL``, read by ``calc=scangrid``      |
|                              | and by ordinary GIMIC runs                                            |
+------------------------------+--------------------------------+--------------------------------------+

Both routes are for closed-shell Hartree--Fock and Kohn--Sham calculations.

Symmetric definition
    The occupied--occupied coefficients are :math:`U_{ji} = -\tfrac{1}{2} S^{B}_{ji}`,
    with the first derivative of the overlap matrix of the gauge-including
    orbitals. This is the definition of Nasibullin *et al.*, Chem. Sci. 16,
    8040 (2025). It needs only the density matrices and the orbitals, so it
    is the one that can be used with TURBOMOLE files.

Canonical definition
    The first-order orbitals are those of the perturbed canonical orbitals,
    :math:`U_{ji} = (F^{B}_{ji} - \varepsilon_i S^{B}_{ji})/(\varepsilon_i - \varepsilon_j)`.
    This needs the first-order Fock matrix, which PySCF provides and the
    TURBOMOLE files do not contain. The expression diverges for degenerate
    orbitals and gives very large, mutually cancelling currents for nearly
    degenerate ones. ``pyscf2gimic.py`` therefore checks the orbital
    energies before it writes anything: when a group is separated from an
    occupied orbital that is closer in energy than ``--energy-window``
    (0.05 hartree by default) to one of its members and coupled to it by
    the field, the script lists the pairs and stops without output. Orbitals
    of such a pair have to be in the same group, where the choice of
    definition cancels. The two definitions are never mixed in one export.
    The check covers all three directions of the field, because the files
    hold the densities for all three; a grouping can therefore be refused
    because of a field direction that is not used afterwards.

The definitions differ in which groups of orbitals have a meaningful
current strength. The current of a single orbital, or of a group of
orbitals, is in general not free of sources, so its strength depends on the
position of the integration plane. It is free of the sources of the
occupied--occupied part only when the group is *closed*: no orbital of the
group is tied by the field to an occupied orbital outside the group. With
the symmetric definition two occupied orbitals are tied when the field
couples them by symmetry. In a planar molecule in a perpendicular field the
sets of all sigma and of all pi orbitals are closed. Core and valence
orbitals of the same symmetry are not, and neither is a single member of a
degenerate set. With the canonical definition every group that passes the
orbital-energy check is closed, so that core and valence orbitals can be
separated.
Benzene (B3LYP/def2-TZVP) in a perpendicular field shows the difference:
the strength of the six core orbitals is between 7.5 and 0.1 nA/T, depending
on the plane, with the symmetric definition, and 0.05 nA/T or less in every
plane with the canonical one.

``pyscf2gimic.py`` prints for every group and field direction whether the
group is closed, and otherwise the orbitals it is tied to. For groups that
are not closed, average the strength over the orientation of the plane with
``calc=scangrid``, and keep in mind that the average depends on the rotation
axis and on the range of angles.

ScanGrid section
~~~~~~~~~~~~~~~~

If the **ScanGrid** section is in the input file and ``calc=scangrid`` is specified at the top, GIMIC will perform a
series of calculations at different integration plane positions, defined by specific keywords.
Currently, only rotation of the integration plane (``ScanGrid(rotation)``) is supported.
The rotation is performed around a vector defined by ``rotation_origin`` and ``rotation_axis``.

XDENS files are expected **only** in subdirectories inside the folder defined by ``xdenses_path``. Exactly two out of the
three parameters ``max_angle``, ``step``, and ``nsteps`` must be specified. Optionally, scanning can also be performed
on the total (non-decomposed) densities via ``add_total_to_scan``.

After the scan, average values per group are printed to stdout, and ``*_scan.dat`` files are generated containing current
dependencies (dia, para, total).

Because the contribution of orbitals to the magnetically induced ring current in general depends on the orientation
of the integration plane (see the previous section for the groups for which it does not), spatial averaging via
rotation is needed. Thus, ``ScanGrid`` calculations combined with density decomposition are required for evaluating
orbital contributions to the MIRC strength of such groups.

The scan turns the integration plane of the ``Grid`` section about the Cartesian axis ``rotation_axis`` through
``rotation_origin``, starting from the plane as it is defined there, including a ``rotation`` given in the ``Grid``
section. The angles run from 0 in steps of ``step``; with ``step`` and ``max_angle`` the last angle is the largest
multiple of ``step`` that does not exceed ``max_angle``. Giving all three of ``max_angle``, ``step`` and ``nsteps``
is an error.

max_angle
    Maximal angle of rotation in degrees.

step
    Rotation step in degrees.

nsteps
    Number of steps

rotation_origin=[0.0, 0.0, 0.0]
    Rotation vector origin

rotation_axis='Z'
    Rotation axis: 'X', 'Y' or 'Z'.

xdenses_path="XDENSes"
    Path to XDENS folders (must exist, even if empty)

add_total_to_scan=on
    include total XDENS in scan

Advanced section
-----------------

The keywords are given in the section:

::

    Advanced {
       ...
    }

The available keywords are:

vti_format=binary
    Format of the ".vti" files for ParaView: ``binary`` (the default) or
    ``ascii``. Binary files are several times smaller and load much faster;
    they hold single precision numbers (about seven digits), text files six
    digits. Use ``ascii`` only if the files have to be readable as text; to
    get the numbers of a binary file as a table, use ``vti2csv``
    (see :doc:`output`).

vtu_format=binary
    Format of the ".vtu" files (``jvec.vtu``, ``divj.vtu``, ``edens.vtu``, ``sigma_<N>.vtu``,
    ``intchi.vtu``): ``binary`` (the default) or ``ascii``. As for the
    ".vti" files, binary files are several times smaller and hold single
    precision numbers.

lip_order=5
    Polynomial order of the Lagrange Interpolation Polynomials.
    If a calculation has been preformed on a even spaced grid, generate a
    grid suitable for Gaussian integration by doing Lagrange interpolation


divj_step=1.0e-3
    Step length in bohr of the finite differences used by ``calc=divj``.

spherical=off
    Use spherical cartesians (i.e. 5d/7f/10g…). This is usually handled
    automagically. Experts only.

diamag=on
    For testing only, and refused unless ``testing=diamag`` is given.
    ``off`` leaves out the diamagnetic term of the current
    density, :math:`-\frac{1}{2}\rho(\mathbf{r})\,\mathbf{B}\times\mathbf{r}`
    with :math:`\mathbf{r}` measured from the origin of the ``MOL``
    coordinates. See ``paramag``.

paramag=on
    For testing only, and refused unless ``testing=paramag`` is given.
    ``off`` leaves out everything but the diamagnetic term:
    the term of the perturbed densities and, with GIAOs, the terms of the
    field-dependent basis functions.

    The split into the two terms is a choice of gauge, not a physical
    property: it depends on where the molecule lies in the coordinate system,
    and only the sum does not. A current density, a current strength or a
    shielding obtained with one of the terms switched off changes when the
    molecule is moved and must not be reported as a diamagnetic or
    paramagnetic contribution. GIMIC stops unless the input names the switch
    in ``testing``, and ends such a run with the message ``Your results are
    questionable``. The
    switches are there to check an interface to a new program term by term
    and to find sign errors. The paramagnetic parts that are defined by an
    experiment, those of the rotational g tensor (origin at the centre of
    mass) and of the spin-rotation tensors (origin at the nucleus), are
    calculated by ``Properties.rotational_g`` and
    ``Properties.spin_rotation`` without these switches, see
    :doc:`rotational`.

GIAO=on
    Whether the perturbed densities in ``XDENS`` were calculated with
    gauge-including atomic orbitals (GIAOs, London orbitals). The interfaces
    described in this manual are meant for such densities, so leave this
    ``on``. With ``off`` GIMIC
    leaves out the terms of the field-dependent basis functions. That is
    right only for perturbed densities from a calculation with a common gauge
    origin at the origin of the ``MOL`` coordinates; the current density then
    depends on that origin and is far from divergence free in ordinary basis
    sets. With GIAO densities ``off`` gives a wrong current density that
    looks like any other, and GIMIC cannot tell from ``XDENS`` how the
    densities were made. ``GIAO=off`` is therefore refused unless
    ``testing=giao`` is given. With ``nucleus`` there are no such terms and
    nothing is refused.

testing
    The switches that give results for tests of the code only stop the run
    with an explanation. To run one all the same, name it here:

    * ``diamag``: ``diamag=off``
    * ``paramag``: ``paramag=off``
    * ``giao``: ``GIAO=off`` with an ordinary ``XDENS``
    * ``common_origin``: a density in ``xdens4c``, ``xdens2c`` or ``xdensff``
      for a common gauge origin (see ``allow_common_origin``)

    For example::

       Advanced {
           diamag=off
           testing=diamag
       }

    Several names go in quotes, separated by commas:
    ``testing="giao, diamag"``. A name that the run does not use stops it
    too, so that a permission does not stay in an input that was copied for
    another purpose. GIMIC prints a warning for each switch that was allowed.
    Default: empty.

check_electrons=on
    Compute the number of electrons in the density, tr(DS), at start-up and
    stop if it is not a whole number. That happens when the basis set in the
    ``MOL`` file does not match the density, for example when the
    contractions of an atom are not grouped by angular momentum
    (see :ref:`basis-check`). With ``off`` GIMIC only warns.

allow_common_origin=off
    GIMIC stops when the density in ``xdens4c``, ``xdens2c`` or ``xdensff`` is
    for a common gauge origin instead of London orbitals (GIAOs). The current
    of such a density depends on the origin and is far from divergence free in
    ordinary basis sets, so integrated current strengths depend on where the
    plane is and can have the wrong size and sign, while the output looks like
    any other. ``on`` runs the calculation all the same, with a warning; this
    is meant for tests of the code against other programs. The same as
    ``testing=common_origin``, which names what is allowed; see ``testing``.

screening=on
    Use screening to speed up calculations

screen\_thrs=1.d-8
    Screening threshold

Divergence of the current density
-----------------------------------

With ``calc=divj`` the divergence of the current density (the current
leakage) is calculated in every point of the grid. All grids can be used:
evenly spaced base and bond grids as well as a list of points read from
a file with ``Grid(file)``. For example:

::

    calc=divj

    Grid(file) {
      file=points.grd
    }

    Advanced {
      divj_step=1.0e-3
    }

The divergence is obtained with central differences. For each grid point
**r** the current density is calculated in the six points displaced by
:math:`\pm h` along the Cartesian axes, and

.. math::

   \nabla \cdot \mathbf{J}(\mathbf{r}) \approx \sum_{a=x,y,z}
   \frac{J_a(\mathbf{r} + h\mathbf{e}_a) - J_a(\mathbf{r} - h\mathbf{e}_a)}{2h}

The step *h* is set with ``divj_step`` in the Advanced section. The points of
the stencil are generated around each grid point separately, so the accuracy
does not depend on the spacing or the regularity of the grid, and a calculation
costs six times as much as a ``calc=cdens`` calculation on the same grid. The
error of the central difference is proportional to :math:`h^2`. It is largest
close to the nuclei; repeat the calculation with a different step to check it.

The results are in atomic units and are written to ``divj.txt``, ``divj.vti``
and ``divj.vtu``, see the description of the generated files. The largest
absolute value, its position and the root mean square over the grid are
printed in the output.

The divergence vanishes for the exact current density. With finite basis
sets it does not, and its magnitude shows where and how much charge
conservation is violated.

Vorticity and Q criterion
~~~~~~~~~~~~~~~~~~~~~~~~~

The six displaced points give all nine derivatives
:math:`G_{ac} = \partial J_a / \partial x_c`, not only the three that make up
the divergence. With ``vorticity=on`` in the Essential section a
``calc=divj`` calculation also writes, at no extra cost:

* the vorticity :math:`\boldsymbol{\omega} = \nabla \times \mathbf{J}`;
* its component along the unit vector of the magnetic field,
  :math:`\boldsymbol{\omega} \cdot \hat{\mathbf{B}}`;
* the Q criterion

  .. math::

     Q = \tfrac{1}{2}\left(\lVert \mathbf{W} \rVert^2 - \lVert \mathbf{S} \rVert^2\right)
       = -\tfrac{1}{2} \sum_{a,c} G_{ac} G_{ca},

  where :math:`\mathbf{S}` and :math:`\mathbf{W}` are the symmetric and the
  antisymmetric parts of :math:`\mathbf{G}`. Q is positive where rotation
  dominates over strain, that is, inside vortices.

::

    calc=divj

    Essential {
      vorticity=on
    }

The quantities are the same as those of ParaView's Gradient filter
("Compute Vorticity", "Compute QCriterion"), but the derivatives come from
the current density itself instead of from neighbouring grid points, so they
do not depend on the grid spacing.

The sign of :math:`\boldsymbol{\omega} \cdot \hat{\mathbf{B}}` does not change
when the field is reversed. Around a vortex core it is positive for a
diatropic and negative for a paratropic vortex. On a plane 1 bohr above
benzene it is negative in the paratropic region at the centre of the ring and
positive above the C–C bonds. It is not a tropicity, however. The vorticity
changes sign in the outer part of any vortex whose current falls off faster
than 1/r, and it is non-zero in shear flow. Above benzene it is negative
between 3.5 and 4.5 bohr from the axis on the line through the bond midpoints, where the current is diatropic and Q
is positive. For the tropicity use ``tropicity=on`` (see below), which
follows the streamlines.

Electron density
-----------------

With ``calc=edens`` the electron density of the unperturbed density matrix in
the density file,

.. math::

   \rho(\mathbf{r}) = \sum_{\mu\nu} D_{\mu\nu}\,
   \chi_\mu(\mathbf{r})\,\chi_\nu(\mathbf{r}),

is calculated in every point of the grid, in electrons per bohr³. The basis
functions are those of the current density calculation, so the density is the
one that the currents come from. No magnetic field is needed: ``magnet`` and
``magnet_axis`` can be left out. All grids can be used, for example an evenly
spaced box for isosurfaces in ParaView::

   calc=edens

   Grid(base) {
       type=even
       origin=[-8.0, -8.0, -5.0]
       ivec=[1.0, 0.0, 0.0]
       jvec=[0.0, 1.0, 0.0]
       lengths=[16.0, 16.0, 10.0]
       spacing=[0.1, 0.1, 0.1]
   }

The density is written to ``edens.txt``, ``edens.vti`` (evenly spaced grids)
and ``edens.vtu`` (grids read from a file and Gauss grids, if the mesh
``grid.1.ele`` is there), see the description of the generated files. For
open shells the alpha, beta and spin (alpha − beta) densities are written as
well.

On a three-dimensional grid the density is also integrated, and the number of
electrons inside the grid is printed next to tr(DS), the number of electrons
in the density. Gauss and Lobatto grids use their quadrature weights, evenly
spaced grids the trapezoidal rule, and a grid read from a file the weights in
``grid_w.grd`` if that file is in the directory (the grids made by
``gimic-prepare --mode shielding``). The density has cusps at the nuclei,
which a box grid resolves only with a very fine spacing: for benzene a Gauss
grid with 0.2 bohr spacing gives 41.9 electrons, while the molecular grid of
``gimic-prepare --mode shielding`` gives 42.0000. Use the count on a box grid
as a rough check only.

Section: Essential
----------------------

The section contains some more specific keywords. 

ACID calculations
~~~~~~~~~~~~~~~~~~~~
ACID calculations can be defined by setting the calculation type to 
``calc=cdens`` and the grid to type base: ``Grid(base) {...}``

acid=on
    Turn on/off ACID calculation. It can only be done in current-density 
    calculations with the ``calc=cdens`` keyword and the respective grid. 

.. _tensor-parts:

Lorentz force density and trace
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
The current density tensor
:math:`\mathcal{J}_{\gamma\alpha} = \partial J_\gamma / \partial B_\alpha`
(component :math:`\gamma` of the current density for a field along
:math:`\alpha`) has nine components. They form three parts that do not mix
when the molecule is rotated, and each gives a quantity that depends
neither on the direction of the field nor on an origin:

==============================  ==========  ================================
part                            components  quantity
==============================  ==========  ================================
trace                           1           ``trace=on``
antisymmetric part              3           ``lorentz=on``
symmetric part without trace    5           ``acid=on`` (its magnitude)
==============================  ==========  ================================

lorentz=off
    With ``calc=cdens``: write the isotropically averaged Lorentz force
    density of G. Monaco and R. Zanasi, *J. Chem. Phys.* **153**, 104114
    (2020). The current density induced by the field feels the force
    density :math:`\mathbf{J}\times\mathbf{B}`. Its average over all
    orientations of the field, for a freely tumbling molecule, is

    .. math::

       \langle F_\alpha \rangle = \frac{B^2}{12}\,
       \epsilon_{\alpha\beta\gamma}\, \mathcal{J}_{\beta\gamma}

    GIMIC writes :math:`\mathbf{f} = \langle\mathbf{F}\rangle / B^2` in
    atomic units, with :math:`\mathcal{J}` the tensor of the electric
    current density (GIMIC's tensor with the opposite sign, as for the
    magnetizability). The prefactor is such that

    .. math::

       \xi_\mathrm{iso} = 2 \int (\mathbf{r} - \mathbf{r}_0) \cdot
       \mathbf{f}\; d^3r

    is the isotropic magnetizability for any origin :math:`\mathbf{r}_0`.
    The integrand is the magnetizability density, which depends on
    :math:`\mathbf{r}_0` (see :ref:`the note on the origin
    <magnetizability-density-origin>`), whereas :math:`\mathbf{f}` does
    not. The isotropic shielding density of a nucleus is the same vector
    field projected on the Biot-Savart factor of that nucleus. In a
    closed-shell atom :math:`\mathbf{f} = -\rho\,\mathbf{r}/12` and
    points to the nucleus. The critical points of the field, where
    :math:`\mathbf{f} = 0`, are analysed like those of the gradient of the
    electron density by M. Orza, F. F. Summa, R. Zanasi and G. Monaco,
    *Molecules* **29**, 4502 (2024); ``calc=lorentz`` finds them (see
    :ref:`lorentz-critical-points`).

    With ``calc=divj``: write the divergence of :math:`\mathbf{f}`
    (called DIAL in the papers above) from the same six displaced points as
    the divergence of the current density. It is negative where the local
    contribution to the magnetizability is diamagnetic and positive where
    it is paramagnetic; in a closed-shell atom it is :math:`-\rho/4`. It is
    equal to :math:`-\frac{1}{12}` times the sum over the field directions
    x, y and z of the component of the vorticity along the field.

trace=off
    With ``calc=cdens``: write a third of the trace of the tensor,
    :math:`\frac{1}{3}(\mathcal{J}_{xx} + \mathcal{J}_{yy} +
    \mathcal{J}_{zz})`, in atomic units and with the sign of the current
    density that GIMIC writes. It is the average over all orientations of
    the field of the component of the current density along the field (P.
    Lazzeretti, *J. Chem. Phys.* **148**, 134109 (2018)). The current
    density is a polar vector and the magnetic field an axial one, so the
    trace changes sign under a reflection: it is zero on every mirror plane
    of the molecule and in a closed-shell atom, and it has opposite signs
    in the two enantiomers of a chiral molecule. It does not contribute to
    the magnetizability or to the shieldings.

Both keywords are for closed-shell and open-shell (total current)
calculations in a uniform field. They are ignored with ``nucleus`` and
refused with a finite-field density (``xdensff``), where the tensor is not
available. The output files are listed in :doc:`output`. On a grid read
from a file, and on Gauss grids, the fields are also written on the
tetrahedral mesh ``grid.1.ele`` when that file is there (``lorentz.vtu``,
``jtrace.vtu``, ``dial.vtu``), like ``jvec.vtu``;
``gimic-prepare --mode shielding --lorentz --tensor-trace`` makes the grid
and the mesh (see :doc:`scripts`).

.. _lorentz-critical-points:

Critical points of the Lorentz force density
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
``calc=lorentz`` searches for the points where the isotropically averaged
Lorentz force density :math:`\mathbf{f}` vanishes and classifies them. The
field depends neither on the direction of the magnetic field nor on an
origin, so the calculation needs no ``magnet`` and no grid::

    calc=lorentz
    basis="MOL"
    xdens="XDENS"

    Lorentz {
    }

A critical point is classified by the eigenvalues of the Jacobian
:math:`\partial f_\alpha / \partial x_\beta` as (rank, signature), as in
the topology of the electron density: (3,-3) is an attractor, on which the
field lines end (in every atom there is one close to the nucleus, and
others lie in bonds), (3,+3) a repeller, and (3,-1) and (3,+1) are saddles.
The trace of the Jacobian is the divergence of the field (DIAL): negative,
diamagnetic, at attractors and positive, paramagnetic, at repellers.

GIMIC evaluates :math:`\mathbf{f}` on a grid in a box around the nuclei
and starts Newton's method from every nucleus, from every cell of the grid
in whose corners each component of the field takes both signs, and from
every grid point where the field is weaker than at all its neighbours. The
Jacobian comes from central differences. The run is parallelised with
OpenMP and takes seconds for a small molecule.

Section: Lorentz
    margin=4.0
        The box reaches this far beyond the outermost nuclei (bohr).

    spacing=0.1
        Spacing of the grid of starting points (bohr). The time grows with
        the third power of its inverse. With 0.2 some critical points of
        ethyne and ethene are missed; a triple bond may need 0.05.

    rho_min=1.0e-3
        Critical points where the electron density is below this value
        (atomic units) are left out. Far from the molecule the field is
        tiny, and zeros found there come and go with the basis set.

The points are printed and written to ``lorentz_cp.txt`` (type,
coordinates in bohr, the nearest atom and its distance, the electron
density, the divergence and the eigenvalues; a ``c`` after the type marks a
complex pair of eigenvalues) and to ``lorentz_cp.vtp`` for ParaView (point
arrays ``signature``, ``rank``, ``negative``, ``focus``, ``rho``,
``div_f``), with the molecule in ``mol-bohr.cml``. The file ends with the
number of points of each kind, :math:`n_3, n_2, n_1, n_0` for 3, 2, 1 and 0
negative eigenvalues, and the alternating sum
:math:`-n_3 + n_2 - n_1 + n_0`, which Orza *et al.* find to be -1 for
molecules without a ring and +1 for monocyclic ones. A different value
means that points are missing: lower ``spacing``, or look at ``rho_min``.
GIMIC reproduces the counts of their Table 1 for LiH, methane, ethyne,
ethene (BHandHLYP/aug-pc-2) and benzene. The set of critical points
depends on the basis set, as the authors note.

``calc=lorentz`` is not available with ``nucleus`` or a finite-field
density.

Modulus of the current density
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Calculate the mod(J) integral, this is useful to verify that the actual
integration grid is sensible in “tricky” molecules.

jmod=off
    Unless necessary, it should be turned off to save computational time.

Shieldings and magnetizability
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
prop=off
    With ``prop=on`` a ``calc=cdens`` calculation on a grid read from a file
    integrates the current density to the nuclear magnetic shieldings and
    the magnetizability. ``gimic-prepare --mode shielding`` writes the grid
    and the input (see :doc:`scripts`). The grid is a molecular integration
    grid of numgrid: besides the points (``Grid(file) { file=gridfile.grd }``)
    GIMIC reads, from the directory of the run, the integration weights
    ``grid_w.grd``, the number of points of each atom ``nelpts.info`` and
    the nuclei ``coord.au``. If one of them is missing, or if their numbers
    of points or atoms do not agree, GIMIC stops with a message before
    anything is computed. If the mesh ``grid.1.ele`` is there too, the
    integrands are written as ".vtu" files (see :doc:`output`).

What is computed with ``prop=on`` is chosen in the section::

   Properties {
      ...
   }

shielding=on
    Compute the shieldings.

magnetizability=on
    Compute the magnetizability. Its density and its positive, negative and
    atomic contributions depend on the origin of the coordinates in ``MOL``,
    see :ref:`the note on the origin <magnetizability-density-origin>`.

anapole=off
    Compute the anapole magnetizability (see :doc:`anapole`).

anapole_origin=[x, y, z]
    The origin for the anapole magnetizability, in bohr. Without the
    keyword: the centre of the nuclei.

rotational_g=off
    Compute the rotational g tensor (see :doc:`rotational`).

spin_rotation=off
    Compute the nuclear spin-rotation tensors of the nuclei chosen with
    ``nuclei`` (see :doc:`rotational`).

isotope_masses=[m1, m2, ...]
    For the rotational properties: the isotope mass of each atom in u, in
    the order of the basis-set file; 0 takes the most abundant isotope.

nuclear_g=[g1, g2, ...]
    For the spin-rotation tensors and the hyperfine couplings: the nuclear
    g factor of each atom; 0 takes that of the usual NMR isotope of the
    element.

hyperfine=off
    Open shells only (``openshell=true``): compute the hyperfine coupling
    tensors (Fermi contact and spin-dipole part) of the nuclei chosen with
    ``nuclei`` and the spin part of their shieldings from the spin density,
    and write ``hfc_<N>.vtu`` (see :doc:`hyperfine`). For every pair of
    these nuclei the spin-spin coupling through the electron spin is
    printed as well (see :doc:`nuclear-moment`, "Coupling through the
    electron spin").

temperature=298.15
    The temperature in K for the spin part of the shieldings and of the
    spin-spin couplings (through the electron spin), and for the
    thermal average of the current of open-shell ``XDENS4C`` files.

gtensor=off
    Open shells only: compute the EPR g tensor from the spin current and
    write its density to ``gshift.vtu`` (see :doc:`gtensor`). With
    ``hyperfine=on`` the spin part of the shieldings is also given with
    this g tensor.

so_effective_charges=on
    For ``gtensor``: effective nuclear charges (H to Ar) in the
    one-electron spin-orbit operator, which stand in for the two-electron
    terms. ``off``: the nuclear charges.

so_charges=[z1, z2, ...]
    For ``gtensor``: the charge of each atom in the spin-orbit operator; 0
    takes the default.

rotational_density=tensor
    What ``rotg.vtu`` and ``nsr_<N>.vtu`` contain. ``tensor``: the densities
    of the electronic part of g and of the spin-rotation tensors.
    ``electronic``: the same integrands without the inertia tensor and the
    nuclear factors, i.e. the densities of
    :math:`\xi - \xi_\mathrm{dia}` (a.u.) and
    :math:`\sigma - \sigma_\mathrm{dia}` (ppm), see :doc:`rotational`.
    The printed tensors are the same in both cases.

nuclei=[1, 7]
    The nuclei whose shieldings are computed, as atom numbers in the order
    of the basis-set file. Without the keyword: all nuclei. The choice
    shortens the output and the number of ".vtu" files, but hardly the run
    time, which goes into the current density on the grid. The
    contributions printed for each nucleus still list all atoms: they say
    from which atom's grid points the shielding comes.

Vorticity
~~~~~~~~~
vorticity=off
    With ``calc=divj``: also write the vorticity, its component along the
    magnetic field and the Q criterion, see "Vorticity and Q criterion"
    above. Ignored with a warning for other kinds of calculation.

Electron velocity
~~~~~~~~~~~~~~~~~
velocity=off
    With ``calc=cdens``: also write the velocity field of the electrons,

    .. math::

       \mathbf{v}(\mathbf{r}) = \frac{\mathbf{J}(\mathbf{r})}{\rho(\mathbf{r})},

    the current density divided by the electron density of the unperturbed
    molecule. This is the mean velocity of the electrons to first order in
    the magnetic field, in m/s per tesla. In GIMIC's sign convention
    :math:`\mathbf{J}` points the way the electrons move, so no sign is
    changed. With GIAOs the velocity does not depend on the gauge origin.

    In a closed-shell atom the current is purely diamagnetic,
    :math:`\mathbf{J} = \tfrac{1}{2} \rho\, \mathbf{B} \times \mathbf{r}` in
    atomic units, and the density cancels:
    :math:`\mathbf{v} = \tfrac{1}{2} \mathbf{B} \times \mathbf{r}`, a rigid
    rotation about the field with the Larmor frequency
    :math:`\omega_L = eB/2m_e` (8.79·10\ :sup:`10` rad/s per tesla, or
    4.65 m/s per tesla for each bohr of distance from the axis). The speed
    therefore grows with the distance from the centre of every vortex and
    says little by itself. What is characteristic of a molecule is the
    deviation from that rotation, which is written as the local angular
    velocity about the field in units of the Larmor frequency,

    .. math::

       \Omega(\mathbf{r}) = \frac{(\nabla \times \mathbf{v}) \cdot \mathbf{B}}{B^2}.

    :math:`\Omega = 1` where the electrons rotate as in a free atom,
    :math:`\Omega > 1` where they circulate faster, and :math:`\Omega < 0`
    where they circulate in the paratropic sense. Like the vorticity of the
    current density, :math:`\Omega` is a local quantity and not a tropicity:
    it also responds to shear.

    The curl is taken by central differences around every grid point with
    the step ``Advanced.divj_step``, as for ``calc=divj``, so it does not
    depend on the grid spacing. The current density and the density are
    evaluated in seven points per grid point, on the CPU, which takes about
    seven times as long as the current density itself.

    The files are listed in :doc:`output`. For open-shell molecules the
    total current and the total density are used. Not available with
    ``xdens4c``, ``xdens2c`` or ``xdensff``. Ignored with a warning for other kinds of calculation.

    Where the density is small the velocity is the ratio of two small
    numbers and is determined by the most diffuse basis functions. Check
    the outer regions with a basis set that has diffuse functions before
    interpreting them.

velocity_cutoff=1.0e-4
    In the Advanced section: the electron density, in electrons per
    bohr\ :sup:`3`, below which the velocity and :math:`\Omega` are set to
    zero.

Tropicity by streamline tracing
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
The tropicity is a non-local property of the current density: it is the sense
in which the streamline through a point circulates around the magnetic field.
With this keyword GIMIC follows the streamline through every grid point until
it has made one turn and labels the point diatropic, paratropic or undefined.
The current density is evaluated analytically along the streamline, so the
result does not depend on the spacing of the grid.

tropicity=off
    Assign the tropicity of every grid point by following its streamline.

    With ``calc=cdens`` on an even grid, four more files are written:
    ``jvec_dia.vti``, ``jvec_para.vti`` and ``jvec_undef.vti`` hold the
    diatropic, paratropic and undefined parts of the current density (the
    vector is zero where a point does not belong to that part), and
    ``tropicity.vti`` holds the label itself (1 diatropic, -1 paratropic,
    0 undefined). The three parts add up to ``jvec.vti``.

    With ``calc=integral`` the integrated current strength is, in addition to
    the positive and negative contributions, split into its diatropic,
    paratropic and undefined parts. The three parts add up to the total
    current strength; the undefined part is the uncertainty of the split.
    For a current profile (``slice_thickness`` in the grid section) the split
    of every slice is written to ``tropicity_profile.dat``; see the chapter
    on the scripts.

The split of the current strength converges more slowly with the number of
quadrature points than the total current strength does, because the diatropic
and paratropic parts end abruptly where the two kinds of streamlines meet.
For benzene the two parts change by a few tenths of nA/T between the default
grid and a converged one, while the total is already converged. Increase
``grid_points`` (or reduce ``spacing``) until the split is stable.

A streamline is left undefined when it does not make a full turn within the
maximum path length, when it runs into a point where the current density
vanishes or gets stuck next to one (at the centre of a vortex, for example), or
when it circulates in a plane that contains the magnetic field.

Following streamlines is much more expensive than calculating the current
density itself: expect of the order of a thousand evaluations of the current
density for every streamline. A GPU shortens this a lot: a CUDA build follows
the streamlines on the GPU, see the GPU section of the installation chapter.

With ``calc=cdens`` not every grid point is followed. A streamline that has
been classified gives its label to the grid points it passes within a given
distance (``capture`` below), and only the points that are left are followed
themselves. On a three-dimensional grid of benzene with a spacing of 0.4 bohr
this is ten times faster than following every point, and 1.2 % of the grid
points get another label than they would on their own. These lie at the
borders between diatropic and paratropic regions, where a point and the
streamline next to it can belong to different vortices. Set ``capture=0`` to
follow every grid point. The integration (``calc=integral``) always follows
every quadrature point.

The error of the capture depends on the molecule and on the spacing. For a
molecule of 92 boron atoms and a spacing of 0.5 bohr, 8 % of the grid points
got another label than with ``capture=0``. Which points these are is also
sensitive to rounding: a CPU and a GPU run of that molecule differed in 1.2 %
of the labels with ``capture=0.5``, and with ``capture=0`` only in 26 of
232 000 points, where the current was below 1e-7 au.

Limitations:

* closed-shell systems only. For open-shell systems (``openshell=true``) the
  keyword is ignored with a warning;
* with ``calc=cdens`` the grid must be even (``type=even``). For Gauss grids
  and grids read from a file the split files are not written.

The optional section ``Tropicity`` tunes the streamline integration. The
defaults are meant to be safe.

max\_step=0.5
    Largest step along a streamline, in bohr. The step is chosen adaptively
    (Dormand-Prince Runge-Kutta) and is much shorter near the nuclei.

accuracy=1.d-5
    Error allowed in one step, in bohr.

tolerance=0.1
    A streamline is closed when it returns to within this distance of its
    starting point, in bohr.

max\_length=100.0
    Path length after which a streamline that has not made a full turn is
    given up, in bohr.

capture=0.5
    Only for ``calc=cdens``: a grid point within this distance of a
    classified streamline, in units of the grid spacing, takes the label of
    that streamline. Smaller values are more accurate and slower; 0 follows
    every grid point.

Current-density calculations
------------------------------

Current density calculations are specified using the keyword ``calc = cdens``. 

ACID calculations can be performed in the current-density cal

acid=on
    Turn on/off ACID calculation

The produced files can be visualised in ParaView:

* ``acid.vti``: contains information about ACID function as VTK file compatible with ParaView
* ``jvec.vti``: contains information about the current density vector function as VTK file compatible with ParaView
* ``jmod.vti``: contains the signed modulus of the current density vector function and can be visualized via two isosurfaces in ParaView

Calculate the mod(J) integral, this is useful to verify that the actual
integration grid is sensible in “tricky” molecules.

Integration of the current strength
-------------------------------------
The calculation type has to be set to ``calc=integral`` and the grid to type bond. 
``Grid(bond) {...}``


