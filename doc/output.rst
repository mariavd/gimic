

Description of generated files
==============================

Note "file.txt" means text file format and "file.vti" stands for VTK file format, which is compatible with ParaView. The text files start with a given grid point (x,y,z) followed by either information about the modulus of the current density f(x,y,z) or the components of the current density vector Jx,Jy,Jz.

The ".vti" files are binary, which keeps them small and quick to load in
ParaView. They cannot be read as text; use ``vti2csv`` (see below) to get the
numbers as a table, or set ``vti_format=ascii`` in the Advanced section of the
input to have GIMIC write them as text.

* ``MOL``: contains molecular coordinates and basis functions, needed as input file for a gimic calculation
* ``XDENS``: contains information about the AO density and first order perturbed AO density, needed as input for a gimic calculation
* ``gimic.inp``: gimic input file, here either the cubic grid or a grid across a bond is specified, needed as input information for a gimic calculation
* ``gimic.out``: gimic output file, contains information about the integrated current strength susceptibility
* ``grid.xyz``: contains molecular coordinates in Ångstrøm and cube points (8) or integration plane corner points (4)
* ``current_profile.dat``: with ``slice_thickness`` in the grid section: the current through each slice of the integration plane, one line per slice from the start of the integration: distance (bohr), net, positive and negative contribution (nA/T)
* ``vertical_profile.dat``: the same for the slices along the height of the plane, when the height is sliced
* ``profile_points.dat``: maxima and minima of the net, positive and negative current per bohr along the profile, the zero crossings of the net current and the current integrated between them, and the blobs of the positive and the negative contribution with their boundaries, peaks and integrated currents
* ``profile.dat``: the same with the geometry of the plane, the slice centres in space, the slices along the height if any, and the current per unit length at every quadrature node
* ``squares_profile.dat``: when both axes are sliced, the net current through each rectangle as a matrix and as a list with coordinates
* ``mol.xyz``: contains molecular coordinates in Ångstrøm

closed-shell calculation:

* ``acid.vti``: contains information about ACID function 
* ``jvec.vti``: contains information about the current density vector function 
* ``jmod.txt``: contains a grid point and the modulus of the current density vector function, x,y,z, f_mod(x,y,z)
* ``jmod.vti``: contains the signed modulus of the current density vector function 

With ``lorentz=on`` and ``trace=on`` (Essential section), see :ref:`tensor-parts`:

* ``lorentz.txt``: one line per grid point: x,y,z in bohr and the three components of the isotropically averaged Lorentz force density per B², in atomic units
* ``lorentz.vti``: the same vector field, written for evenly spaced grids
* ``jtrace.txt``: one line per grid point: x,y,z in bohr and a third of the trace of the current density tensor, in atomic units
* ``jtrace.vti``: the same, written for evenly spaced grids
* ``lorentz.vtu``, ``jtrace.vtu``: the same two fields on the tetrahedral mesh ``grid.1.ele``, written for grids read from a file and for Gauss grids if that file is present

With ``velocity=on`` (Essential section), see :doc:`input`:

* ``velocity.txt``: one line per grid point: x,y,z in bohr, the electron velocity v_x, v_y, v_z in m/s per tesla, the local angular velocity about the magnetic field in units of the Larmor frequency, and the electron density in electrons per bohr³
* ``velocity.vti``: the velocity vector (array ``vectors``, m/s per tesla), written for evenly spaced grids
* ``velocity_rotation.vti``: the local angular velocity about the magnetic field in units of the Larmor frequency (1 in a closed-shell atom)
* ``velocity_edens.vti``: the electron density on the same grid, for thresholds and isosurfaces in ParaView
* ``velocity.vtu``, ``velocity_rotation.vtu``, ``velocity_edens.vtu``: the same on the tetrahedral mesh ``grid.1.ele``, written for grids read from a file and for Gauss grids if that file is present

divergence calculation (``calc=divj``):

* ``divj.txt``: one line per grid point, in the order of the grid points: x,y,z in bohr and the divergence of the current density in atomic units
* ``divj.vti``: the divergence of the current density, written for evenly spaced grids
* ``divj.vtu``: the divergence of the current density on the tetrahedral mesh ``grid.1.ele``, written for grids read from a file and for Gauss grids if that file is present

With ``lorentz=on`` (Essential section), see :ref:`tensor-parts`:

* ``dial.txt``: one line per grid point: x,y,z in bohr and the divergence of the isotropically averaged Lorentz force density per B², in atomic units
* ``dial.vti``: the same, written for evenly spaced grids
* ``dial.vtu``: the same on the tetrahedral mesh ``grid.1.ele``, written for grids read from a file and for Gauss grids if that file is present

With ``vorticity=on`` (Essential section):

* ``vorticity.txt``: one line per grid point: x,y,z in bohr, the vorticity (curl J) w_x, w_y, w_z, its component along the unit vector of the magnetic field and the Q criterion, in atomic units
* ``vorticity.vti``: the vorticity vector, written for evenly spaced grids
* ``vorticity_b.vti``: the component of the vorticity along the magnetic field, written for evenly spaced grids
* ``qcriterion.vti``: the Q criterion, written for evenly spaced grids

For open-shell calculations the files ``divjalpha``, ``divjbeta`` and ``divjspindens`` are written in addition, and likewise ``vorticityalpha``, ``vorticity_balpha``, ``qcriterionalpha`` and so on.

field-integrated current (``calc=streamfunction``), see :doc:`streamfunction`:

* ``streamfunction.txt``: the directions of the field and of the two axes of the map, the positions of the nuclei on it and the size of the errors (lines that start with #), then one line per point: x, y in bohr, the stream function in nA/T (diatropic positive) and the two components of the current density integrated along the field in nA/T per bohr
* ``streamfunction.vts``: the same for ParaView, at its place in the coordinates of the molecule: arrays ``psi`` and ``K`` (always binary)

For open-shell calculations with ``XDENS`` the files ``streamfunctionalpha``, ``streamfunctionbeta`` and ``streamfunctionspindens`` (alpha − beta) are written in addition.

electron density (``calc=edens``):

* ``edens.txt``: one line per grid point, in the order of the grid points: x,y,z in bohr and the electron density in electrons per bohr³
* ``edens.vti``: the electron density, written for evenly spaced grids
* ``edens.vtu``: the electron density on the tetrahedral mesh ``grid.1.ele``, written for grids read from a file and for Gauss grids if that file is present

For open-shell calculations ``edens`` is the total density, and the files ``edensalpha``, ``edensbeta`` and ``edensspindens`` (alpha − beta) are written in addition.

shieldings and magnetizability (``prop=on``, see ``gimic-prepare --mode shielding``), if the mesh ``grid.1.ele`` is present:

* ``sigma_<N>.vtu``: for each chosen nucleus *N* (the atom number, not padded) the integrands of the diagonal elements of its shielding tensor, as the arrays ``sigma_xx``, ``sigma_yy`` and ``sigma_zz`` in ppm per bohr³. Their sum divided by 3 is the shielding density, the integrand of the shielding constant
* ``intchi.vtu``: the integrands of the diagonal elements of the magnetizability, as the arrays ``intchi_xx``, ``intchi_yy`` and ``intchi_zz`` in atomic units. Unlike the magnetizability itself they depend on the origin of the coordinates, see :ref:`the note on the origin <magnetizability-density-origin>`
* ``jvec.vtu``: the current density vector on the same mesh, array ``vectors``
* ``sscspin_<K>.vtu`` and ``sscspin_<L>_<K>.vtu`` (``nucleus=K`` with ``XDENS_NUC_SPIN``): the spin density that the moment of nucleus *K* induces through the contact interaction, array ``spin_fc`` (atomic units), and the integrands of the diagonal of the SD–FC coupling tensor at nucleus *L*, arrays ``sdfc_xx``, ``sdfc_yy`` and ``sdfc_zz``, and of the SD–SD tensor, arrays ``sd_xx``, ``sd_yy``, ``sd_zz`` and their mean ``sd`` (10\ :sup:`19` T\ :sup:`2` J\ :sup:`-1` per bohr\ :sup:`3`), see :doc:`nuclear-moment`
* ``hfc_<N>.vtu`` (open shells with ``hyperfine=on``): the spin density and the integrands of the diagonal of the dipolar hyperfine tensor of nucleus *N*, arrays ``spin_density``, ``hfc_dip_xx``, ``hfc_dip_yy`` and ``hfc_dip_zz`` (MHz per bohr\ :sup:`3`), see :doc:`hyperfine`
* ``gshift.vtu`` (open shells with ``gtensor=on``): the integrands of the diagonal of the spin-orbit part of the g shift, arrays ``gshift_xx``, ``gshift_yy`` and ``gshift_zz``, and of the mass correction, ``gshift_mc`` (ppm per bohr\ :sup:`3`), see :doc:`gtensor`

The ".vtu" files are binary unless ``vtu_format=ascii`` is set in the Advanced section. Earlier versions wrote four text files per nucleus (``sigma<N>.vtu`` with the sum, ``sigma_xx<N>.vtu``, ``sigma_yy<N>.vtu``, ``sigma_zz<N>.vtu``) and likewise four ``intchi`` files; the three components are now arrays of one file and the sum is left to ParaView. The per-nucleus files were later renamed from ``sigma<N>.vtu`` to ``sigma_<N>.vtu`` (and ``nsr_<N>.vtu`` for the spin-rotation densities), so that the atom number stands apart.

only for open-shell calculations:

* ``jmodalpha.txt``: contains the signed modulus of the alpha current density vector function 
* ``jmodalpha.vti``: contains the signed modulus of the alpha current density vector function 
* ``jmodbeta.txt``: contains the signed modulus of the beta current density vector function 
* ``jmodbeta.vti``: contains the signed modulus of the beta current density vector function 
* ``jmodspindens.txt``: contains the signed modulus of the difference (alpha - beta) current density vector function 
* ``jmodspindens.vti``: contains the signed modulus of the difference (alpha - beta) current density vector function 

* ``jvecalpha.vti``: contains information about the alpha current density vector function 
* ``jvecbeta.vti``: contains information about the beta current density vector function 
* ``jvecspindens.vti``: contains information about the difference (alpha - beta) current density vector function 

Getting the numbers out of a .vti file: vti2csv
------------------------------------------------

``vti2csv`` writes the data of a ".vti" file as a CSV table with one row per
grid point, which can be read by a spreadsheet, gnuplot or pandas::

   vti2csv jvec.vti              # writes jvec.csv
   vti2csv jvec.vti -o out.csv
   vti2csv jvec.vti -o -         # writes to standard output

The columns are ``x,y,z,jx,jy,jz`` for a file with vectors (``jvec.vti``) and
``x,y,z,value`` for a file with one number per point (``jmod.vti``,
``acid.vti``, ``divj.vti``, ``edens.vti``, ``tropicity.vti``). The coordinates are those of
the ".vti" file, in bohr, with x running fastest; the data are in the units of
the file. A ".vti" file describes a grid along the Cartesian axes, so the
coordinates are those of the grid points only if the basis vectors of the grid
point along x, y and z; for a rotated grid take the positions from the grid
definition instead (see the note in :doc:`visualization`). Both binary and text ".vti" files are read. The command needs only
Python and is installed next to ``gimic``.

A CSV file is several times larger than the binary ".vti" file, so convert
only the files you need as a table.
