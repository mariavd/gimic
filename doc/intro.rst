

Introduction
============

GIMIC calculates magnetically induced current densities in molecules with
gauge-including atomic orbitals. It does not do the quantum-chemical
calculation itself: it needs the density matrix and the three magnetically
perturbed density matrices in the atomic-orbital basis, which another program
computes in an NMR shielding calculation. These are the files ``MOL`` and
``XDENS``. They can be obtained from TURBOMOLE, PySCF, Gaussian, CFOUR, Q-Chem,
FermiONs++ and LSDalton; see :doc:`usage` for each program.

Where to start:

-  :doc:`installation` describes how to compile and install the program.

-  :doc:`quick-start` computes the ring current of benzene from the files in
   the ``examples`` directory.

-  :doc:`scripts` describes ``gimic-prepare``, the command that sets up, runs
   and plots the common calculations.

-  ``gimic --help`` lists the command line flags of ``gimic`` itself, and
   ``gimic-prepare --help`` those of ``gimic-prepare``.

What the program computes:

-  The current density in 2D or 3D, as vectors for ParaView
   (:doc:`visualization`), its (signed) modulus and the anisotropy of the
   induced current density (ACID)

-  The strength of the current through a plane in the molecule, and its
   profile along the plane (:doc:`scripts`, :doc:`grids`)

-  The split of the current into diatropic and paratropic parts by following
   the streamlines (keyword ``tropicity``, :doc:`input`)

-  The topology of the current density: stagnation graphs
   (:doc:`stagnation`) and the current integrated along the field
   (:doc:`streamfunction`)

-  Contributions of groups of orbitals to the current density
   (``DensityDecomposition``, :doc:`input`)

-  The isotropically averaged Lorentz force density, its critical points and
   the trace of the current density tensor (:ref:`tensor-parts`,
   :ref:`lorentz-critical-points`)

-  The vorticity of the current density and the Q criterion, and the electron
   velocity, the current density divided by the electron density (keywords
   ``vorticity`` and ``velocity``, :doc:`input`)

-  The induced magnetic field on a grid, from the shielding tensors that
   TURBOMOLE or PySCF computes (``nics2vti.py`` and ``pyscf2nics.py``,
   :doc:`scripts`)

-  The divergence of the current density, for checking the basis set, and the
   electron density

-  Properties obtained by integrating the current density, with their spatial
   contributions:

   -  nuclear magnetic shieldings and magnetizabilities (:doc:`scripts`)

   -  anapole magnetizabilities (:doc:`anapole`)

   -  rotational g tensors and spin-rotation constants (:doc:`rotational`)

   -  spin-spin coupling constants (:doc:`nuclear-moment`)

-  Open shells and spin currents:

   -  hyperfine couplings (:doc:`hyperfine`)

   -  g tensors (:doc:`gtensor`)

-  Experimental: relativistic current densities from two-component (X2C)
   and four-component calculations (keywords ``xdens2c`` and ``xdens4c``,
   :doc:`input`)

-  Experimental: current densities in a finite magnetic field, from a
   calculation in that field with London orbitals (keyword ``xdensff``,
   :doc:`input`; :ref:`turbomole-finite-field`)

-  Parallel execution with OpenMP threads, and on a GPU (optional, see
   :doc:`installation`).

The converters for the supported programs are part of the GIMIC source
distribution (directory ``tools``) and are installed next to ``gimic``.
Recent versions of TURBOMOLE write ``MOL`` and ``XDENS`` themselves.

Also installed is ``nics2vti.py``, which sets up a grid of NICS points for
TURBOMOLE's ``mpshift`` and turns the shielding tensors computed there into
the induced magnetic field for ParaView (:doc:`scripts`). With PySCF,
``pyscf2nics.py`` computes the NICS values and shielding tensors at such
points, in the same file layout, so that ``nics2vti.py`` reads them too.
