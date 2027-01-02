

Installation
============

GIMIC is built from source. It needs:

* a Fortran compiler and a C/C++ compiler (GCC is the one the tests run with),
* CMake 3.12 or newer,
* Python 3 with ``pyparsing >= 3.0`` and ``pyyaml``,
* optionally a BLAS library (OpenBLAS, MKL), which makes the calculations
  several times faster, see `Using BLAS routines`_.

The Python packages are listed in ``requirements.txt``. Not all of them are
needed to run GIMIC:

=========================  ====================================================
Package                    Needed for
=========================  ====================================================
``pyparsing >= 3.0``       ``gimic`` itself (reading the input)
``pyyaml``                 ``gimic`` itself
``numpy``                  the converters and some of the tools
``matplotlib``             the plots of ``gimic-prepare`` (optional)
``numgrid >= 2.0``         ``gimic-prepare --mode shielding`` only
``scipy``                  ``gimic-prepare --mode shielding`` and the pictures
                           of ``--mode streamfunction``
``runtest``                the tests
``sphinx``,                building this documentation
``sphinx_rtd_theme``
=========================  ====================================================

Install them into a virtual environment or a conda environment of your own,
so that they do not depend on the Python of the system::

  $ python3 -m venv ~/gimic-env
  $ source ~/gimic-env/bin/activate
  $ pip install -r requirements.txt

or, with conda (Miniforge, https://conda-forge.org/download/)::

  $ conda create -n gimic python numpy scipy pyparsing pyyaml matplotlib
  $ conda activate gimic
  $ pip install numgrid runtest==2.3.4

On clusters that do not allow a plain conda installation, such as CSC's
Roihu, use the virtual environment, or build the conda environment into a
container with Tykky as described in :ref:`csc-tykky`.

The same environment has to be active when GIMIC is built and when it runs.
``setup`` stops with an error when ``pyparsing`` is missing or older than 3.0
for the Python that will run ``gimic``, and says how to install it. ``gimic``
checks again each time it starts, since the Python that runs it can differ
from the one seen at build time (a container or environment that is not
loaded), and then stops with the same advice instead of a traceback.

On systems older than glibc 2.34 (for example RHEL 8 and Rocky 8)
``pip install numgrid`` compiles the package, which needs a Rust toolchain.
Leave ``numgrid`` out there: only ``gimic-prepare --mode shielding`` uses it,
and its option ``--grid-from`` takes a grid made on another machine instead.

Building
--------

CMake is invoked via a front-end script called ``setup``::

  $ ./setup
  $ cd build
  $ make
  $ make install

``make install`` is needed: it puts ``gimic``, ``gimic-prepare`` and the
converters (``turbo2gimic.py``, ``Gaussian2gimic.py``, ``pyscf2gimic.py`` and
the others) into ``build/bin``. Add that directory to your ``PATH``::

  $ export PATH=/path/to/gimic/build/bin:$PATH

The installation always goes into the build directory. To have it elsewhere,
give the build directory as the argument of ``setup``, for example
``./setup /opt/gimic``.

``setup`` takes ``gfortran``, ``gcc`` and ``g++`` unless other compilers are
named with ``--fc``, ``--cc`` and ``--cxx``. The C and C++ compilers may also
be ``clang``; on a Mac the commands ``gcc`` and ``g++`` are in fact Apple's
``clang``, see :ref:`mac`. GIMIC runs in parallel with OpenMP, which it needs
from the Fortran compiler only. If OpenMP is not found for it, ``setup``
prints a warning that GIMIC will run on one core, and ``gimic-prepare`` says
so before each run. A parallel ``gimic`` prints a line ``OpenMP threads: N``
at the start of its output.

To see all available options, run::

  $ ./setup --help

``setup`` only assembles a ``cmake`` command and prints it, so CMake can also
be called directly::

  $ ./setup --show          # prints the cmake command
  $ mkdir build
  $ cd build
  $ cmake ..
  $ make
  $ make install

Test the installation (after ``make install``, since the tests run
``build/bin/gimic``)::

  $ cd build
  $ make test

See :doc:`testing`.


Parallelization
---------------

OpenMP parallelization is enabled by default. To build without it::

  $ ./setup --no-omp

At run time the number of threads is controlled by ``OMP_NUM_THREADS``.
BLAS is called from inside the OpenMP-parallel loops, so the ``gimic``
launcher sets ``OPENBLAS_NUM_THREADS``/``MKL_NUM_THREADS`` to 1 unless
they are already set; a threaded BLAS on top of OpenMP oversubscribes the
cores and runs several times slower.

GIMIC runs on one node: OpenMP threads, plus a GPU where one is built in.
The old, never finished MPI version has been removed; the ``--mpi`` setup
option no longer exists.


GPU offload
-----------

The evaluation of the current tensor (basis functions, density-matrix
products and contractions) can run on a GPU. There are two
implementations; the rest of GIMIC is the same for both. Both have been
tested on an NVIDIA GH200, where the CUDA one is much faster (see "GPU
timings" below): use CUDA on NVIDIA GPUs.

CUDA with cuBLAS, for NVIDIA GPUs. It needs the CUDA toolkit (``nvcc`` and
cuBLAS) next to the usual compilers, and CMake 3.17 or newer; the Fortran
compiler needs no GPU support::

  $ ./setup --cuda

``nvcc`` compiles for its default GPU architecture. To choose one, pass
for example ``--cmake-options="-DCMAKE_CUDA_ARCHITECTURES=90"`` (H100).
If CMake does not find the toolkit, add ``-DCUDAToolkit_ROOT=<path>``.
Each CUDA release accepts GCC up to a certain version (CUDA 12.9: GCC 14);
with a newer GCC the configuration stops with "unsupported GNU version".
The density-matrix products are done by ``cublasDgemm``.

OpenMP target offload is the second implementation. Here the compiler
itself turns the marked Fortran loops into GPU code, so no CUDA toolkit is
needed, and in principle it also works on GPUs that are not from NVIDIA. It
is much slower than the CUDA code, and on the GH200 it was four to five
times slower than the CPU alone; use it only where CUDA is not available. With the GNU
compilers it needs GCC's offload back end for NVIDIA GPUs to be installed
(the package ``gcc-<version>-offload-nvptx`` on Debian and Ubuntu). Then
build GIMIC with::

  $ ./setup --offload

For AMD GPUs pass ``--cmake-options="-DOFFLOAD_TARGET=amdgcn-amdhsa"``
as well; this has not been tested. Other compilers need their offload flags
in ``--extra-fc-flags``. With the NVIDIA HPC SDK 26.11::

  $ ./setup --fc=nvfortran --cc=nvc --cxx=nvc++ --offload \
            --extra-fc-flags="-mp=gpu -gpu=cc90" --extra-cc-flags="-mp"

Do not use version 26.3 of the SDK: in release builds GIMIC then hangs at
the end of many calculations, on the CPU as well. On CSC's Roihu none of
the GCC modules (13.4, 14.3, 15.2) has an offload back end.

At run time the environment variable ``GIMIC_OFFLOAD`` selects the path:

* ``auto`` (default): use a GPU if one is present, otherwise the CPU code.
  A ``--cuda`` build uses the CUDA code on a CUDA device; otherwise an
  OpenMP offload device is used.
* ``cuda``: use the CUDA code. In a build without ``--cuda`` the same
  kernels run on the CPU (for testing).
* ``host``: run the OpenMP offload code on the CPU (for testing)
* ``off``: always use the CPU code

The GPU path currently requires a Cartesian basis (``spherical=off``, the
default) and prints the device, the block size and the device memory it
uses. Grid points are processed in blocks; the CUDA code chooses the block
size from the free memory of the device (at most 32768 points and 8 GB),
and ``GIMIC_OFFLOAD_BLOCK=<points>`` overrides it. The CUDA code uses the
first visible device; select another with ``CUDA_VISIBLE_DEVICES``.

Checking a GPU build
^^^^^^^^^^^^^^^^^^^^

``tools/offload-check.sh`` runs a current-density calculation on the CPU
and on the GPU, compares the two ``jvec.vti`` files and reports the wall
times::

  $ tools/offload-check.sh build

It uses the benzene 3D test case, which is too small to show a speed-up.
A directory with a larger calculation (``gimic.inp`` with ``calc=cdens``
and ``vti_format=ascii``, and the files the input refers to) can be given
as second argument.

GPU timings
^^^^^^^^^^^

Wall times of whole GIMIC runs in seconds for three molecules of growing
size, on one node of CSC's Roihu: 72 threads of the CPU, or one GH200 GPU
with the CUDA build. Each entry is CPU / GPU.

======================================  ============  ============  =============
Calculation                             Benzene       Porphyrin     B\ :sub:`92`
                                        12 atoms,     38 atoms,     92 atoms,
                                        252 basis     948 basis     1380 basis
                                        functions     functions     functions
======================================  ============  ============  =============
3D grid, spacing 0.5 bohr               0.3 / 0.9     0.8 / 1.3     2.1 / 1.9
3D grid, spacing 0.25 bohr              0.4 / 1.0     2.1 / 1.7     8.6 / 2.9
Current profile, slices of 0.02 bohr    1.2 / 1.3     6.5 / 2.9     13.4 / 4.5
Current profile with ``tropicity=on``,  3.7 / 2.0     66.7 / 5.4    210 / 10.1
slices of 0.25 bohr
======================================  ============  ============  =============

The densities are from TURBOMOLE at the B3LYP level, with the def2-TZVP
basis set for benzene and porphyrin and def2-SVP for B\ :sub:`92`, so the
number of basis functions, not of atoms, is the measure of size here.

The CPU column is the ordinary build, which runs in parallel with OpenMP
threads and needs no GPU. The results of the two are the same: the printed
currents are identical and the current density on the 3D grids differs by
at most 10\ :sup:`-12`.

In short: the gain from a GPU grows with the size of the molecule.

* Benzene gains nothing except a little with tropicity; every GPU run
  starts about 0.7 s later than a CPU run, which is more than most of its
  calculations take.
* For porphyrin the GPU is worth it for the tropicity (12 times faster) and
  helps for a fine current profile.
* For B\ :sub:`92` it is 3 times faster for a fine 3D grid and for the
  profile, and 21 times faster with tropicity.

With ``tropicity=on`` GIMIC follows the streamlines of the current density
to tell diatropic from paratropic currents, which takes much longer than
the current density itself. The CUDA code follows them on the GPU, for
closed-shell molecules. More timings of this kind for B\ :sub:`92` on the
same kind of node, from single runs with an earlier version:

======================================  ===========  =======  ======
Calculation with ``tropicity=on``       Grid points  CPU      GPU,
                                                     72 thr.  CUDA
======================================  ===========  =======  ======
Current profile, slices of 0.1 bohr     167 000      740 s    37 s
Current profile, slices of 0.02 bohr    834 000      --       233 s
3D grid, 0.5 bohr, ``capture=0.5``      232 000      317 s    31 s
3D grid, 0.5 bohr, ``capture=0``        232 000      1271 s   66 s
======================================  ===========  =======  ======

The OpenMP target offload build is much slower than CUDA: for the first
three calculations of B\ :sub:`92` in the table above it took 7.9 s, 31.0 s
and 67.6 s on the GPU, and it leaves the streamlines to the CPU.


.. _csc-tykky:

CSC's Roihu and other clusters with containerised conda (Tykky)
---------------------------------------------------------------

Some clusters provide conda only inside a container, for example CSC's
Tykky tool on Roihu. ``conda-containerize`` builds
the environment into a container image and puts wrapper scripts for its
programs in ``<install dir>/bin``; running a wrapper starts the program
inside the container.

This affects GIMIC's ``gimic`` launcher, which is a Python script. When
GIMIC is built inside the container, CMake finds the container's own
Python, a path such as ``/CSC_TYKKY_xxxxxx/miniforge/envs/env1/bin/python3.12``,
and writes it into the first line of ``bin/gimic``. That path exists
only inside the container, so running ``gimic`` from the login shell or
a batch job fails. Pass the wrapper instead with ``--python-shebang``::

  $ ./setup --python-shebang=<install dir>/bin/python3

This sets the first line of ``bin/gimic`` and of the Python tools. If the
wrapper directory is always on ``PATH`` when GIMIC runs,
``--python-shebang="/usr/bin/env python3"`` works as well. (Older builds
without this option need the first line of ``build/bin/gimic`` edited by
hand to point to the wrapper; the edit is lost when GIMIC is rebuilt.)

Example files for the whole procedure are in ``container/tykky/``:
``gimic.yml`` (the conda environment, the same packages as
``requirements.txt``) and ``post-install.txt`` (clones and builds GIMIC
inside the container, in the installation directory). At the top of
``post-install.txt``, set ``INSTALL_DIR`` to the absolute path of the
installation directory (and ``GIMIC_REPO``/``GIMIC_REF`` to build a fork or
a branch), load the compiler, CMake and BLAS modules you want to build
with, then::

  $ module load tykky
  $ mkdir <install dir>
  $ conda-containerize new --prefix <install dir> container/tykky/gimic.yml
  $ conda-containerize update <install dir> --post-install container/tykky/post-install.txt
  $ export PATH="<install dir>/bin:$PATH"

GIMIC is then run as ``<install dir>/gimic/build/bin/gimic``. The compiler
module used for the build must also be loaded when GIMIC runs, for
example in the batch script: ``gimic.bin`` is linked against that
compiler's run-time library (``libgfortran``), which is not part of the
container. Check the cluster's documentation for current module names;
CSC recommends installing into the project application directory
(``/projappl``).


Using BLAS routines
-------------------

The density-matrix contractions, which dominate the run time, use BLAS
(``dgemm``) when a BLAS library is found at configure time; this is the
default. Without one the code falls back to the ``matmul`` intrinsic,
which is several times slower, and ``./setup`` prints a warning. To
build without BLAS deliberately::

  $ ./setup --no-blas

With Intel compilers and MKL use::

  $ ./setup --fc=ifort --cc=icc --cxx=icpc --cmake-options="-D ENABLE_MKL_FLAG=ON"


.. _mac:

Installation on a Mac
---------------------

GIMIC is developed on Linux, and it builds and passes its tests on a Mac with
an Apple processor (tested on an M1 with macOS 26 and GCC 15). It needs the
GNU compilers from Homebrew (https://brew.sh) for Fortran, C and C++::

  $ brew install gcc cmake
  $ ls $(brew --prefix)/bin/gcc-*          # shows the version, here gcc-15
  $ ./setup --fc=gfortran --cc=gcc-15 --cxx=g++-15
  $ cd build
  $ make
  $ make install

Name the C and C++ compilers with their version number as shown. On a Mac
the plain commands ``gcc`` and ``g++`` are Apple's ``clang``, which has no
OpenMP. The output of ``setup`` should contain ``Found OpenMP: TRUE``.

The Python packages go into a virtual environment as described above. No
BLAS library has to be installed: CMake finds Apple's Accelerate. Warnings
about the macOS deployment version during the build are harmless. The GPU of
a Mac is not used.
