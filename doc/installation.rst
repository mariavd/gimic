

Installation
============

Before compiling GIMIC you need to make sure that you have installed
ideally all of the packages collected in
the ``requirements.txt`` file.
To build and run GIMIC you need Python 3 with ``pyparsing >= 3.0`` and
``pyyaml``; the tests need ``runtest``; ``numpy`` is used by some of the
tools. ``setup`` stops with an error when ``pyparsing`` is missing or older
than 3.0 for the Python that will run ``gimic``, and says how to install it.
``gimic`` checks again each time it starts, since the Python that runs it can
differ from the one seen at build time (a container or environment that is
not loaded), and then stops with the same advice instead of a traceback.
``gimic-prepare --mode shielding`` alone needs ``numgrid`` (version 2
or later) and ``scipy``; everything else works without them. On systems
older than glibc 2.34 (for example RHEL 8 and Rocky 8) ``pip install
numgrid`` compiles the package, which needs a Rust toolchain; the option
``--grid-from`` of that mode takes a grid made on another machine instead. Cython and the Python development headers are no longer needed
(the experimental Python backend that used them was removed).

A convenient way to install the packages listed in ``requirements.txt``
is to install the 
Anaconda2 (https://www.anaconda.com/distribution/) Python distribution
first. 
Then you can simply install all the packages listed in the file
``requirements.txt`` by using:: 

  $ conda install name-of-package

GIMIC requires CMake to configure and build. CMake is invoked via a front-end script called ``setup``::

  $ ./setup
  $ cd build
  $ make
  $ make install

``make install`` also installs ``gimic-prepare`` and the interactive scripts
of the ``jobscripts`` directory (``current-profile-local.sh``, ``3D-run.sh``
and the others), configured for the installation, into the same ``bin``
directory as ``gimic``; ``jobscripts/setup.sh`` is not needed any more.

To see all available options, run::

  $ ./setup --help

Branch "master"::
GIMIC requires CMake to configure and build.::

  $ mkdir build
  $ cd build
  $ cmake ../
  $ make
  $ make install

Test the installation with::

  $ cd build
  $ make test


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

OpenMP target offload. With GNU compilers and the nvptx offload back end
installed (Debian/Ubuntu: ``gcc-<version>-offload-nvptx``)::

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

Wall times of whole runs for a molecule with 1380 basis functions on one
node of CSC's Roihu: 72 threads of the CPU, or one GH200 GPU. Single runs.

==================================  ===========  ======  ======  ======
Calculation                         Grid points  CPU     CUDA    OpenMP
==================================  ===========  ======  ======  ======
3D grid, spacing 0.5 bohr           224 000      1.9 s   1.1 s   7.9 s
3D grid, spacing 0.25 bohr          1.75 10^6    8.5 s   2.0 s   31.0 s
Current profile (slice_thickness)   4.16 10^6    13.3 s  3.6 s   67.6 s
==================================  ===========  ======  ======  ======

Small molecules such as benzene gain nothing from a GPU.

The streamlines of the tropicity (``tropicity=on``) are followed on the GPU
by the CUDA code, for closed-shell molecules; the OpenMP offload code leaves
them to the CPU. The same molecule and node:

======================================  ===========  =======  ======
Calculation with ``tropicity=on``       Grid points  CPU      CUDA
======================================  ===========  =======  ======
Current profile, slices of 0.25 bohr    31 100       211 s    11 s
Current profile, slices of 0.1 bohr     167 000      740 s    37 s
Current profile, slices of 0.02 bohr    834 000      --       233 s
3D grid, 0.5 bohr, ``capture=0.5``      232 000      317 s    31 s
3D grid, 0.5 bohr, ``capture=0``        232 000      1271 s   66 s
======================================  ===========  =======  ======


Clusters with containerised conda (CSC Tykky)
---------------------------------------------

Some clusters provide conda only inside a container, for example CSC's
Tykky tool on Roihu (and formerly Puhti). ``conda-containerize`` builds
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


Installation on Stallo supercomputer
------------------------------------

::

  $ git clone git@github.com:qmcurrents/gimic.git
  $ cd gimic
  $ module load Python/2.7.12-foss-2016b
  $ module load CMake/3.7.2-foss-2016b
  $ virtualenv venv
  $ source venv/bin/activate
  $ pip install -r requirements.txt
  $ ./setup
  $ cd build
  $ make
  $ make install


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


Installation on a Mac
------------------------------

The main problem with installing GIMIC on a Mac is setting the
correct paths and force the program to find all libraries. 
Here we share some recommendations but 
can not guaratee that GIMIC will for sure work on your Mac. GIMIC has
been developed on a Ubuntu/Linux operating system. 
Note, there are for sure more elegant ways to get GIMIC installed
on a Mac. If you figure them out, please share. 

*   Install git and cmake. 
*   Install Anaconda2 then you should be able to install most of the
    recommended packages listed in "requirements.txt". 
*   For installing the C++ (gcc) and Fortran (gfortran) compilers you
    can use Xcode, Brew or MacPorts. You just need to make sure that
    GIMIC is able to find them. A way to solve this is editing the
    ".bashrc" file. 
*   Check if you have the following paths in your ".bashrc". If not
    add them. 
        * export PATH=/Users/your_username:/Users/your_username/anaconda/bin:$PATH 
        * PATH="/Applications/CMake.app/Contents/bin":"$PATH"
        * export PATH=/Users/your_username/gimic/build/bin:$PATH
        * export PATH="/usr/local/bin:/usr/bin:/bin:/usr/sbin:/sbin"







