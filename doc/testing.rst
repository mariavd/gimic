

Testing
=======

The tests use the **runtest** library written by Radovan Bast. Install the
version given in ``requirements.txt`` into the Python environment that GIMIC
is built with::

  $ pip install runtest==2.3.4

When the compilation has completed, install and run the tests from the
``build`` directory. ``make install`` is needed first, because the tests run
``build/bin/gimic``::

  $ make install
  $ make test

``ctest`` runs a selection, for example ``ctest -R benzene`` for the tests
with benzene in their name, and ``ctest --output-on-failure`` shows the output
of a test that fails. Each test uses at most four OpenMP threads unless
``OMP_NUM_THREADS`` is set.


Adding new tests
-----------------

Adding new tests can be done in the ``test`` directory. The provided tests can
serve as example. The definition of what are tested variables is done in the
``test`` executable. Remember to add the name of your new test in the
``test/CMakeLists.txt`` file. In case of doubts, read the documentation_ of
``runtest``.

.. _documentation: https://runtest.readthedocs.io

Tests that compare ".vti" files with reference files set ``vti_format=ascii``
in the Advanced section of their input, since ``runtest`` compares text. The
binary files that GIMIC writes by default are covered by ``test/vti-binary``,
which converts them with ``vti2csv`` and compares them with the text files of
the same calculation.
