

Development
===========

The GIMIC code is based on Fortran and Python. Python is employed to parse the input files and call the Fortran executable (``gimic.bin`` in the installation directory).

Remember to add tests using ``runtest`` for any new introduced features, as described in :doc:`testing`.

Adding new keywords to the GIMIC input file is done in the ``src/gimic.in`` file. The variable type is defined in the beginning of the file. The keyword can be made compulsory or optional. Describe every new keyword in :doc:`input`, and every new option of ``gimic-prepare`` in :doc:`scripts`.

Building the documentation
--------------------------

The documentation is in the ``doc`` directory, written in reStructuredText for Sphinx. With ``sphinx`` and ``sphinx_rtd_theme`` installed (both are in ``requirements.txt``)::

  $ cd doc
  $ python3 -m sphinx -b html . _build/html

and open ``_build/html/index.html`` in a browser. The build should finish without warnings. The Markdown files in ``doc`` (the density file formats and design notes) are not part of the built documentation; the chapters refer to them by their path.
