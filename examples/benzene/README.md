
Example: benzene B3LYP/def2-TZVP

- Integration over a bond 
    - J, Jmod, ACID
- 3D cube files and VTK vti files
    - JVEC, JMOD, ACID
    - JVEC as vector and 3D streamline
    - ACID as surface
    - ParaView examples: see ParaView-README
    - note ALL vti files contain data in atomic units, so ParaView needs
      the molecule in bohr: mol-bohr.cml in the 3D directory
      (`gimic-prepare --mode 3d` writes this file for any molecule)

- Divergence of the current density (divj)
    - gimic.inp: on an evenly spaced 3D grid, written to divj.txt and divj.vti
    - gimic.file.inp: in the points listed in points.grd, written to divj.txt

Run the code in one of the directories `int`, `3D` and `divj` with
`gimic > gimic.out`

For the same calculations set up by `gimic-prepare`, copy `MOL` and `XDENS`
to an empty directory and follow the quick start of the documentation
(`doc/quick-start.rst`).
