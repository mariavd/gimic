# Shielding densities with one command — design

## Why

A shielding-density calculation takes five manual steps today: copy
`tools/NumGrid/mk_grid.py` next to `MOL` and `XDENS`, run it, write a
`gimic.inp` with `Grid(file)` and `prop=on` by hand, run `grd2node.sh` and
TetGen for the mesh, run GIMIC. The grid and the property calculation are
described only in `tools/NumGrid/README`; `doc/visualization.rst` describes
the TetGen route. The current profiles and the 3D
current density each take one `gimic-prepare` command. The shielding
densities should too.

The results are used in two ways: the shielding constants and their
positive, negative and atomic contributions are read from the output, and
the `.vtu` files are opened in ParaView, where the shielding density is shown
as contours or on a slice.

## Goals

- `gimic-prepare --mode shielding` goes from `MOL` and `XDENS` to the
  shielding constants, the magnetizability and the `.vtu` files, here or as a
  SLURM job.
- No program outside Python packages is needed: the mesh comes from SciPy
  instead of TetGen.
- The user chooses the nuclei of interest (default: all), and switches the
  shieldings and the magnetizability on or off separately (default: both on).
- One binary `.vtu` file per nucleus, with a keyword for text output.
- The documentation describes the calculation, what the choice of nuclei
  does and does not save, and what happens to the grid points left out of the
  mesh.

## Non-goals

- Shielding densities on an evenly spaced grid. The numgrid grid is dense
  near the nuclei, where the shielding density varies fastest, and it is used
  for the pictures as well as for the integration.
- Our own triangulation code, and fetching or compiling TetGen in the build.
- A ParaView script. The ParaView state files are added to the repository
  separately (by Maria), and rely on the file and array names fixed below.
- Open-shell molecules in the new mode. `--mode shielding --openshell` stops
  with a message. What GIMIC itself does with `prop=on` and `openshell=true`
  is not changed here.
- Keeping all grid points in the mesh by jittering them (Qhull's `QJ`). It
  works (benzene: no point left out, 32 s instead of 10 s) and can be added
  later as an option if anyone needs it.

## Anti-goals

- The numbers must not change. The shielding constants, the magnetizability
  and all contributions printed for the same grid stay what they are today;
  `test/benzene/magnetizability` keeps its reference.
- `gimic-prepare` must keep working for profiles and 3D without numgrid or
  SciPy installed. Both are imported only by the shielding mode.
- No new build dependency for GIMIC.
- `MOL` is not modified. (`mk_grid.py` rewrites it in place to put a blank
  before `#`; the new reader copes with such lines instead.)
- `jvec.vtu` and `divj.vtu` keep their names.

## Approaches

For the mesh that ParaView needs to draw contours and slices of values given
at scattered points:

1. **SciPy's Delaunay triangulation (Qhull) inside `gimic-prepare`** —
   chosen by Maria. It writes the same `grid.1.ele` GIMIC already reads, so
   nothing changes in how GIMIC finds the mesh. Needs `pip install scipy`
   only. Measured on the benzene test grid (202 692 points): 10 s,
   1 379 980 tetrahedra. It leaves 3 111 points out of the mesh, all within
   1.8e-5 bohr of a nucleus (see "The points left out" below). The mesh only
   affects the pictures, never the numbers, so that is acceptable.
2. The GIMIC build fetches and compiles TetGen. Keeps all points (exact
   arithmetic), but every build would need network access and a C++
   compiler for a feature most runs do not use, and TetGen's licence would
   have to be checked against GIMIC's GPL v2.
3. Our own implementation. Rejected: the numgrid grids are the hard case for
   Delaunay codes (hundreds of points on one sphere, shells 1e-6 bohr from
   the nucleus), which Qhull and TetGen took years to handle.

An evenly spaced grid for the pictures was considered first and dropped: it
resolves the region near the nucleus poorly.

## Design

Decisions marked **(M)** are Maria's; those marked **(call)** were made while
writing this and are open to correction.

### The command

```
gimic-prepare --mode shielding
gimic-prepare --mode shielding --nuclei 1 7 --threads 8 --yes
gimic-prepare --mode shielding --no-magnetizability --no-vtu --slurm --time 2 --submit
gimic-prepare --rerun shielding/settings.json --nuclei 3 --suffix C3
```

It follows `--mode 3d` (`main_3d` in `tools/gimic-prepare.py.in`): the same
`Asker` for interactive questions with defaults, `--yes`, `--dry-run`,
`--threads`, `--slurm`/`--submit`/`--time`/`--slurm-header`, `--suffix`,
`--overwrite`, `--rerun`, a `settings.json` in the run directory, and
`run_gimic` to run or submit. The run directory is `shielding[_suffix]`
**(call)**.

Options of the mode:

| Option | Default | Meaning |
|---|---|---|
| `--nuclei N [N ...]` | all | nuclei whose shieldings are computed (1-based atom numbers) **(M)** |
| `--no-shielding` | on | switch the shieldings off **(M)** |
| `--no-magnetizability` | on | switch the magnetizability off **(M)** |
| `--no-vtu` | on | do not build the mesh; GIMIC then writes no `.vtu` **(call)** |
| `--vtu-format binary\|ascii` | binary | format of the `.vtu` files **(M)** |
| `--field B` | 0 0 -1 | magnetic field, as in `--mode 3d` (three components, `molecule` or `ring`); only `jvec.vtu` depends on it **(call)** |
| `--angular MIN MAX` | 86 302 | numgrid: fewest and most angular points per shell **(call)** |
| `--radial-precision X` | 1e-12 | numgrid: radial precision **(call)** |

The defaults of the last two are those of `mk_grid.py`; the hardness stays 3
and is not exposed. Interactively the mode asks for the nuclei and whether
the `.vtu` files are wanted; the rest is taken from the options **(call)**.
`--no-shielding` together with `--no-magnetizability` is an error.

Steps, in order:

1. Read `MOL` in the working directory: for each atom the element, the
   nuclear charge, the coordinates in bohr, the largest exponent and the
   smallest exponent per angular momentum. This is the parser of
   `mk_grid.py`, moved into `gimic-prepare` as a function and made to accept
   a `#` that touches the preceding number. Everything in this mode comes
   from this parser, not from `load_geometry()` (which prefers `coord` and
   `coord.xyz` and writes them): the atom numbers of `--nuclei`, `coord.au`
   and `mol-bohr.cml` are then those GIMIC uses, and the mode writes nothing
   into the working directory **(call)**.
2. Import numgrid; if that fails, stop with
   `--mode shielding needs numgrid: pip install numgrid`. Build the atomic
   grids with `numgrid.atom_grid` exactly as `mk_grid.py` does (same
   arguments, atoms in the order of `MOL`), and write in the run directory
   `gridfile.grd`, `grid_w.grd`, `coord.au` and `nelpts.info` in the present
   formats. Print the number of points per atom and in total.
3. Unless `--no-vtu`: import `scipy.spatial`; if that fails, stop with a
   message naming `pip install scipy` and `--no-vtu`. Triangulate the points
   with `Delaunay` (default Qhull options) and write `grid.1.ele`: a first
   line `ncells 4 0`, then one line per tetrahedron with its number and four
   1-based point numbers — what `jfield.f90` reads. Report the time, the
   number of tetrahedra, and the points left out (below).
4. Write `gimic.inp` (`calc=cdens`, `basis="../MOL"`, `xdens="../XDENS"`,
   `magnet` from `--field`, `Grid(file) { file=gridfile.grd }`, the
   `Advanced` block of the other modes, and the keywords of the next section), `mol-bohr.cml`, and
   `settings.json`.
5. Dry run, as in the other modes, then run GIMIC or write/submit the SLURM
   job. The grid and the mesh are always made by `gimic-prepare` itself,
   before the job; the job only runs GIMIC.
6. After a run here: read `gimic.out` and print a table — per nucleus
   `sigma_xx`, `sigma_yy`, `sigma_zz`, the shielding constant and its
   positive and negative contributions (ppm), then the magnetizability
   (a.u. and SI) — and list the `.vtu` files with their sizes. The table is
   also written to `shieldings.txt` in the run directory **(call)**. With
   SLURM the job script ends with the `grep` that shows the constants.

Before the run the command says that the run time depends on the number of
grid points and hardly on the number of nuclei chosen, and estimates the size
of the `.vtu` files (number of nuclei x size of one file, from the numbers of
points and tetrahedra).

`tools/NumGrid/` (`mk_grid.py`, its `README`, `MOL` and `gimic.inp`) stays
for now **(M)**: its removal waits for the approval of a colleague. The
documentation describes the new mode and names `mk_grid.py` as the earlier
way.

### The points left out

Qhull cannot tell apart the points of the innermost shells: they lie about
1e-6 bohr from the nucleus on a grid tens of bohr across, below the rounding
error of the triangulation. It leaves them out of the mesh. They stay in the
grid, so GIMIC computes and integrates them and writes their values to the
`.vtu` files; they are only not the corner of any tetrahedron, and the shells
further out close the mesh around the nucleus.

`gimic-prepare` reports them **(M)**, for example

```
Mesh: 1379980 tetrahedra from 202692 points in 10 s
  3111 points are not part of the mesh (all within 1.8e-05 bohr of a nucleus).
  They are too close together for the triangulation; GIMIC still integrates
  them, only the pictures do without them.
```

and records `mesh_points_left_out` and `mesh_left_out_max_distance` (bohr) in
`settings.json`. The points left out are `Delaunay.coplanar[:, 0]`; the
distance is to the nearest nucleus. If any point left out is further than
1e-3 bohr from every nucleus, the message becomes a warning that the mesh may
have a visible gap there **(call)**.

### GIMIC input keywords

`Essential.prop` stays the switch for the property calculation, off by
default, so that no other calculation changes. New keywords, in a new section
**(call)**:

```
Essential {
    prop=on
}
Properties {
    shielding=on         # default on
    magnetizability=on   # default on
    nuclei=[1, 7]        # default: absent = all nuclei
}
Advanced {
    vtu_format=binary    # default binary; ascii for text
}
```

`shielding` and `magnetizability` only matter with `prop=on`; an input with
`prop=on` and nothing else behaves as today (both on, all nuclei) **(M: both
on by default)**. `vtu_format` is handled like `vti_format` (not case
sensitive, checked in `src/gimic.in` and in `gimic.F90`), and applies to
every `.vtu` file GIMIC writes, `jvec.vtu` and `divj.vtu` included
**(call)**. A number in `nuclei` outside 1..natoms is an error.

### `get_property` (`src/fgimic/jfield.f90`)

- Each of `coord.au`, `gridfile.grd`, `grid_w.grd` and `nelpts.info` is
  checked; if one is missing, GIMIC stops with an error naming the file
  (today: a note and a skipped calculation for three of them, a run-time
  failure for `nelpts.info`). With `prop=on` the user asked for the
  properties, so a missing file is an error **(call)**.
- The numbers of lines of the four files are checked against each other and
  against the grid GIMIC read: the property routine assumes the same points
  in the same order.
- The loop over nuclei runs over `nuclei` (all when absent). The atomic
  contributions printed for each nucleus still run over all atoms: they say
  which atom's grid points the shielding comes from.
- The shielding part is skipped with `shielding=off`, the magnetizability
  part with `magnetizability=off`.
- The printed text and numbers stay as they are, so that existing scripts and
  the test reference keep working.

### The `.vtu` files

Written only when `grid.1.ele` is there, as today.

| File | Arrays | Today |
|---|---|---|
| `sigma_<N>.vtu`, one per chosen nucleus | `sigma_xx`, `sigma_yy`, `sigma_zz` | `sigma<N>.vtu`, `sigma_xx<N>.vtu`, `sigma_yy<N>.vtu`, `sigma_zz<N>.vtu` |
| `intchi.vtu` | `intchi_xx`, `intchi_yy`, `intchi_zz` | `intchi.vtu`, `intchi_xx.vtu`, `intchi_yy.vtu`, `intchi_zz.vtu` |
| `jvec.vtu`, `divj.vtu` | as today | same |

A `cdens` run on a grid read from a file writes `jvec.vtu` whenever the mesh
is there, so the new mode produces it too: the current density for the field
of `--field`, on the same mesh. The shieldings and the magnetizability use
the whole current density tensor and do not depend on that field. The
command lists `jvec.vtu` with the other files and counts it in the size
estimate **(call)**.

`<N>` is the atom number without padding, for any number of atoms (today the
names break from atom 100 on) **(M: one file per nucleus with the three
components; file and array names fixed for the state files)**. The sum is
not stored: in ParaView it is `sigma_xx + sigma_yy + sigma_zz`, and the
shielding constant GIMIC prints is the integral of that sum divided by 3.
`intchi.vtu` follows the same pattern **(call)**.

The binary format follows the binary `.vti` files in `vtkplot.f90`: the XML
header, then one appended raw block (`encoding="raw"`), each array preceded
by its length in bytes — points and values as Float32, connectivity and
offsets as Int32, cell types as UInt8. `vtu_format=ascii` writes the present
text layout, with the three arrays in one file. A new writer takes several
named scalar arrays; the existing scalar and vector writers go through the
same binary/ascii switch.

### Documentation

- A new section "Shielding densities and magnetizability" in
  `doc/scripts.rst`, next to the 3D section: what is computed (with the
  Jinger et al. and Lehtola et al. references from the README), the command
  and its options, the files written, how to get contours and slices in
  ParaView, and the two notes:
  - choosing fewer nuclei shortens the output and saves disk space (one
    `.vtu` per nucleus) but hardly any time, because the time goes into the
    current density on the grid, which every nucleus shares;
  - the points left out of the mesh: what they are, where they lie, that
    the numbers do not depend on them, and what `gimic-prepare` reports.
- `doc/input.rst`: the `Properties` section, `prop`, `vtu_format`.
- `doc/output.rst`: the `.vtu` files and their arrays.
- `doc/visualization.rst`: the TetGen route stays described for grids of the
  user's own (`grid.1.ele` from any source is still read), with a pointer to
  the new mode for numgrid grids.
- `doc/installation.rst` and `requirements.txt`: numgrid (version 2 or later:
  the `atom_grid` interface `mk_grid.py` uses) and SciPy as optional, needed
  by `--mode shielding` only.

### Tests

- `test/benzene/magnetizability`: unchanged input and reference; must still
  pass (anti-goal: the numbers do not change).
- `test/c4h4/read-grid` compares a text `jvec.vtu` with its reference: its
  input gets `vtu_format=ascii`, the reference stays.
- New runtest cases on the same grid files: `nuclei=[1, 7]` (only those two
  printed, same values as in the full reference), `shielding=off`,
  `magnetizability=off`, and a missing `nelpts.info` (error message, non-zero
  exit).
- A `.vtu` test in the manner of `test/vti-binary`: a small mesh, the binary
  file decoded and compared with the `vtu_format=ascii` file of the same run.
- `test/prepare-tool`: `--mode shielding --nuclei 1 7 --yes` on benzene with
  a coarse grid (`--angular 14 50` or similar, to keep it short), checking
  the files, `settings.json` (including the left-out count), the table, and
  that `sigma_1.vtu` and `sigma_7.vtu` exist and no other `sigma_*.vtu`. The
  part is skipped with a message when numgrid or SciPy is not installed.

## As built

Decided or found after the design was approved:

- `--grid-from DIR` **(M)**: takes `gridfile.grd`, `grid_w.grd`, `coord.au`
  and `nelpts.info` (and `grid.1.ele`, if there and wanted) from another run
  directory, after checking the atoms and the point counts against `MOL`.
  It serves clusters where numgrid has no ready-made package (glibc 2.28:
  RHEL 8, Rocky 8), and reusing one grid. A `--rerun` of such a run takes
  the same grid again while that directory exists.
- The files are checked before the current density is computed, and in the
  dry run (`check_property_files`), not only when the properties are
  integrated.
- The `gimic` launcher now returns the exit status of `gimic.bin`; it
  returned 0 whatever happened, so a stopped run could not be told from a
  finished one.
- The MOL reader takes the largest exponent of the atom and the smallest of
  each angular momentum by value, not by position, accepts several atoms
  per basis-set block and coefficients continued on the next line. For the
  benzene test it gives the grid of `mk_grid.py` to rounding.
- The mesh numbers depend on the SciPy version: 1 379 569 tetrahedra and
  3 093 points left out with SciPy 1.18, against 1 379 980 and 3 111 when
  the design was written.
- The prepare-tool test uses `--angular 14 14` (16 716 points, 3 s).

## Left to the builder

- The names of the Fortran routines and of the Python functions.
- The layout of the table and of `shieldings.txt`.
- How the size of the `.vtu` files is estimated.
- Whether the coarse grid of the `prepare-tool` test needs other
  `--angular` values to run in a few seconds.
