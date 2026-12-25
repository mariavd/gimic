# Stagnation-graph prototype

Python prototype of `calc=stagnation` (`src/fgimic/stagnation.f90`, see
`doc/stagnation.rst`), kept as an independent implementation of the same
algorithm: on the same density the two give the same lines. It traces the lines on which the
magnetically induced current density is parallel to the field, reports the
current along the field on them and marks the true stagnation points.
Currents come from PySCF through `tools/pyscf2gimic`.

    python stagnation_prototype.py selftest
    python stagnation_prototype.py MOLECULE BASIS GIMIC_REPO PYSCF_PROPERTIES_REPO OUTDIR

MOLECULE is benzene, thiophene, thiazole or LiH. `core_lines.json` holds the
thiophene and thiazole geometries. Output per molecule: `stagnation.txt`,
`stagnation.vtp`, `stagnation_points.vtp`, `mol-bohr.cml`, `lines.npz`.
