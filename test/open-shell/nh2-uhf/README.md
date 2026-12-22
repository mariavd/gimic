NH2 radical (doublet), UHF/6-31G, in a general orientation: MOL and XDENS
written by `tools/pyscf2gimic/pyscf2gimic.py m.xyz --basis 6-31g --spin 1 --hf`
(alpha block, then beta block; GIMIC reads it with `openshell=true`).

    N  0.1000000000  0.1000000000  0.1000000000
    H -0.0219897012  0.5821666021  0.9951032793
    H -0.7934562645 -0.3821666021 -0.0335188051     (Angstrom)

Used by `test/prepare-tool/test`, which holds the reference values: the
isotropic orbital shieldings of `pyscf.prop.nmr.UHF` and the first-order
hyperfine tensors (Fermi contact + spin dipole) of `pyscf.prop.hfc.uhf.make_fcdip`.
