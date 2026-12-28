"""Checks of what pyscf2gimic.py accepts and what it leaves behind.

1. An export does not change pyscf.prop.nmr for the rest of the interpreter:
   the helpers are the same objects afterwards and a shielding computed
   before and after the export is identical.
2. A finite-field reference is refused before any file is written: complex
   orbitals, and an SCF class of pyscf.london.
3. A normal reference is still exported (positive control).

Run: PYSCF_EXT_PATH=<pyscf-properties> python check_reference.py
"""
import os
import sys
import tempfile
import numpy as np
from pyscf import gto, scf, dft
from pyscf.prop import nmr
import pyscf.prop.nmr.rhf as nmr_rhf
import pyscf.prop.nmr.uhf as nmr_uhf
import pyscf.prop.nmr.rks as nmr_rks

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pyscf2gimic as p2g

mol = gto.M(atom='O 0 0 0; H 0 0.757 0.587; H 0 -0.757 0.587', basis='sto-3g', verbose=0)
rad = gto.M(atom='N 0 0 0; H 0 0.80 0.60; H 0 -0.80 0.60', basis='sto-3g', spin=1, verbose=0)


def helpers():
    return nmr_rhf.gen_vind, nmr_uhf.gen_vind, nmr_rks.get_vxc_giao


# 1. patches are scoped
before = helpers()
for m, xc in ((mol, None), (mol, 'b3lyp'), (rad, 'b3lyp')):
    mf = (m.KS(xc=xc) if xc else m.HF()).run(conv_tol=1e-11)
    ref = mf.NMR().kernel()
    with tempfile.TemporaryDirectory() as d:
        p2g.run(mf, d)
        assert os.path.exists(os.path.join(d, 'XDENS')) and os.path.exists(os.path.join(d, 'MOL'))
    assert all(a is b for a, b in zip(before, helpers())), 'helpers changed by the export'
    dev = abs(mf.NMR().kernel() - ref).max()
    print('  shielding before and after the export differ by %.1e ppm' % dev)
    assert dev < 1e-7
print('export leaves pyscf.prop.nmr unchanged: ok')

# also when the response fails
mf = mol.KS(xc='b3lyp').run()
try:
    with p2g._compat_patches():
        raise RuntimeError
except RuntimeError:
    pass
assert all(a is b for a, b in zip(before, helpers()))

# 2. refusals, before any file
def refused(mf, **kw):
    with tempfile.TemporaryDirectory() as d:
        for call in (lambda: p2g.run(mf, d, **kw), lambda: p2g.solve_giao_response(mf),
                     lambda: p2g.write_gimic(mf, None, d)):
            try:
                call()
            except NotImplementedError:
                pass
            else:
                raise AssertionError('accepted')
            assert not os.listdir(d), 'file written'

mf = mol.HF().run()
c = mf.mo_coeff
mf.mo_coeff = c * np.exp(1j * np.linspace(0.2, 1.1, c.shape[1]))
refused(mf)
refused(mf, nuclei=[0])
mf = rad.HF().run()
mf.mo_coeff = (mf.mo_coeff[0] * (1 + 0.3j), mf.mo_coeff[1])
refused(mf)
London = type('RHF', (scf.hf.RHF,), {'__module__': 'pyscf.london.scf'})
refused(London(mol).run())
print('finite-field references refused: ok')
