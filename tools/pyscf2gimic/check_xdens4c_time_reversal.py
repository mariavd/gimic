#!/usr/bin/env python
"""xdens4c.py must refuse a reference that is not time-reversal symmetric.

H2 at 4 bohr with spin = 0 has a determinant with opposite spins on the two
atoms. It is converged, has an even number of electrons and passes every
count-based check, but the closed-shell response equations do not hold for
it (shielding of -4983 ppm). Both versions of the format, Hartree-Fock and
Kohn-Sham, must refuse it and leave the output directory untouched; the
closed-shell H2 at 1.4 bohr must still be exported.

Needs PySCF with mariavd/pyscf-properties. Takes a few seconds.
"""
import os
import sys
import tempfile

import numpy as np
from pyscf import dft, gto, scf
from pyscf.prop.nmr import dhf_ku

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import xdens4c

MODELS = {1: dict(gauge=(0., 0., 0.), balance='RKB'), 2: dict(gauge=None, balance='RMB')}


def reference(mol, method, dm0=None):
    mf = scf.dhf.DHF(mol) if method == 'DHF' else dft.dks.UDKS(mol)
    if method == 'DKS':
        mf.xc = 'lda,vwn'
    mf.conv_tol, mf.conv_tol_grad = 1e-12, 1e-8
    mf.kernel(dm0)
    assert mf.converged
    return mf


def main():
    ok = gto.M(atom='H 0 0 0; H 0 0 1.4', unit='B', basis='sto-3g', verbose=0)
    far = gto.M(atom='H 0 0 0; H 0 0 4', unit='B', basis='sto-3g', verbose=0)
    uhf = scf.UHF(far).run(np.array([np.diag([1., 0.]), np.diag([0., 1.])]), conv_tol=1e-12)
    start = dhf_ku.magnetised_guess(far, [0, 0, 1], uhf=uhf)
    failed = 0
    for method in ('DHF', 'DKS'):
        good, broken = reference(ok, method), reference(far, method, start)
        for version, model in MODELS.items():
            with tempfile.TemporaryDirectory() as tmp:
                out = xdens4c.export(good, os.path.join(tmp, 'good'), **model)
                defect = out['checks']['time_reversal_defect']
                target = os.path.join(tmp, 'broken')
                try:
                    xdens4c.export(broken, target, **model)
                    refused = False
                except RuntimeError as err:
                    refused = 'time-reversal' in str(err)
                clean = not os.path.exists(target)
            passed = refused and clean and defect < 1e-9
            failed += not passed
            print('%s version %d: closed shell exported (defect %.1e), broken symmetry '
                  '(defect %.2f) %s, directory %s: %s'
                  % (method, version, defect, xdens4c.time_reversal_defect(broken),
                     'refused' if refused else 'ACCEPTED',
                     'untouched' if clean else 'WRITTEN', 'ok' if passed else 'FAILED'))
    if failed:
        sys.exit('%d case(s) failed' % failed)
    print('all cases passed')


if __name__ == '__main__':
    main()
