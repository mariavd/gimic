#!/usr/bin/env python3
"""
What the exporters must refuse for calculations of the pyscf.london module
(https://github.com/mariavd/pyscf; needs that version of PySCF, not run with
the GIMIC tests). Usage: check_london_export.py

  * xdensff.export_london(): orbitals of another field, geometry or functional
    than the object has now, also where they are still orthonormal, and
    occupations other than those asked for. Nothing may be written.
  * pyscf2gimic.run() and write_gimic(): any calculation in a finite field.
  * A calculation without such a change is accepted by export_london().
"""
import os
import sys
import tempfile

import numpy as np
from pyscf import gto, london, scf

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pyscf2gimic
import xdensff

Z = np.array([0.0, 0.0, 1.0])
bad = 0


def h2():
    return gto.M(atom='H 0 0 0; H 0 0 1.4', unit='B', basis='6-31g', verbose=0)


def solved(cls=london.RHF, field=0.01, *args):
    mf = cls(h2(), field * Z, *args)
    mf.run(conv_tol=1e-12, conv_tol_grad=1e-8)
    assert mf.converged
    return mf


def refused(name, errors, call, *args):
    global bad
    with tempfile.TemporaryDirectory() as tmp:
        out = os.path.join(tmp, 'out')
        try:
            call(*args, out)
            text = 'NOT REFUSED'
        except errors as exc:
            text = 'refused: %s' % str(exc)[:90]
        if text == 'NOT REFUSED' or os.path.exists(os.path.join(out, 'XDENS_FF')) or os.path.exists(
                os.path.join(out, 'XDENS')):
            bad += 1
            text += '  FAILED'
    print('%-34s %s' % (name, text))


def without_record(mf):
    """as with a version of pyscf.london that does not have check_solution():
    the gradient alone must find the change"""
    mf.check_solution = lambda: None
    return mf


for old in (False, True):
    keep = without_record if old else (lambda mf: mf)
    label = ' (gradient only)' if old else ''
    # both atoms on a line along the field: the overlap does not depend on the field
    mf = keep(solved())
    mf.B = 0.9 * Z
    refused('field changed' + label, RuntimeError, xdensff.export_london, mf)
    mf = keep(solved(london.RKS, 0.1, 'pbe'))
    mf.xc = 'hf'
    refused('functional changed' + label, RuntimeError, xdensff.export_london, mf)
    mf = keep(solved())
    mf.mol.set_geom_(mf.mol.atom_coords() * 1.3, unit='B')
    refused('geometry changed' + label, RuntimeError, xdensff.export_london, mf)
mf = solved(london.UHF)
mf.nelec = (2, 0)
refused('spin changed', (RuntimeError, ValueError), xdensff.export_london, mf)

for cls, args in ((london.RHF, ()), (london.UHF, ()), (london.RKS, ('pbe',)), (london.UKS, ('pbe',))):
    mf = solved(cls, 0.1, *args)
    refused('pyscf2gimic.run, ' + cls.__name__, NotImplementedError, pyscf2gimic.run, mf)
    refused('write_gimic, ' + cls.__name__, NotImplementedError, pyscf2gimic.write_gimic, mf, None)
    with tempfile.TemporaryDirectory() as tmp:
        info = xdensff.export_london(mf, tmp)
        good = os.path.exists(os.path.join(tmp, 'XDENS_FF')) and info['checks']['scf_gradient_norm'] < 1e-6
    bad += not good
    print('%-34s %s' % ('export_london, ' + cls.__name__, 'written' if good else 'FAILED'))

with tempfile.TemporaryDirectory() as tmp:
    pyscf2gimic.run(scf.RHF(h2()).run(), tmp)
    bad += not os.path.exists(os.path.join(tmp, 'XDENS'))
print('FAILED: %d' % bad if bad else 'all as expected')
sys.exit(bool(bad))
