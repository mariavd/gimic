#!/usr/bin/env python3
"""
Check of XDENS_NUC as pyscf2gimic writes it, by reciprocity: the response
of the density to the magnetic moment of nucleus K, contracted with the
orbital Zeeman operator, is the paramagnetic part of the shielding tensor of
K for a common gauge origin, which PySCF computes independently from the
response to the magnetic field.

The contraction is done on the file itself, in GIMIC's Cartesian basis, AO
order and normalisation, so the check covers the whole conversion:

    sum_ij XDENS_NUC[K, b]_ji  h^B_a,ij  =  2 sigma^para_K,ab

(the factor 2 is GIMIC's convention for perturbed densities). Bent, twisted
water without symmetry, def2-SVP (d functions, spherical), HF and B3LYP.
"""
import os
import sys
import tempfile
from pathlib import Path
from unittest import mock
import warnings

import numpy as np

warnings.filterwarnings('ignore')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pyscf2gimic as p2g  # noqa: E402
from pyscf import dft, gto, scf  # noqa: E402
from pyscf.prop import nmr  # noqa: E402

mol = gto.M(atom='O 0 0 0.1; H 0 0.757 0.687; H 0.2 -0.757 0.587', basis='def2-svp', verbose=0)
origin = np.array([0.3, -0.2, 0.5])
atoms = [0, 2]
worst = 0.0
for xc in (None, 'b3lyp'):
    mf = scf.RHF(mol) if xc is None else dft.RKS(mol)
    if xc:
        mf.xc = xc
    mf.conv_tol = 1e-12
    mf.kernel()

    # reference: paramagnetic shielding from the response to the field
    import pyscf.prop.nmr.rhf as nmr_rhf
    nmr_rhf.gen_vind = p2g._gen_vind
    n = (nmr.RHF if xc is None else nmr.RKS)(mf)
    n.gauge_orig = origin
    n.cphf = True
    n.conv_tol = 1e-12
    para = n.para(mo10=n.solve_mo1()[0])[0]          # (natm, 3, 3), without alpha^2

    # the file
    with tempfile.TemporaryDirectory() as d:
        p2g.write_gimic_nuclear(mf, atoms, d)
        with open(os.path.join(d, 'XDENS_NUC')) as f:
            nnuc = int(f.readline())
            listed = [int(x) for x in f.readline().split()]
            data = np.loadtxt(f)
    assert nnuc == len(atoms) and listed == [a + 1 for a in atoms]
    cmol, blocks, _ = p2g._to_gimic(mf)
    nao = cmol.nao
    dms = data.reshape(1 + 3 * nnuc, nao, nao).transpose(0, 2, 1)

    # operators in GIMIC's basis: h_G = k k^T h (the inverse of the density scaling)
    order, scale = p2g._gimic_order_and_scale(cmol, blocks)
    def op(h):
        return (h * np.outer(scale, scale))[np.ix_(order, order)]
    nelec = np.sum(dms[0] * op(cmol.intor('int1e_ovlp')))
    with cmol.with_common_origin(origin):
        hb = [op(x) for x in -.5 * cmol.intor('int1e_cg_irxp', 3)]
    for k, ia in enumerate(atoms):
        t = np.array([[np.sum(dms[1 + 3 * k + b].T * hb[a]) for b in range(3)] for a in range(3)])
        err = abs(t - 2 * para[ia]).max()
        worst = max(worst, err)
        print('%-5s atom %d  Tr(D S) = %.8f  max|sigma_para| = %.4f  max deviation = %.1e'
              % (xc or 'hf', ia + 1, nelec, abs(para[ia]).max(), err))
# Reusing a directory for the same molecule at a different level of theory
# must never leave the old nuclear response next to a new uniform response.
with tempfile.TemporaryDirectory() as d:
    def snapshot():
        return {p.name: p.read_bytes() for p in Path(d).iterdir()}

    hf = scf.RHF(mol).run(conv_tol=1e-12)
    p2g.run(hf, d, atoms)
    original = snapshot()
    try:
        p2g.run(mf, d)
    except FileExistsError:
        pass
    else:
        raise AssertionError('uniform-only export left a stale nuclear response')
    assert snapshot() == original
    try:
        p2g.write_gimic_nuclear(mf, atoms, d)
    except ValueError as exc:
        assert 'ground state' in str(exc)
    else:
        raise AssertionError('nuclear export accepted an unrelated XDENS')
    assert snapshot() == original
    with mock.patch.object(p2g, 'nuclear_perturbed_densities', side_effect=RuntimeError('test')):
        try:
            p2g.run(mf, d, atoms)
        except RuntimeError as exc:
            assert str(exc) == 'test'
        else:
            raise AssertionError('missing failure from the nuclear solve')
    assert snapshot() == original
    p2g.run(mf, d, atoms)
    updated = snapshot()
    assert all(original[name] != updated[name] for name in ('XDENS', 'XDENS_NUC'))

sys.exit('FAILED' if worst > 1e-6 else 0)
