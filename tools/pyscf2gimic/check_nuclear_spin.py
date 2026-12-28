#!/usr/bin/env python3
"""
Check of XDENS_NUC_SPIN as pyscf2gimic writes it (--coupling fc): the spin
density that the magnetic moment of nucleus K induces through the
Fermi-contact interaction. Its value at another nucleus L gives the
Fermi-contact part of the reduced spin-spin coupling,

    K_LK = alpha^4 (8 pi / 3) n_K(R_L),

which pyscf.prop.ssc computes independently (make_fc; g_e = 2 in both).

The value at L is taken from the file itself, in GIMIC's Cartesian basis,
AO order and normalisation, so the check covers the whole conversion:

    n_K(R_L) = sum_ij XDENS_NUC_SPIN[K]_ji chi_i(R_L) chi_j(R_L)

Bent, twisted water without symmetry, def2-SVP (d functions, spherical), HF
and B3LYP. PySCF's response solver stops at a relative residual of about
1e-7, which leaves its small H-H coupling uncertain by 1e-5 relative
(make_fc for (L, K) and for (K, L) differ by that much). The export refines
the response, so K_LK from the file must equal K_KL from the file to 1e-9,
and agree with make_fc within PySCF's own uncertainty.
"""
import os
import sys
import tempfile
import warnings
from pathlib import Path

import numpy as np

warnings.filterwarnings('ignore')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pyscf2gimic as p2g  # noqa: E402
from pyscf import dft, gto, scf  # noqa: E402
from pyscf.data import nist  # noqa: E402
from pyscf.prop import ssc  # noqa: E402
from pyscf.prop.ssc import rhf as ssc_rhf  # noqa: E402

mol = gto.M(atom='O 0 0 0.1; H 0 0.757 0.687; H 0.2 -0.757 0.587', basis='def2-svp', verbose=0)
atoms = [0, 1, 2]
worst = worst_sym = 0.0
for xc in (None, 'b3lyp'):
    mf = scf.RHF(mol) if xc is None else dft.RKS(mol)
    if xc:
        mf.xc = xc
    mf.conv_tol = 1e-12
    mf.kernel()

    sscobj = (ssc.RHF if xc is None else ssc.RKS)(mf)
    sscobj.cphf = True
    sscobj.conv_tol = 1e-12

    with tempfile.TemporaryDirectory() as d:
        p2g.write_gimic_nuclear_spin(mf, atoms, d)
        with open(os.path.join(d, 'XDENS_NUC_SPIN')) as f:
            nnuc = int(f.readline())
            listed = [int(x) for x in f.readline().split()]
            nresp = int(f.readline())
            data = np.loadtxt(f)
    assert nnuc == len(atoms) and listed == [a + 1 for a in atoms] and nresp == 1
    cmol, blocks, _ = p2g._to_gimic(mf)
    nao = cmol.nao
    dms = data.reshape(1 + nnuc, nao, nao).transpose(0, 2, 1)
    assert abs(dms[1:] - dms[1:].transpose(0, 2, 1)).max() < 1e-12

    # operators in GIMIC's basis: h_G = k k^T h (the inverse of the density scaling)
    order, scale = p2g._gimic_order_and_scale(cmol, blocks)

    def op(h):
        return (h * np.outer(scale, scale))[np.ix_(order, order)]
    nelec = np.sum(dms[0] * op(cmol.intor('int1e_ovlp')))
    ao = cmol.eval_gto('GTOval', cmol.atom_coords())
    kfile = np.zeros((3, 3))
    for k in range(3):
        for l in range(3):
            if l != k:
                kfile[l, k] = 8 * np.pi / 3 * np.sum(dms[1 + k].T * op(np.outer(ao[l], ao[l])))
    for k in range(3):
        for l in range(3):
            if l == k:
                continue
            ref = ssc_rhf.make_fc(sscobj, [(l, k)])[0][0, 0] / nist.ALPHA**4
            err = abs(kfile[l, k] - ref) / abs(ref)
            sym = abs(kfile[l, k] - kfile[k, l]) / abs(ref)
            worst, worst_sym = max(worst, err), max(worst_sym, sym)
            print('%-5s K(%d,%d)  Tr(D S) = %.8f  file %.8f  make_fc %.8f  deviation %.1e  K(L,K)-K(K,L) %.1e'
                  % (xc or 'hf', l + 1, k + 1, nelec, kfile[l, k], ref, err, sym))

# run(): the spin file is written with the others, and an export without
# --coupling does not leave the spin densities of an earlier calculation
with tempfile.TemporaryDirectory() as d:
    hf = scf.RHF(mol).run(conv_tol=1e-12)
    p2g.run(hf, d, atoms, coupling='fc')
    assert sorted(p.name for p in Path(d).iterdir()) == ['MOL', 'XDENS', 'XDENS_NUC', 'XDENS_NUC_SPIN']
    p2g.run(mf, d, atoms)
    assert sorted(p.name for p in Path(d).iterdir()) == ['MOL', 'XDENS', 'XDENS_NUC']
    try:
        p2g.run(mf, d, coupling='fc')
    except ValueError:
        pass
    else:
        raise AssertionError('coupling without nuclei was accepted')

sys.exit('FAILED' if worst > 3e-5 or worst_sym > 1e-9 else 0)
