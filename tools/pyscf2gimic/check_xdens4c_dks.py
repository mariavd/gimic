#!/usr/bin/env python3
"""
Check of the four-component export for a Kohn-Sham reference (experimental).

The current operator does not contain the exchange-correlation functional,
so xdens4c.py writes a Dirac-Kohn-Sham current with the formulas of
Hartree-Fock; the functional enters only through the first-order density
(kernel of the spin-density response and, for RMB or London orbitals, the
exchange-correlation terms of the field-dependent basis, in
pyscf.prop.nmr.dks). The Biot-Savart integral of the current must then
give the analytic shieldings of pyscf.prop.nmr.DKS,

    sigma_ba(K) = alpha^2 int eps_amn (r - R_K)_m T_nb / |r - R_K|^3 dr,

for every functional class, which this script tests for H2O with LDA, PBE,
PBE0, CAM-B3LYP and TPSS (both gauge-invariant forms of the kinetic energy
density), RMB and RKB with London orbitals. A missing term of the
field-dependent basis in either code would show here.

    check_xdens4c_dks.py [--basis sto-3g] [--grid 6]

H2O/STO-3G, level 6 grid without pruning (22 December 2026, PySCF 2.15.1,
pyscf-properties 12ab47c): largest difference over all tensor elements
1.6e-6 ppm (O) and 2.7e-7 ppm (H) for all six cases. The same on
24 December 2026 (pyscf-properties f3384d9) with CAM-B3LYP and TPSS added,
twelve cases.
"""
import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import xdens4c  # noqa: E402

H2O = 'O 0 0 0; H 0.757 0.587 0; H -0.757 0.587 0'
TOL_PPM = 1e-4


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--basis', default='sto-3g')
    ap.add_argument('--grid', type=int, default=6, help='level of the integration grid')
    args = ap.parse_args()
    from pyscf import dft, gto
    from pyscf.data import nist
    from pyscf.prop import nmr

    mol = gto.M(atom=H2O, basis=args.basis, verbose=0)
    grid = dft.gen_grid.Grids(mol)
    grid.level, grid.prune = args.grid, None
    grid.build()
    ok = True
    for xc, tau_gauge in (('lda,vwn', None), ('pbe', None), ('pbe0', None), ('camb3lyp', None),
                          ('tpss', 'dobson'), ('tpss', 'ms')):
        mf = dft.dks.DKS(mol)
        mf.xc = xc
        mf.grids.level = 3
        mf.conv_tol, mf.conv_tol_grad = 1e-12, 1e-7
        mf.kernel()
        for balance in ('RMB', 'RKB'):
            obj = nmr.DKS(mf)
            obj.mb, obj.gauge_orig, obj.cphf, obj.conv_tol, obj.verbose = balance, None, True, 1e-10, 0
            kw = {}
            if tau_gauge:
                obj.tau_gauge = tau_gauge
                kw['tau_gauge'] = tau_gauge
            sigma = obj.kernel()
            dm1, _ = xdens4c.solve_response(mf, None, balance, **kw)
            t = xdens4c.tensor_from_spinors(mol, dm1, grid.coords, mf.make_rdm1(), None, balance)
            err = []
            for k in range(mol.natm):
                r = grid.coords - mol.atom_coord(k)
                f = r / (np.linalg.norm(r, axis=1)**3)[:, None]
                s = nist.ALPHA**2 * 1e6 * np.einsum('p,amn,pm,pnb->ba', grid.weights, xdens4c.EPS, f, t)
                err.append(float(abs(s - sigma[k]).max()))
            good = max(err) < TOL_PPM
            ok = ok and good
            print('%-12s %s London   isotropic %s   integrated - analytic, ppm: %s   %s'
                  % (xc + (' ' + tau_gauge if tau_gauge else ''), balance, ' '.join('%10.4f' % x for x in np.einsum('kii->k', sigma) / 3),
                     ' '.join('%.1e' % x for x in err), 'ok' if good else 'FAILED'))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
