#!/usr/bin/env python3
"""
Non-relativistic limit of the four-component current in GIMIC, point by point.

The speed of light is scaled by k in the four-component calculation (RMB,
London orbitals; format version 2). As k grows, the current tensor must
approach the one that GIMIC computes from a non-relativistic GIAO density
(pyscf2gimic, RHF): a different wave function, response solver and GIMIC
contraction. The leading difference is of order 1/c^2, so

    k^2 * max|T(4c, k) - T(NR)|

must tend to a constant. The last two scales also give an extrapolation to
k = infinity that removes this term. All currents are computed by GIMIC.

The small-component overlap scales as 1/c^2, so PySCF's absolute cutoff for
overlap eigenvalues (1e-6) would remove functions for large k; it is switched
off here.

Usage: check_xdens4c_nr_limit.py molecule.xyz workdir --gimic /path/to/gimic
           [--basis 6-31g*] [--scales 1 2 4 8]
"""
import argparse
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
INPUT = """calc=cdens
title="current at points"
basis="MOL"
{dens}
magnet={magnet}
Grid(file) {{
    file=points.grd
}}
Advanced {{
    vtu_format=ascii
    allow_common_origin=on
    screening=off
{extra}}}
"""


def load(name):
    spec = importlib.util.spec_from_file_location(name, HERE / (name + '.py'))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def gimic_tensor(gimic, folder, xyz, four_c):
    """T[point, current, field] from three GIMIC runs in folder"""
    t = np.empty((len(xyz), 3, 3))
    for b in range(3):
        run = folder / ('field-' + 'xyz'[b])
        run.mkdir()
        dens = 'xdens4c="XDENS4C"' if four_c else 'xdens="XDENS"'
        for name in ('MOL', 'XDENS4C' if four_c else 'XDENS'):
            os.symlink('../' + name, run / name)
        magnet = [0.0, 0.0, 0.0]
        magnet[b] = 1.0
        (run / 'gimic.inp').write_text(INPUT.format(
            dens=dens, magnet=magnet,
            extra='' if four_c else '    GIAO=on\n    spherical=off\n'))
        np.savetxt(run / 'points.grd', xyz, fmt='%.12f')
        # one dummy cell, so that jvec.vtu is written
        (run / 'grid.1.ele').write_text('1 4 0\n1 1 2 3 4\n')
        with open(run / 'gimic.out', 'w') as out:
            rc = subprocess.call([gimic, 'gimic.inp'], cwd=run, stdout=out, stderr=subprocess.STDOUT)
        if rc != 0:
            sys.exit('gimic returned %d, see %s' % (rc, run / 'gimic.out'))
        text = (run / 'jvec.vtu').read_text()
        block = text.split('Name="vectors"')[1].split('>', 1)[1].split('</DataArray>')[0]
        t[:, :, b] = np.array(block.split(), float).reshape(-1, 3)
    if not np.isfinite(t).all():
        sys.exit('non-finite current in %s' % folder)
    return t


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('xyz')
    ap.add_argument('workdir', type=Path)
    ap.add_argument('--gimic', required=True)
    ap.add_argument('--basis', default='6-31g*')
    ap.add_argument('--scales', type=float, nargs='+', default=[1, 2, 4, 8])
    args = ap.parse_args()

    from pyscf import gto, lib, scf
    scf.hf.remove_overlap_zero_eigenvalue = False
    p2g, x4c = load('pyscf2gimic'), load('xdens4c')
    gimic = os.path.abspath(args.gimic)
    args.workdir.mkdir(parents=True)
    mol = gto.M(atom=args.xyz, basis=args.basis, unit='Angstrom')
    xyz = x4c.reference_points(mol)

    mf = scf.RHF(mol)
    mf.conv_tol, mf.conv_tol_grad = 1e-13, 1e-9
    mf.kernel()
    nr = args.workdir / 'nr'
    nr.mkdir()
    p2g.run(mf, str(nr))
    t_nr = gimic_tensor(gimic, nr, xyz, False)
    print('NR RHF E = %.10f, max|T| = %.6f au, %d points' % (mf.e_tot, abs(t_nr).max(), len(xyz)))
    print('%6s %18s %14s %14s %10s' % ('k', 'E(DHF)', 'max|dT|', 'k^2 max|dT|', 'residual'))

    c0, rows = lib.param.LIGHT_SPEED, []
    for k in args.scales:
        lib.param.LIGHT_SPEED = c0 * k
        try:
            dhf = scf.dhf.DHF(mol)
            dhf.conv_tol, dhf.conv_tol_grad = 1e-12, 1e-7
            dhf.kernel()
            folder = args.workdir / ('c-times-%g' % k)
            info = x4c.export(dhf, str(folder))
        finally:
            lib.param.LIGHT_SPEED = c0
        t = gimic_tensor(gimic, folder, xyz, True)
        d = float(abs(t - t_nr).max())
        res = max(info['checks']['response_relative_residual'])
        rows.append({'k': k, 'e_dhf': float(dhf.e_tot), 'max_dT': d, 'k2_max_dT': d * k * k, 'residual': res,
                     'T': t.tolist()})
        print('%6g %18.10f %14.4e %14.4e %10.1e' % (k, dhf.e_tot, d, d * k * k, res), flush=True)
    if len(rows) > 1:
        (k1, t1), (k2, t2) = [(r['k'], np.array(r['T'])) for r in rows[-2:]]
        limit = (k2**2 * t2 - k1**2 * t1) / (k2**2 - k1**2)
        print('extrapolated from k = %g and %g: max|dT| = %.4e au' % (k1, k2, abs(limit - t_nr).max()))
    with open(args.workdir / 'nr-limit.json', 'w') as f:
        json.dump({'basis': args.basis, 'e_rhf': float(mf.e_tot), 'points_bohr': xyz.tolist(),
                   'T_nr': t_nr.tolist(), 'runs': rows}, f, indent=1, allow_nan=False)


if __name__ == '__main__':
    main()
