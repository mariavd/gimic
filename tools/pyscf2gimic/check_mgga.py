#!/usr/bin/env python
"""Check of the meta-GGA export: the shieldings that GIMIC integrates from the
exported current density against the analytic ones of pyscf.prop.nmr.

    python check_mgga.py [--xc tpss] [--basis def2-svp] [--workdir DIR]

Water (RKS) and NH2 (UKS), both forms of the kinetic energy density
(--tau-gauge dobson and ms). Needs gimic-prepare in PATH and a
pyscf-properties with meta-GGA shieldings (the attribute tau_gauge of
nmr.RKS). Isotropic values and diagonal elements must agree to the accuracy
of GIMIC's integration grid (0.001 ppm for these molecules).
"""
import argparse
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from pyscf import dft, gto
from pyscf.prop import nmr  # noqa: F401  (adds mf.NMR)

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pyscf2gimic  # noqa: E402

MOLECULES = {
    'h2o': ('O 0.1 0.05 0.11; H 0.02 0.80 -0.47; H 0.16 -0.71 -0.50', 0),
    'nh2': ('N 0.1 0.05 0.08; H 0.02 0.85 -0.50; H 0.11 -0.75 -0.50', 1),
}


def gimic_shieldings(workdir, openshell):
    cmd = ['gimic-prepare', '--mode', 'shielding', '--no-vtu', '--no-magnetizability', '--yes']
    if openshell:
        cmd.append('--openshell')
    subprocess.run(cmd, cwd=workdir, check=True, capture_output=True)
    rows = []
    for line in (Path(workdir) / 'shielding' / 'shieldings.txt').read_text().splitlines():
        f = line.split()
        if len(f) >= 6 and f[0].isdigit():
            rows.append([float(x) for x in f[2:6]])
    return np.array(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    p.add_argument('--xc', default='tpss')
    p.add_argument('--basis', default='def2-svp')
    p.add_argument('--workdir')
    p.add_argument('--tol', type=float, default=2e-3, help='ppm')
    a = p.parse_args()
    base = Path(a.workdir or tempfile.mkdtemp(prefix='check_mgga_'))
    worst = 0.0
    for name, (atom, spin) in MOLECULES.items():
        mol = gto.M(atom=atom, basis=a.basis, spin=spin, verbose=0)
        mf = dft.UKS(mol) if spin else dft.RKS(mol)
        mf.xc = a.xc
        mf.grids.level = 5
        mf.conv_tol = 1e-11
        mf.kernel()
        for tau_gauge in pyscf2gimic.TAU_GAUGES:
            obj = mf.NMR()
            obj.tau_gauge = tau_gauge
            obj.conv_tol = 1e-10
            obj.max_cycle_cphf = 80
            ref = obj.kernel()
            ref = np.column_stack([ref[:, 0, 0], ref[:, 1, 1], ref[:, 2, 2],
                                   ref.trace(axis1=1, axis2=2) / 3])
            work = base / ('%s-%s' % (name, tau_gauge))
            work.mkdir(parents=True, exist_ok=True)
            pyscf2gimic.run(mf, work, tau_gauge=tau_gauge)
            got = gimic_shieldings(work, bool(spin))
            diff = abs(got - ref).max()
            worst = max(worst, diff)
            print('%-4s %-5s %-7s isotropic (analytic) %s   max |GIMIC - analytic| = %.1e ppm'
                  % (name, a.xc, tau_gauge, np.round(ref[:, 3], 4), diff))
    print('files in', base)
    if worst > a.tol:
        raise SystemExit('FAILED: %.1e ppm > %.1e' % (worst, a.tol))
    print('passed')


if __name__ == '__main__':
    main()
