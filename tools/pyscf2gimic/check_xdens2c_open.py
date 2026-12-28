#!/usr/bin/env python3
"""
Checks of the open-shell X2C producer of xdens2c_open.py (experimental).

1. One-electron atoms (H, N6+): g against the exact value of the Dirac
   equation, 2 (1 + 2 sqrt(1 - (Z alpha)^2)) / 3.
2. NH2 in a general orientation: the molecule shifted and rotated. g and the
   current density tensors (orbital part and zero-field currents, at points
   that move with the molecule) must follow.
3. The same against the four-component calculation: g, and the currents
   against those of the two-component form of the four-component state
   (same current operator, so the difference is that of the Hamiltonians).
   Also with screened spin-orbit coupling.

With --xc the checks 2 and 3 are done with that functional (generalised
Kohn-Sham and Dirac-Kohn-Sham; LDA, GGA or a global hybrid) and check 1,
which has no exact value then, is left out. With --triplet the molecule of
the checks 2 and 3 is CH2 in its triplet ground state (S = 1).

    check_xdens2c_open.py [--basis unc-sto-3g] [--skip-4c] [--xc LDA] [--grid 3] [--triplet]
"""
import argparse
import importlib.util
import sys
from pathlib import Path

import numpy as np

_spec = importlib.util.spec_from_file_location(
    'xdens2c_open', Path(__file__).resolve().parent / 'xdens2c_open.py')
xo = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(xo)

GEOMETRY = np.array([[0.09448631, -0.20786988, 0.15117809],      # bohr
                     [-1.35912553, 0.20305301, 1.28661304],
                     [-0.23885175, -1.93885769, -0.52972588]])
POINTS = np.array([[0.5, 0.3, -0.4], [1.5, -0.7, 0.9], [-0.8, 0.2, 1.1], [0.1, -1.6, 0.3]])
TOL_ATOM = 1e-8
TOL_MOVED = 1e-7
TOL_ROTATED_GRID = 1e-4       # Kohn-Sham: the integration grid does not turn with the molecule


# CH2 in its triplet ground state, general orientation (bohr)
GEOMETRY_CH2 = np.array([[-0.13228083, 0.17007535, 0.22676713],
                         [-1.00599010, 1.44717234, -1.06367517],
                         [-0.05735778, 0.06056065, 2.23723463]])
TRIPLET = False


def nh2(basis, rot=np.eye(3), shift=np.zeros(3)):
    """the molecule of the checks 2 and 3: NH2, or CH2 with --triplet"""
    from pyscf import gto
    if TRIPLET:
        return gto.M(atom=[[s, x] for s, x in zip('CHH', GEOMETRY_CH2 @ rot.T + shift)], unit='Bohr',
                     basis=basis, spin=2, verbose=0)
    return gto.M(atom=[[s, x] for s, x in zip('NHH', GEOMETRY @ rot.T + shift)], unit='Bohr',
                 basis=basis, spin=1, verbose=0)


def tensors(mol, p0, p1, fields, directions, xyz):
    """T_orb[point, a, b] and J[point, a, u] per unit of spin"""
    ref = [xo.current_from_spinors(mol, p0[i], p1[i], fields[i], xyz) for i in range(3)]
    t = np.einsum('bi,ipa->pab', np.linalg.inv(fields), np.array([r[1] for r in ref]))
    j = np.einsum('ui,ipa->pau', np.linalg.inv(directions), np.array([r[0] for r in ref])) / (mol.spin * .5)
    return t, j


def x2c_run(mol, xyz, screening='none', xc=None, grid=None):
    d = xo.x2c_driver(mol, screening, xc, grid)
    d.kernel()
    p0 = np.array([xo.x2c.pauli_parts(mf.make_rdm1()) for mf in d.mfs])
    p1 = np.array([xo.x2c.pauli_parts(d.response(i)._with_setup().density_response(d.mo1[i]))
                   for i in range(3)])
    return (d.g,) + tensors(mol, p0, p1, d.fields, d.directions, xyz)


def shifts(g):
    return (np.sqrt(np.linalg.eigvalsh(g @ g.T)) - 2) * 1e6


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--basis', default='unc-sto-3g')
    ap.add_argument('--skip-4c', action='store_true')
    ap.add_argument('--xc', default=None, help='Kohn-Sham functional instead of Hartree-Fock')
    ap.add_argument('--grid', type=int, default=3, help='PySCF grid level for --xc (default 3)')
    ap.add_argument('--triplet', action='store_true', help='checks 2 and 3 with triplet CH2 (S = 1)')
    a = ap.parse_args()
    global TRIPLET
    TRIPLET = a.triplet
    name = 'CH2 (triplet)' if TRIPLET else 'NH2'
    ks = (a.xc, a.grid) if a.xc else (None, None)
    from pyscf import gto, lib, scf
    from pyscf.prop.nmr import dhf_ku
    # PySCF 2.13-2.15: the overlap cutoff of DHF breaks the kinetic balance
    if hasattr(scf.hf, 'remove_overlap_zero_eigenvalue'):
        scf.hf.remove_overlap_zero_eigenvalue = False
    ok = True

    alpha = 1 / lib.param.LIGHT_SPEED
    for sym, z in (() if a.xc else (('H', 1), ('N', 7))):
        basis = {sym: [[0, [z * z * 0.02 * 2.2**k, 1.0]] for k in range(20)]}
        mol = gto.M(atom=sym + ' 0.3 -0.2 0.5', basis=basis, charge=z - 1, spin=1, verbose=0)
        d = xo.x2c_driver(mol, 'none')
        d.axes = 'lab'
        d.zero_field()
        exact = 2 * (1 + 2 * np.sqrt(1 - (z * alpha)**2)) / 3
        err = abs(d.g - exact * np.eye(3)).max()
        ok &= bool(err < TOL_ATOM)
        print('one electron, Z = %d: g = %.10f, exact %.10f, error %.1e' % (z, d.g[0, 0], exact, err))

    g, t, j = x2c_run(nh2(a.basis), POINTS, 'none', *ks)
    print('%s %s %s, X2C: g - 2 (principal values, ppm) %s'
          % (name, a.xc or 'HF', a.basis, shifts(g).round(1)))
    shift = np.array([4.0, -3.0, 6.0])
    g2, t2, j2 = x2c_run(nh2(a.basis, shift=shift), POINTS + shift, 'none', *ks)
    err = [abs(g2 - g).max(), abs(t2 - t).max(), abs(j2 - j).max()]
    ok &= bool(max(err) < TOL_MOVED)
    print('shifted by %s bohr: g %.1e, orbital current %.1e (of %.2f), zero-field current %.1e au'
          % (shift, err[0], err[1], abs(t).max(), err[2]))
    c, s = np.cos(0.6), np.sin(0.6)
    rot = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]]) @ np.array([[1, 0, 0], [0, 0.8, -0.6], [0, 0.6, 0.8]])
    g3, t3, j3 = x2c_run(nh2(a.basis, rot), POINTS @ rot.T, 'none', *ks)

    def turned(m):
        return np.einsum('ia,...ab,jb->...ij', rot, m, rot)
    err = [abs(turned(g) - g3).max(), abs(turned(t) - t3).max(), abs(turned(j) - j3).max()]
    ok &= bool(max(err) < (TOL_ROTATED_GRID if a.xc else TOL_MOVED))
    print('rotated: g %.1e, orbital current %.1e, zero-field current %.1e au%s'
          % (tuple(err) + ((' (limited by the integration grid)',) if a.xc else ('',))))

    if not a.skip_4c:
        mol = nh2(a.basis)
        if a.xc:
            from pyscf.prop.nmr import dks_ku
            p = dks_ku.PNMR(mol, a.xc)
            p.grids_level = a.grid
        else:
            p = dhf_ku.PNMR(mol)
        p.verbose = 0
        p.kernel()
        p0, p1, back = xo.fourc_determinants(p)
        t4, j4 = tensors(mol, p0, p1, p.fields, p.directions, POINTS)
        print('four-component: g - 2 (ppm) %s' % shifts(p.g).round(1))
        for screening in xo.x2c.SCREENINGS:
            gs, ts, js = (g, t, j) if screening == 'none' else x2c_run(mol, POINTS, screening, *ks)
            print('X2C, screening %-4s: g - 2 (ppm) %s; currents against the two-component form of 4c: '
                  'orbital part %.2f %%, zero-field %.2f %% (rms)'
                  % (screening, shifts(gs).round(1), 100 * np.linalg.norm(ts - t4) / np.linalg.norm(t4),
                     100 * np.linalg.norm(js - j4) / np.linalg.norm(j4)))
    print('passed' if ok else 'FAILED')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
