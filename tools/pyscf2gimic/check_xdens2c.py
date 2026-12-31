#!/usr/bin/env python3
"""
Compare the two-component Pauli current with the four-component current of
the same calculation: the picture-change error of the non-relativistic
current operator (doc/two-component-density-format.md).

One four-component HF or DFT calculation with coupled response gives both
sets of densities. The current density tensors are compared in shells around
each nucleus, and, for the bonds asked for, as the current through the half
plane that cuts the bond at its midpoint. With --export the files for GIMIC
are written to outdir/4c (XDENS4C) and outdir/2c (XDENS_2C).

With --x2c the spin-orbit X2C calculation with London orbitals (producer
x2c-giao of xdens2c.py) is done too, and its Pauli current is compared with
both: x2c - 2c is the error of the X2C Hamiltonian; the picture-change error of the
current operator largely cancels. --spin-free leaves the spin-orbit
coupling out of the X2C calculation, --screening none leaves the screening
of the spin-orbit coupling out (default: snso).
--picture-change also transforms the X2C densities back to four-component
form (xdens2c.py --picture-change) and compares that current, x2c_4c, with
the four-component one. --densities reads
the four-component densities from the densities.npz of an earlier run.

    check_xdens2c.py hbr.xyz outdir --basis unc-cc-pvdz [--xc PBE] [--grid 5]
                     [--bond 1 2 ...] [--normal 0 0 1] [--export]
                     [--x2c [--spin-free] [--screening none] [--picture-change]]
                     [--densities FILE]

The half plane starts on the bond and extends along +n x d and along
-n x d (two numbers), where d is the bond direction and n the field
direction (--normal); its height is along the field.
"""
import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np

_spec = importlib.util.spec_from_file_location('xdens2c', Path(__file__).resolve().parent / 'xdens2c.py')
x2c = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(x2c)
x4c = x2c.x4c

AU2NAT = 28.179409     # nA/T per au of current per unit field
SHELLS = (0.01, 0.03, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0)
BATCH = 1000


class Currents:
    """T_ab at points: four-component, two-component total, orbital, spin,
    and with px the X2C total, orbital, spin; with fourc_x = (pmol, dm0,
    dm1) of xdens2c.x2c_giao_fourc the four-component current of the X2C
    densities, x2c_4c"""
    def __init__(self, mol, dm0, dm1, p, balance, px=None, fourc_x=None):
        self.mol, self.dm0, self.dm1, self.balance = mol, dm0, dm1, balance
        self.fourc_x = fourc_x
        self.names = ['4c', '2c', '2c_orbital', '2c_spin']
        self.pauli = [p]
        if px is not None:
            self.names += ['x2c', 'x2c_orbital', 'x2c_spin']
            self.pauli.append(px)
        if fourc_x is not None:
            self.names.append('x2c_4c')

    def __call__(self, xyz):
        out = []
        for i in range(0, len(xyz), BATCH):
            r = xyz[i:i + BATCH]
            t4 = x4c.tensor_from_spinors(self.mol, self.dm1, r, self.dm0, None, self.balance)
            t = [t4]
            for p in self.pauli:
                orb = p.copy()
                orb[:, 1:] = 0
                total, to = (x2c.tensor_from_spinors(self.mol, q, r) for q in (p, orb))
                t += [total, to, total - to]
            if self.fourc_x is not None:
                pmol, d0x, d1x = self.fourc_x
                t.append(x4c.tensor_from_spinors(pmol, d1x, r, d0x, None, 'RMB'))
            out.append(np.array(t))
        return np.concatenate(out, axis=1)


def rms(x):
    return float(np.sqrt(np.mean(np.sum(np.abs(x)**2, axis=(1, 2)))))


def shells(mol, currents, npt=200, seed=1):
    rng = np.random.default_rng(seed)
    coords = mol.atom_coords()
    rows = []
    for ia in range(mol.natm):
        for r in SHELLS:
            v = rng.normal(size=(npt, 3))
            pts = coords[ia] + r * v / np.linalg.norm(v, axis=1)[:, None]
            # points nearer to another nucleus belong to that one
            d = np.linalg.norm(pts[:, None] - coords, axis=2)
            pts = pts[d.argmin(axis=1) == ia]
            if len(pts) < 20:
                continue
            t = dict(zip(currents.names, currents(pts)))
            t4, t2, to, ts = (t[k] for k in ('4c', '2c', '2c_orbital', '2c_spin'))
            rows.append({'atom': ia + 1, 'symbol': mol.atom_pure_symbol(ia), 'r_bohr': r, 'points': len(pts),
                         'rms_4c': rms(t4), 'rms_spin': rms(ts), 'rms_2c_minus_4c': rms(t2 - t4),
                         'rms_orbital_minus_4c': rms(to - t4), 'max_2c_minus_4c': float(abs(t2 - t4).max())})
            if 'x2c' in t:
                rows[-1].update(rms_x2c_minus_2c=rms(t['x2c'] - t2), rms_x2c_minus_4c=rms(t['x2c'] - t4),
                                rms_x2c_spin=rms(t['x2c_spin']), rms_x2c_spin_minus_2c_spin=rms(t['x2c_spin'] - ts))
            if 'x2c_4c' in t:
                rows[-1].update(rms_x2c_4c_minus_4c=rms(t['x2c_4c'] - t4))
    return rows


def bond_strength(mol, currents, i, j, normal, length=10.0, height=10.0, n=60):
    """nA/T through the half planes at the midpoint of the bond i-j, on
    either side of it"""
    ri, rj = mol.atom_coord(i), mol.atom_coord(j)
    d = (rj - ri) / np.linalg.norm(rj - ri)
    e = np.array(normal, float)
    e /= np.linalg.norm(e)
    if abs(e @ d) > 1e-6:
        raise ValueError('the field must be perpendicular to the bond')
    out = np.cross(e, d)
    x, w = np.polynomial.legendre.leggauss(n)
    u, wu = 0.5 * (x + 1), 0.5 * w                    # 0..1, dense near the bond
    s, ws = length * u**2, wu * 2 * length * u
    z, wz = height * x**3, w * 3 * height * x**2
    ss, zz = np.meshgrid(s, z, indexing='ij')
    weight = np.outer(ws, wz).ravel()
    res = {}
    for side in (1, -1):
        pts = 0.5 * (ri + rj) + side * ss.ravel()[:, None] * out + zz.ravel()[:, None] * e
        t = currents(pts)
        flux = np.einsum('qpab,p,a,b->q', t, weight, d, e) * AU2NAT
        res['+' if side == 1 else '-'] = dict(zip(currents.names, map(float, flux)))
    return res


def model(mol, a):
    """What the saved four-component densities belong to."""
    return dict(x2c.model_fingerprint(mol, a.xc, a.grid), balance=a.balance.upper())


def four_component(mol, a, outdir):
    """dm0, dm1 (4c), P^k (2c), energy and checks of one calculation"""
    from pyscf import dft, scf
    mf = scf.dhf.DHF(mol) if a.xc is None else dft.dks.DKS(mol)
    if a.xc is not None:
        mf.xc = a.xc
        mf.grids.level = a.grid
    mf.conv_tol, mf.conv_tol_grad = 1e-12, 1e-7
    mf.kernel()

    # the response is solved once and used for all that follows
    solve, cache = x4c.solve_response, {}

    def solve_once(*args, **kwargs):
        if not cache:
            cache['r'] = solve(*args, **kwargs)
        return cache['r'][0], dict(cache['r'][1])
    x4c.solve_response = solve_once
    try:
        d0, d1, checks = x2c.fourc_response(mf, None, a.balance)
        p = np.array([x2c.pauli_parts(d) for d in (d0, *d1)])
        dm1 = cache['r'][0]
        np.savez(outdir / 'densities.npz', p=p, dm0=mf.make_rdm1(), dm1=dm1, model=json.dumps(model(mol, a)))
        if a.export:
            x4c.export(mf, outdir / '4c', None, a.balance)
            x2c.export_4c(mf, outdir / '2c', None, a.balance)
    finally:
        x4c.solve_response = solve      # a second call in one interpreter solves again
    return mf.make_rdm1(), dm1, p, float(mf.e_tot), checks


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('xyz')
    ap.add_argument('outdir')
    ap.add_argument('--basis', required=True)
    ap.add_argument('--charge', type=int, default=0)
    ap.add_argument('--xc', default=None)
    ap.add_argument('--grid', type=int, default=5)
    ap.add_argument('--balance', type=str.upper, choices=('RMB', 'RKB'), default='RMB')
    ap.add_argument('--bond', type=int, nargs=2, action='append', default=[], metavar=('I', 'J'))
    ap.add_argument('--normal', type=float, nargs=3, default=(0, 0, 1))
    ap.add_argument('--export', action='store_true', help='also write the files for GIMIC')
    ap.add_argument('--x2c', action='store_true', help='also compare an X2C calculation')
    ap.add_argument('--spin-free', action='store_true', help='--x2c without spin-orbit coupling')
    ap.add_argument('--screening', choices=x2c.SCREENINGS, default=None,
                    help='--x2c with this screening (default: %s)' % x2c.DEFAULT_SCREENING)
    ap.add_argument('--picture-change', action='store_true',
                    help='--x2c: also the X2C densities in four-component form')
    ap.add_argument('--densities', default=None, help='densities.npz of an earlier run of the same calculation')
    a = ap.parse_args()
    if a.densities and a.export:
        ap.error('--export needs the four-component calculation, not --densities')
    if (a.spin_free or a.picture_change or a.screening is not None) and not a.x2c:
        ap.error('--spin-free, --screening and --picture-change go with --x2c')
    if a.spin_free and a.picture_change:
        ap.error('--picture-change needs spin-orbit coupling')
    from pyscf import gto
    mol = gto.M(atom=a.xyz, basis=a.basis, charge=a.charge, unit='Angstrom')
    outdir = Path(a.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    if a.densities:
        with np.load(a.densities) as f:
            dm0, dm1, p = f['dm0'], f['dm1'], f['p']
            saved = json.loads(str(f['model'])) if 'model' in f else None
        if p.shape[-1] != mol.nao or dm0.shape[-1] != 2 * mol.nao_2c():
            ap.error('%s is for another basis set' % a.densities)
        if saved is None:
            ap.error('%s does not say which molecule and method it belongs to (written before 31 December '
                     '2026): run the four-component calculation again' % a.densities)
        now = model(mol, a)
        changed = [k for k in now if saved.get(k) != now[k]]
        if changed:
            ap.error('%s is for another calculation (%s differ)' % (a.densities, ', '.join(changed)))
        energy, checks = None, {}
    else:
        dm0, dm1, p, energy, checks = four_component(mol, a, outdir)
    px = fourc_x = None
    if a.x2c:
        mx = x2c.x2c_scf(mol, a.xc, a.grid, a.spin_free, a.screening or x2c.DEFAULT_SCREENING)
        print('X2C energy %.8f' % mx.e_tot, flush=True)
        d0, d1, checks['x2c'] = x2c.x2c_giao_response(mx)
        checks['x2c']['scf_energy'] = float(mx.e_tot)
        px = np.array([x2c.pauli_parts(d) for d in (d0, *d1)])
        np.savez(outdir / 'x2c_densities.npz', p=px)
        if a.picture_change:
            fourc_x = x2c.x2c_giao_fourc(mx, d0, d1)

    cur = Currents(mol, dm0, dm1, p, a.balance, px, fourc_x)
    res = {'xc': a.xc or 'HF', 'basis': a.basis, 'balance': a.balance, 'energy': energy,
           'checks': checks, 'shells': shells(mol, cur), 'bonds': {}}
    if energy is not None:
        print('\n4c energy %.8f, back transformation %.1e' % (energy, checks['back_transformation_error']))
    print('RMS over a sphere of the norm of the tensor, au')
    print('%4s %7s %6s %12s %12s %12s %12s %10s' % ('atom', 'r/bohr', 'points', '4c', '2c spin', '2c - 4c',
                                                  'orb. - 4c', '(2c-4c)/4c'))
    for r in res['shells']:
        print('%2s%-2d %7.2f %6d %12.4e %12.4e %12.4e %12.4e %9.3f%%'
              % (r['symbol'], r['atom'], r['r_bohr'], r['points'], r['rms_4c'], r['rms_spin'], r['rms_2c_minus_4c'],
                 r['rms_orbital_minus_4c'], 100 * r['rms_2c_minus_4c'] / r['rms_4c']))
    if px is not None:
        print('%4s %7s %12s %12s %12s %12s' % ('atom', 'r/bohr', 'x2c - 2c', '(x2c-2c)/4c', 'x2c - 4c', 'x2c spin'))
        for r in res['shells']:
            print('%2s%-2d %7.2f %12.4e %11.3f%% %12.4e %12.4e'
                  % (r['symbol'], r['atom'], r['r_bohr'], r['rms_x2c_minus_2c'],
                     100 * r['rms_x2c_minus_2c'] / r['rms_4c'], r['rms_x2c_minus_4c'], r['rms_x2c_spin']))
    if fourc_x is not None:
        print('X2C with the Pauli current (x2c) and in four-component form (x2c_4c), relative to 4c')
        print('%4s %7s %14s %14s' % ('atom', 'r/bohr', '(x2c-4c)/4c', '(x2c_4c-4c)/4c'))
        for r in res['shells']:
            print('%2s%-2d %7.2f %13.4f%% %13.4f%%' % (r['symbol'], r['atom'], r['r_bohr'],
                                                     100 * r['rms_x2c_minus_4c'] / r['rms_4c'],
                                                     100 * r['rms_x2c_4c_minus_4c'] / r['rms_4c']))
    for i, j in a.bond:
        b = {n: bond_strength(mol, cur, i - 1, j - 1, a.normal, n=n) for n in (40, 60)}
        res['bonds']['%d-%d' % (i, j)] = b
        for side in '+-':
            for n in b:
                print('bond %d-%d, side %s, %d points: %s nA/T' % (i, j, side, n, '  '.join(
                    '%s %.5f' % kv for kv in b[n][side].items())))
    (outdir / 'compare.json').write_text(json.dumps(res, indent=1) + '\n')


if __name__ == '__main__':
    main()
