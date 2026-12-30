#!/usr/bin/env python3
"""
check_xdensff: the finite-field current of xdensff.py and GIMIC against
linear response, in GIMIC itself.

In a weak field the current of a closed shell is linear in B, so j/|B| of
the keyword xdensff must tend to the current of the existing linear-response
code, with a difference of the order B^2. Two cases, each for a series of
field strengths:

atom      One centre with the gauge origin on it: London orbitals and the
          common gauge origin are the same thing. The reference is the
          usual XDENS file of pyscf2gimic.py (coupled-perturbed GIAO
          response, pyscf-properties), read by GIMIC with GIAO=on.
          Hartree-Fock and, with --xc, Kohn-Sham.

molecule  Common gauge origin off the atoms. The reference is the coupled
          response to 1/2 B.(L + sigma) of xdens2c.py (without its X2C
          core), read by GIMIC with xdens2c. Hartree-Fock, with and without
          the spin Zeeman term.

The finite-field densities come from self-consistent calculations in the
field, the references from response theory: the two share no equations.

Usage:
    check_xdensff.py --gimic /path/to/bin/gimic [--work DIR] [--xc PBE]
                     [--fields 0.02 0.01 0.005] [--atom-basis BASIS]
                     [--molecule-basis BASIS]
"""
import argparse
import importlib.util
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def load(name):
    spec = importlib.util.spec_from_file_location(name, HERE / (name + '.py'))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


xff = load('xdensff')
x2c = load('xdens2c')
p2g = xff.p2g

INPUT = """calc=cdens
title="check_xdensff"
basis="MOL"
{density}
Grid(file) {{
    file=points.grd
}}
Advanced {{
    vtu_format=ascii
    allow_common_origin=on
{extra}}}
"""


def gimic(binary, work, pts, density, extra=''):
    (work / 'gimic.inp').write_text(INPUT.format(density=density, extra=extra))
    (work / 'points.grd').write_text(''.join('%.12f %.12f %.12f\n' % tuple(p) for p in pts))
    (work / 'grid.1.ele').write_text('1 4 0\n1 1 2 3 4\n')
    r = subprocess.run([binary, 'gimic.inp'], cwd=work, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if r.returncode != 0:
        sys.exit('gimic failed in %s\n%s' % (work, r.stdout.decode(errors='replace')[-2000:]))
    block = (work / 'jvec.vtu').read_text().split('Name="vectors"')[1].split('>', 1)[1].split('</DataArray>')[0]
    return np.array(block.split(), dtype=float).reshape(-1, 3)


def points(mol, n=40, seed=1):
    """points at 0.3 to 3 bohr from the atoms"""
    rng = np.random.default_rng(seed)
    v = rng.normal(size=(n, 3))
    v *= (rng.uniform(0.3, 3.0, size=n) / np.linalg.norm(v, axis=1))[:, None]
    return mol.atom_coords()[rng.integers(mol.natm, size=n)] + v


def series(args, mol, work, pts, direction, linear, label, **kw):
    """j/|B| of xdensff for each field strength against the linear current"""
    out = []
    for b in args.fields:
        d = work / ('%s-B%g' % (label, b))
        mf = xff.field_scf(mol, b * direction, verbose=0, **kw)
        xff.export(mf, d)
        j = gimic(args.gimic, d, pts, 'xdensff="XDENS_FF"')
        out.append(float(abs(j - linear).max()))
    scale = float(abs(linear).max())
    print('%-34s largest current %.4f au/au' % (label, scale))
    for i, (b, e) in enumerate(zip(args.fields, out)):
        ratio = '' if i == 0 else '   ratio %.2f (B^2: %.2f)' % (out[i - 1] / e, (args.fields[i - 1] / b)**2)
        print('    |B| = %-8g au (%9.1f T)   max |j/B - linear| = %.3e%s' % (b, b * xff.AU_TESLA, e, ratio))
    return out


def check_atom(args, work):
    from pyscf import dft, gto, scf
    mol = gto.M(atom='Ne 0 0 0', basis=args.atom_basis, verbose=0)
    direction = np.array([1.0, 2.0, 2.0]) / 3
    pts = points(mol)
    magnet = 'magnet=[%.15f, %.15f, %.15f]' % tuple(direction)
    for xc in [None] + ([args.xc] if args.xc else []):
        if xc is None:
            mf = scf.RHF(mol)
        else:
            mf = dft.RKS(mol)
            mf.xc = xc
            mf.grids.level = 5
        mf.conv_tol, mf.conv_tol_grad = 1e-12, 1e-9
        mf.kernel()
        name = 'atom-' + (xc or 'hf')
        ref = work / (name + '-linear')
        ref.mkdir()
        p2g.run(mf, outdir=str(ref))
        linear = gimic(args.gimic, ref, pts, 'xdens="XDENS"\n' + magnet, '    GIAO=on\n    spherical=off\n')
        series(args, mol, work, pts, direction, linear, 'Ne %s, %s' % (xc or 'HF', args.atom_basis), xc=xc)


def check_molecule(args, work):
    from pyscf import gto, scf
    mol = gto.M(atom='O 0 0 0.117; H 0 0.757 -0.469; H 0 -0.757 -0.469', basis=args.molecule_basis, verbose=0)
    gauge = (0.3, -0.2, 0.5)
    direction = np.array([2.0, -1.0, 2.0]) / 3
    pts = points(mol)
    mf = scf.GHF(mol)
    mf.conv_tol, mf.conv_tol_grad = 1e-12, 1e-9
    mf.kernel()
    d0, d1, checks = x2c.x2c_response(mf, gauge)
    ref = work / 'molecule-linear'
    x2c._write(mf, ref, d0, d1, list(gauge), {'producer': 'check_xdensff', 'method': 'GHF'}, checks)
    magnet = 'magnet=[%.15f, %.15f, %.15f]' % tuple(direction)
    linear = gimic(args.gimic, ref, pts, 'xdens2c="XDENS_2C"\n' + magnet)
    for spin in (False, True):
        series(args, mol, work, pts, direction, linear,
               'H2O HF, %s, spin %s' % (args.molecule_basis, 'on' if spin else 'off'), gauge=gauge, spin=spin)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--gimic', required=True, help='the gimic launcher')
    ap.add_argument('--work', default=None, help='directory for the runs (default: a temporary one)')
    ap.add_argument('--fields', type=float, nargs='+', default=[0.02, 0.01, 0.005], help='|B| in au')
    ap.add_argument('--xc', default=None, help='also a Kohn-Sham functional for the atom')
    ap.add_argument('--atom-basis', default='cc-pvdz')
    ap.add_argument('--molecule-basis', default='6-31g*')
    args = ap.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(args.work or tmp)
        work.mkdir(parents=True, exist_ok=True)
        check_atom(args, work)
        check_molecule(args, work)


if __name__ == '__main__':
    main()
