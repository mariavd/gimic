#!/usr/bin/env python3
"""pyscf2nics: NICS values and the induced magnetic field from PySCF.

Computes the shielding tensor at points without a nucleus (nucleus-independent
chemical shifts, NICS) with London orbitals, as mpshift does for the $nics
points of Turbomole. Hartree-Fock and DFT, closed and open shell.

    pyscf2nics.py benzene.xyz --ring 1-6                  # NICS(0) and NICS(1)
    pyscf2nics.py benzene.xyz --ring 1-6 --ring 5-10 --heights 0 0.5 1 1.7
    pyscf2nics.py benzene.xyz --points points.txt         # any points
    pyscf2nics.py benzene.xyz --grid 0.5 --margin 3       # box, for ParaView

--ring takes the atoms of a ring, numbered from 1 as in the xyz file. The
points lie above the centre of the ring (mean position of the atoms) on the
normal of the plane fitted to them. --points reads one point per line (three
numbers; further columns and lines starting with # are ignored), or the $nics
block of a file written by "nics2vti.py grid" or of a Turbomole control file.
The options can be combined. Lengths are in Angstrom, or in bohr with --bohr;
a $nics block is always in bohr.

The results are printed (up to 200 points) and written in the layout of
Turbomole, so that nics2vti.py turns them into a file for ParaView:

    nics_pyscf         points (bohr), isotropic value, anisotropy,
                       paramagnetic term, diagonal of the tensor
    nicstensor_pyscf   the full tensors
    nics.coord         the molecule

All values are minus the shielding in ppm: negative means shielded (aromatic
ring, inside). In the tensors the row is the component of the induced field
and the column the direction of the external field.

From Python, after a converged SCF:

    import pyscf2nics
    t, para = pyscf2nics.nics_tensors(mf, points)   # points in bohr
"""
import argparse
import os
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from pyscf import dft, gto, lib, scf
from pyscf.data import nist

import pyscf2gimic

BOHR = lib.param.BOHR
PRINT_MAX = 200


def _shieldings(mol, d0, d1, points):
    """Shielding tensors [point, field, moment] in atomic units and their
    paramagnetic parts; the expressions of pyscf.prop.nmr.rhf.dia and para,
    which depend on the nucleus only through its position."""
    mol = mol.copy()       # the operator origin is stored in mol
    total = np.empty((len(points), 3, 3))
    para = np.empty((len(points), 3, 3))
    for n, r in enumerate(points):
        with mol.with_rinv_origin(r):
            e = lib.einsum('xij,ij->x', mol.intor('int1e_giao_a11part', comp=9), d0).reshape(3, 3)
            e = e - np.eye(3) * e.trace()
            e += lib.einsum('xij,ij->x', mol.intor('int1e_a01gp', comp=9), d0).reshape(3, 3)
            h01 = mol.intor_asymmetric('int1e_prinvxp', 3)
        # d1 is antisymmetric: both halves of the response at once
        para[n] = lib.einsum('xji,yij->xy', d1, h01)
        total[n] = e + para[n]
    return total, para


def nics_tensors(mf, points, tau_gauge='dobson', mo10=None):
    """NICS tensors at points (bohr, shape (n, 3)) from a converged RHF, RKS,
    UHF or UKS object. Returns two arrays (n, 3, 3) in ppm: the tensor
    and its paramagnetic term (with London orbitals). Element [n, i, j] is the component
    i of the induced field for a unit external field along j, that is minus
    the shielding, sigma[j, i] of pyscf.prop.nmr.

    mo10: the response from pyscf2gimic.solve_giao_response, if it is there
    already. tau_gauge: meta-GGA functionals, see that function."""
    pyscf2gimic._check_reference(mf)
    points = np.asarray(points, dtype=float).reshape(-1, 3)
    if not np.isfinite(points).all():
        raise ValueError('points: finite numbers')
    if mo10 is None:
        mo10 = pyscf2gimic.solve_giao_response(mf, tau_gauge)
    d0 = pyscf2gimic._total_density(mf)
    d1 = pyscf2gimic.perturbed_densities(mf, mo10)
    if pyscf2gimic.is_open_shell(mf):
        d1 = d1[0] + d1[1]
    # one thread per batch of points: faster than threads inside the small
    # one-electron integrals
    nproc = lib.num_threads()
    batches = np.array_split(points, max(1, min(len(points), 4 * nproc)))
    with lib.with_omp_threads(1):
        with ThreadPoolExecutor(nproc) as pool:
            res = list(pool.map(lambda p: _shieldings(mf.mol, d0, d1, p), batches))
    ppm = nist.ALPHA**2 * 1e6
    return tuple(-ppm * np.concatenate([r[k] for r in res]).transpose(0, 2, 1) for k in (0, 1))


def anisotropy(t):
    """as in the nics_* files of Turbomole: minus sqrt(((a-b)^2 + (b-c)^2 +
    (c-a)^2)/2) for the principal values a, b, c of the symmetric part"""
    w = np.linalg.eigvalsh(0.5 * (t + t.T))
    return -np.sqrt(0.5 * sum((w[i] - w[i - 1]) ** 2 for i in range(3)))


def ring_points(coords, atoms, heights):
    """points (and the unit normal) above the centre of the ring of the given
    0-based atoms; the normal points to the side from which the atoms, in the
    order given, run anticlockwise"""
    r = coords[atoms]
    centre = r.mean(axis=0)
    s, vt = np.linalg.svd(r - centre)[1:]
    if s[1] < 1e-3 * s[0]:
        raise ValueError('the atoms of the ring lie on a line')
    normal = vt[2]
    turn = sum(np.cross(r[i - 1] - centre, r[i] - centre) for i in range(len(r)))
    if turn.dot(normal) < 0:
        normal = -normal
    return centre + np.outer(heights, normal), normal


def grid_points(coords, spacing, margin):
    """regular box around the molecule, as nics2vti.py grid; x runs fastest"""
    lo, hi = coords.min(axis=0) - margin, coords.max(axis=0) + margin
    n = np.rint((hi - lo) / spacing).astype(int) + 1
    ax = [0.5 * (lo[k] + hi[k]) + (np.arange(n[k]) - 0.5 * (n[k] - 1)) * spacing for k in range(3)]
    z, y, x = np.meshgrid(ax[2], ax[1], ax[0], indexing='ij')
    return np.column_stack([x.ravel(), y.ravel(), z.ravel()])


def read_points(path, scale):
    """points of a text file in bohr; scale converts plain points, the $nics
    block of a Turbomole file is in bohr"""
    with open(path) as f:
        lines = f.read().splitlines()
    if any(line.startswith('$') for line in lines):
        block, inside = [], False
        for line in lines:
            if line.startswith('$'):
                inside = line.split()[0] == '$nics'
            elif inside:
                block.append(line)
        lines, scale = block, 1.0
    pts = []
    for line in lines:
        w = line.split()
        if not w or w[0].startswith('#'):
            continue
        try:
            pts.append([float(x) for x in w[:3]])
        except ValueError:
            pts.append([])
        if len(pts[-1]) != 3:
            raise ValueError('%s: expected three numbers in "%s"' % (path, line))
    if not pts:
        raise ValueError('no points in %s' % path)
    return np.array(pts) * scale


def parse_atoms(text, natm):
    """'1-4,8,9' -> 0-based atoms"""
    atoms = []
    for part in text.split(','):
        a, _, b = part.partition('-')
        try:
            a, b = int(a), int(b or a)
        except ValueError:
            raise ValueError('--ring %s: expected atom numbers such as 1-6 or 1,2,5,7' % text) from None
        atoms += range(a - 1, b)
    if len(set(atoms)) != len(atoms) or len(atoms) < 3 or min(atoms) < 0 or max(atoms) >= natm:
        raise ValueError('--ring %s: at least three different atoms from 1 to %d' % (text, natm))
    return atoms


def write_files(mol, points, tensors, para, outdir='.'):
    """nics_pyscf, nicstensor_pyscf and nics.coord, for nics2vti.py"""
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, 'nics_pyscf'), 'w') as f:
        f.write('$nics pyscf\n# minus the shielding in ppm; points in bohr\n#' + ''.join(
            '%22s' % c for c in ('x', 'y', 'z')) + ''.join('%17s' % c for c in (
                'ISOTROPIC', 'ANISOTROPIC', 'PARAMAGNETIC', 'TENSOR xx', 'TENSOR yy', 'TENSOR zz')) + '\n')
        for p, t, q in zip(points, tensors, para):
            f.write(' ' + ''.join('%22.12f' % x for x in p) + ''.join('%17.8f' % x for x in (
                t.trace() / 3, anisotropy(t), q.trace() / 3, *t.diagonal())) + '\n')
        f.write('$end\n')
    with open(os.path.join(outdir, 'nicstensor_pyscf'), 'w') as f:
        for n, t in enumerate(tensors, 1):
            f.write('\nnics tensor (row: induced field, column: external field) of point %d\n' % n)
            for row in t:
                f.write(''.join('%20.10f' % x for x in row) + '\n')
    with open(os.path.join(outdir, 'nics.coord'), 'w') as f:
        f.write('$coord\n')
        for i, r in enumerate(mol.atom_coords()):
            f.write('%20.14f %20.14f %20.14f  %s\n' % (*r, mol.atom_pure_symbol(i).lower()))
        f.write('$end\n')


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('xyz', help='geometry in Angstrom (xyz file)')
    p.add_argument('--basis', default='def2-tzvp')
    p.add_argument('--xc', default='b3lyp', help='functional (ignored with --hf); b3lyp5 is the '
                   'B3LYP of Turbomole')
    p.add_argument('--hf', action='store_true', help='Hartree-Fock instead of DFT')
    p.add_argument('--charge', type=int, default=0)
    p.add_argument('--spin', type=int, default=0,
                   help='number of unpaired electrons, N(alpha) - N(beta); not 0: UHF or UKS')
    p.add_argument('--tau-gauge', default='dobson', choices=pyscf2gimic.TAU_GAUGES,
                   help='meta-GGA functionals, as in pyscf2gimic.py')
    p.add_argument('--ring', action='append', default=[], metavar='ATOMS',
                   help='points above the centre of a ring, e.g. 1-6 or 1,2,5,7; can be repeated')
    p.add_argument('--heights', nargs='+', type=float, metavar='H',
                   help='with --ring: distances from the ring plane [0 and 1 Angstrom]')
    p.add_argument('--points', metavar='FILE', help='file with one point per line, or a $nics block')
    p.add_argument('--grid', type=float, metavar='H', help='regular box around the molecule with this spacing')
    p.add_argument('--margin', type=float, metavar='M',
                   help='with --grid: how far the box reaches beyond the nuclei [3 Angstrom]')
    p.add_argument('--bohr', action='store_true', help='--heights, --points, --grid and --margin in bohr')
    p.add_argument('-o', '--outdir', default='.')
    a = p.parse_args()
    if not (a.ring or a.points or a.grid is not None):
        p.error('give the points with --ring, --points or --grid')
    if a.heights and not a.ring:
        p.error('--heights needs --ring')
    if a.margin is not None and a.grid is None:
        p.error('--margin needs --grid')
    if a.grid is not None and (a.grid <= 0 or (a.margin or 0) < 0):
        p.error('--grid: a positive spacing; --margin: not negative')

    try:
        import pyscf.prop.nmr  # noqa: F401  (needed after the SCF)
    except ImportError:
        sys.exit('pyscf.prop.nmr not found: install pyscf-properties (pip install pyscf-properties) or set '
                 'PYSCF_EXT_PATH to a clone of https://github.com/mariavd/pyscf-properties')

    mol = gto.M(atom=a.xyz, basis=a.basis, charge=a.charge, spin=a.spin, verbose=4)
    scale = 1.0 if a.bohr else 1.0 / BOHR
    heights = np.array(a.heights) * scale if a.heights else np.array([0.0, 1.0]) / BOHR
    margin = a.margin * scale if a.margin is not None else 3.0 / BOHR
    coords = mol.atom_coords()
    points, labels, normals = [], [], []
    try:
        for text in a.ring:
            pts, normal = ring_points(coords, parse_atoms(text, mol.natm), heights)
            points.append(pts)
            labels += ['ring %s, %.2f A' % (text, h * BOHR) for h in heights]
            normals += [normal] * len(pts)
        if a.points:
            points.append(read_points(a.points, scale))
        if a.grid is not None:
            points.append(grid_points(coords, a.grid * scale, margin))
    except (ValueError, OSError) as err:
        p.error(str(err))
    points = np.concatenate(points)

    if a.hf:
        mf = scf.UHF(mol) if mol.spin else scf.RHF(mol)
    else:
        mf = dft.UKS(mol) if mol.spin else dft.RKS(mol)
        mf.xc = a.xc
    mf.conv_tol = 1e-10
    mf.kernel()
    if not mf.converged:
        sys.exit('SCF not converged')
    tensors, para = nics_tensors(mf, points, a.tau_gauge)
    write_files(mol, points, tensors, para, a.outdir)

    if len(points) <= PRINT_MAX:
        print('\nNICS = minus the shielding, in ppm; points in Angstrom')
        print('%10s%10s%10s%12s%12s%12s%12s%12s' % ('x', 'y', 'z', 'NICS', 'xx', 'yy', 'zz', 'normal'))
        for n, (r, t) in enumerate(zip(points, tensors)):
            ring = n < len(normals)
            print(''.join('%10.4f' % x for x in r * BOHR) + ''.join(
                '%12.4f' % x for x in (t.trace() / 3, *t.diagonal()))
                + ('%12.4f   %s' % (normals[n].dot(t).dot(normals[n]), labels[n]) if ring else ''))
        if normals:
            print('"normal": tensor component along the normal of the ring, the NICS_zz of a ring in the xy plane')
    d = '' if a.outdir == '.' else ' --dir %s --coord %s' % (a.outdir, os.path.join(a.outdir, 'nics.coord'))
    print('\nWrote nics_pyscf, nicstensor_pyscf and nics.coord to %s (%d points)' % (a.outdir, len(points)))
    print('For ParaView: nics2vti.py vti' + (d or ' --coord nics.coord'))


if __name__ == '__main__':
    main()
