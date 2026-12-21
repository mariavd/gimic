#!/usr/bin/env python3
"""
xdens4c: write GIMIC input for four-component current densities (experimental).

Writes MOL, XDENS4C and xdens4c.json from a closed-shell Dirac-Coulomb
Hartree-Fock calculation in PySCF, as specified in
doc/four-component-density-format.md (version 1): restricted kinetic
balance, a common gauge origin and coupled response. GIMIC reads the files
with the keyword xdens4c="XDENS4C".

The model depends on the gauge origin and is meant for testing the
interface. Needs PySCF and pyscf-properties with the real-linear DHF
response solver (mariavd/pyscf-properties f364feb or later). For basis sets
whose small-component overlap has eigenvalues below 1e-6 (diffuse or
uncontracted sets, heavy atoms), use mariavd/pyscf PR 1 or set
pyscf.scf.hf.remove_overlap_zero_eigenvalue = False before the SCF;
the exporter refuses a reference whose spinor space was reduced.

Command line:
    xdens4c.py molecule.xyz outdir --basis unc-cc-pvdz [--charge 0]
               [--gauge X Y Z]      (gauge origin in bohr, default 0 0 0)

From Python, after mf = scf.dhf.DHF(mol).run(conv_tol=1e-12, conv_tol_grad=1e-7):
    import xdens4c
    xdens4c.export(mf, 'outdir', gauge=(0, 0, 0))
"""
import argparse
import importlib.util
import json
import os
from pathlib import Path

import numpy as np

FORMAT = 'GIMIC-XDENS4C'
VERSION = 1
PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
EPS = np.zeros((3, 3, 3))
EPS[0, 1, 2] = EPS[1, 2, 0] = EPS[2, 0, 1] = 1
EPS[0, 2, 1] = EPS[2, 1, 0] = EPS[1, 0, 2] = -1
MAX_SCF_GRAD = 1e-7
MAX_RESIDUAL = 1e-8   # relative residual of the response equations

_spec = importlib.util.spec_from_file_location(
    'pyscf2gimic', Path(__file__).resolve().parent / 'pyscf2gimic.py')
p2g = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(p2g)


def check_reference(mf):
    """Refuse anything but a converged, closed-shell, full-rank
    Dirac-Coulomb HF reference with tight thresholds."""
    from pyscf import dft, lib, scf
    mol = mf.mol
    if not isinstance(mf, scf.dhf.DHF) or isinstance(mf, dft.dks.DKS):
        raise NotImplementedError('xdens4c: Dirac-Hartree-Fock (scf.dhf.DHF) only')
    if mol.spin != 0 or mol.nelectron % 2:
        raise NotImplementedError('xdens4c: closed-shell molecules only')
    if mol.cart:
        raise NotImplementedError('xdens4c: use a spherical basis (mol.cart=False)')
    if not mf.converged:
        raise RuntimeError('xdens4c: the SCF did not converge')
    if getattr(mf, 'with_gaunt', False) or getattr(mf, 'with_breit', False):
        raise NotImplementedError('xdens4c: Dirac-Coulomb only (no Gaunt or Breit)')
    if not getattr(mf, 'with_ssss', True):
        raise NotImplementedError('xdens4c: full (SS|SS) integrals required')
    grad = mf.conv_tol_grad if mf.conv_tol_grad is not None else np.sqrt(mf.conv_tol)
    if grad > MAX_SCF_GRAD:
        raise RuntimeError('xdens4c: SCF gradient threshold %.1e is too loose; '
                           'use conv_tol=1e-12, conv_tol_grad=1e-7' % grad)
    n2c = mol.nao_2c()
    e = mf.mo_energy
    c2 = lib.param.LIGHT_SPEED**2
    if mf.mo_coeff.shape != (2 * n2c, 2 * n2c):
        raise RuntimeError('xdens4c: the spinor space was reduced by the overlap '
                           'cutoff; see the module documentation')
    if not np.all(np.isfinite(e)) or np.any(np.diff(e) < 0) or not e[n2c - 1] < -c2 < e[n2c]:
        raise RuntimeError('xdens4c: the reference spectrum is not ordered or balanced')
    occ = np.zeros(2 * n2c)
    occ[n2c:n2c + mol.nelectron] = 1
    if not np.array_equal(mf.mo_occ, occ):
        raise RuntimeError('xdens4c: unexpected occupations')
    return grad


def solve_response(mf, gauge, tol=1e-10):
    """dD/dB_x,y,z in the four-component AO basis for RKB and a common gauge
    origin (bohr), and the quality checks of the solution."""
    from pyscf.prop import nmr
    mol = mf.mol
    obj = nmr.DHF(mf)
    obj.mb = 'RKB'
    obj.gauge_orig = tuple(float(x) for x in gauge)
    obj.cphf = True
    obj.conv_tol = tol
    obj.max_cycle_cphf = 200
    with mol.with_common_origin(gauge):
        mo1 = obj.solve_mo1()[0]
        h1 = obj.get_fock()
    c = mf.mo_coeff
    occ = mf.mo_occ > 0
    co, cv = c[:, occ], c[:, ~occ]
    tmp = (c @ mo1) @ co.conj().T
    dm1 = tmp + tmp.conj().transpose(0, 2, 1)

    # unpreconditioned residual of the coupled equations, all virtuals
    # including the negative-energy ones, relative to the right-hand side
    f1 = h1 + mf.get_veff(mol, dm1, hermi=1)
    gaps = mf.mo_energy[~occ, None] - mf.mo_energy[occ]
    rhs = cv.conj().T @ h1 @ co
    res = cv.conj().T @ f1 @ co + gaps * mo1[:, ~occ, :]
    rel = [float(np.linalg.norm(res[b]) / np.linalg.norm(rhs[b])) for b in range(3)]

    s = mf.get_ovlp()
    dm0 = mf.make_rdm1()
    checks = {
        'response_relative_residual': rel,
        'trace_S_dD': [float(abs(np.trace(s @ dm1[b]))) for b in range(3)],
        'idempotency_error': [float(abs(dm1[b] @ s @ dm0 + dm0 @ s @ dm1[b] - dm1[b]).max())
                              for b in range(3)],
        'hermiticity_error': float(abs(dm1 - dm1.conj().transpose(0, 2, 1)).max()),
    }
    if max(rel) > MAX_RESIDUAL:
        raise RuntimeError('xdens4c: response equations not converged '
                           '(relative residual %.1e)' % max(rel))
    return dm1, checks


def scalar_spin_matrices(mol, dm1):
    """A[b] and B[b, n] of equation (1) in PySCF's real spherical basis."""
    n2c, ns = mol.nao_2c(), mol.nao_nr()
    u = np.vstack(mol.sph2spinor_coeff())          # rows: (spin, scalar AO)
    a = np.empty((3, ns, ns))
    b = np.empty((3, 3, ns, ns))
    for f in range(3):
        p = (u @ dm1[f, n2c:, :n2c] @ u.conj().T).reshape(2, ns, 2, ns)
        a[f] = (p[0, :, 0, :] + p[1, :, 1, :]).imag
        for n in range(3):
            b[f, n] = np.einsum('sktl,ts->kl', p, PAULI[n]).real
    return a, b


def tensor_from_spinors(mol, dm1, xyz):
    """T_ab = c Tr4[alpha_a Phi D^(b) Phi^+] at the points xyz (bohr), from
    the four-component spinors with explicit Dirac matrices: shares no code
    with the scalar-spin matrices."""
    from pyscf import lib
    c = lib.param.LIGHT_SPEED
    large = mol.eval_gto('GTOval_spinor', xyz)
    small = mol.eval_gto('GTOval_sp_spinor', xyz) / (2 * c)
    phi = np.concatenate([np.concatenate([large, np.zeros_like(small)], axis=0),
                          np.concatenate([np.zeros_like(large), small], axis=0)], axis=2)
    alpha = np.zeros((3, 4, 4), complex)
    alpha[:, :2, 2:] = PAULI
    alpha[:, 2:, :2] = PAULI
    t = np.zeros((len(xyz), 3, 3))
    for b in range(3):
        rho = np.einsum('xpm,mn,ypn->pxy', phi, dm1[b], phi.conj())
        for a in range(3):
            t[:, a, b] = (c * np.einsum('xy,pyx->p', alpha[a], rho)).real
    return t


def reference_points(mol):
    """A few points near the atoms but off every symmetry element of the
    common molecular shapes, in bohr."""
    shifts = np.array([[0.31, 0.17, -0.23], [-0.42, 0.29, 0.37], [0.13, -0.51, 0.44]])
    pts = [r + s for r in mol.atom_coords() for s in shifts]
    centre = mol.atom_coords().mean(axis=0)
    pts.append(centre + [0.77, -0.61, 0.53])
    return np.array(pts)


def write_xdens4c(path, a, b):
    """The 12 matrices, field x, y, z; per field A, B^x, B^y, B^z; column by
    column, one number per line, a blank line after each matrix."""
    n = a.shape[1]
    with open(path, 'w') as f:
        f.write('%s %d\n%d\n' % (FORMAT, VERSION, n))
        for fld in range(3):
            for m in (a[fld], b[fld, 0], b[fld, 1], b[fld, 2]):
                np.savetxt(f, m.T.reshape(-1), fmt='%22.14E')
                f.write('\n')


def export(mf, outdir='.', gauge=(0.0, 0.0, 0.0), programs=None):
    """Write MOL, XDENS4C and xdens4c.json into outdir. Returns the dict
    written to xdens4c.json."""
    from pyscf import lib
    import pyscf
    mol = mf.mol
    grad = check_reference(mf)
    outdir = Path(outdir)
    for name in ('MOL', 'XDENS4C', 'xdens4c.json', 'XDENS', 'XDENS_NUC'):
        if (outdir / name).exists():
            raise FileExistsError('xdens4c: %s exists in %s; use a new directory'
                                  % (name, outdir))
    dm1, checks = solve_response(mf, gauge)
    a_sph, b_sph = scalar_spin_matrices(mol, dm1)

    molc, blocks, to_gimic = p2g._to_gimic(mf)
    a = np.array([to_gimic(x) for x in a_sph])
    b = np.array([[to_gimic(x) for x in y] for y in b_sph])

    # check of the whole conversion: equation (1) in GIMIC's basis against
    # the four-component trace
    xyz = reference_points(mol)
    t_ref = tensor_from_spinors(mol, dm1, xyz)
    order, scale = p2g._gimic_order_and_scale(molc, blocks)
    phi = (molc.eval_gto('GTOval_cart_deriv1', xyz) * scale)[:, :, order]
    t = np.zeros_like(t_ref)
    for f in range(3):
        for i in range(3):
            t[:, i, f] = np.einsum('kl,pl,pk->p', a[f], phi[0], phi[1 + i])
            t[:, i, f] += np.einsum('mn,nkl,pl,mpk->p', EPS[i], b[f], phi[0], phi[1:])
    err = float(abs(t - t_ref).max())
    if err > 1e-10 * max(1.0, float(abs(t_ref).max())):
        raise RuntimeError('xdens4c: the matrices do not reproduce the '
                           'four-component current (%.1e)' % err)
    checks['format_vs_spinors_max_error'] = err

    nremoved = 2 * mol.nao_2c() - mf.mo_coeff.shape[1]
    s4c = mf.get_ovlp()
    info = {
        'format': FORMAT,
        'version': VERSION,
        'experimental': True,
        'hamiltonian': 'Dirac-Coulomb',
        'ssss': 'full',
        'method': 'DHF',
        'balance': 'RKB',
        'gauge': 'common origin',
        'gauge_origin_bohr': [float(x) for x in gauge],
        'response': 'coupled',
        'c_au': float(lib.param.LIGHT_SPEED),
        'nuclear_model': 'gaussian' if mol.nucmod else 'point',
        'charge': int(mol.charge),
        'nelectron': int(mol.nelectron),
        'nbas_cart': int(a.shape[1]),
        'basis': mol.basis if isinstance(mol.basis, str) else 'custom',
        'geometry_bohr': [[mol.atom_symbol(i)] + [float(x) for x in mol.atom_coord(i)]
                          for i in range(mol.natm)],
        'programs': dict({'pyscf': pyscf.__version__}, **(programs or {})),
        'checks': dict({
            'scf_energy': float(mf.e_tot),
            'scf_conv_tol': float(mf.conv_tol),
            'scf_conv_tol_grad': float(grad),
            'functions_removed': int(nremoved),
            'smallest_overlap_eigenvalue': float(np.linalg.eigvalsh(s4c).min()),
        }, **checks),
        'reference': {
            'points_bohr': xyz.tolist(),
            'tensor': 'T[point][current][field], GIMIC convention (minus the '
                      'electronic charge current per unit field), au',
            'T': t_ref.tolist(),
        },
    }
    outdir.mkdir(parents=True, exist_ok=True)
    p2g.write_mol(molc, blocks, outdir / 'MOL')
    write_xdens4c(outdir / 'XDENS4C', a, b)
    with open(outdir / 'xdens4c.json', 'w') as f:
        json.dump(info, f, indent=1)
        f.write('\n')
    return info


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('xyz', help='geometry in angstrom')
    ap.add_argument('outdir')
    ap.add_argument('--basis', required=True)
    ap.add_argument('--charge', type=int, default=0)
    ap.add_argument('--gauge', type=float, nargs=3, default=(0.0, 0.0, 0.0),
                    help='common gauge origin in bohr')
    args = ap.parse_args()
    from pyscf import gto, scf
    mol = gto.M(atom=args.xyz, basis=args.basis, charge=args.charge, unit='Angstrom')
    mf = scf.dhf.DHF(mol)
    mf.conv_tol, mf.conv_tol_grad = 1e-12, 1e-7
    mf.kernel()
    info = export(mf, args.outdir, args.gauge)
    print('EXPERIMENTAL four-component export (RKB, common gauge origin).')
    print('E = %.10f Eh, response residual %.1e, format check %.1e au'
          % (info['checks']['scf_energy'],
             max(info['checks']['response_relative_residual']),
             info['checks']['format_vs_spinors_max_error']))


if __name__ == '__main__':
    main()
