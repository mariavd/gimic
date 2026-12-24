#!/usr/bin/env python3
"""
xdens2c: write GIMIC input for two-component (spin-orbit) current densities
(experimental).

Writes MOL, XDENS_2C and xdens2c.json from a closed-shell calculation in
PySCF, as specified in doc/two-component-density-format.md. GIMIC reads the
files with the keyword xdens2c="XDENS_2C" and computes the Pauli current:
the orbital current plus half the curl of the induced spin density. It uses
the non-relativistic current operator, without picture-change correction.

Two producers:

x2c   Two-component Hartree-Fock (GHF) with PySCF's one-electron spin-orbit
      X2C core. The field enters as 1/2 B.(L + sigma) with a common gauge
      origin, and the X2C transformation does not respond to the field
      (frozen decoupling). This is a model for development and tests: its
      currents depend on the gauge origin.

4c    The exact two-component representation of a four-component Dirac
      Hartree-Fock or Kohn-Sham calculation with coupled response, as for
      xdens4c.py: the positive-energy spinors are decoupled with the
      converged Fock matrix (molecular mean-field X2C) and the decoupling
      follows the field. London orbitals by default. The density matrices
      hold the same state as those of xdens4c.py, so the difference between
      the currents of the two files is the picture-change error of the
      non-relativistic current operator, and nothing else.

The 4c producer needs pyscf-properties of mariavd/pyscf-properties, see
xdens4c.py.

Command line:
    xdens2c.py molecule.xyz outdir --basis cc-pvdz-dk --producer x2c
               [--gauge X Y Z]      (common gauge origin in bohr, default 0 0 0)
    xdens2c.py molecule.xyz outdir --basis unc-cc-pvdz --producer 4c
               [--balance RMB|RKB] [--gauge X Y Z] [--xc PBE] [--grid LEVEL]
               [--spin-density betasigma|sigma]      (as in xdens4c.py)

From Python:
    mf = scf.GHF(mol).x2c1e(); mf.conv_tol_grad = 1e-8; mf.kernel()
    xdens2c.export_x2c(mf, 'outdir', gauge=(0, 0, 0))
    mf = scf.dhf.DHF(mol).run(conv_tol=1e-12, conv_tol_grad=1e-7)
    xdens2c.export_4c(mf, 'outdir')
"""
import argparse
import importlib.util
import json
import os
import tempfile
from pathlib import Path

import numpy as np

FORMAT = 'GIMIC-XDENS2C'
VERSION = 1
DENSITY_TYPE = '2c_pauli'
MAX_SYMMETRY_ERROR = 1e-6   # as in GIMIC
MAX_FORMAT_ERROR = 1e-9
MAX_RESIDUAL = 1e-8

_spec = importlib.util.spec_from_file_location('xdens4c', Path(__file__).resolve().parent / 'xdens4c.py')
x4c = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(x4c)
p2g = x4c.p2g
PAULI, EPS = x4c.PAULI, x4c.EPS


def dagger(x):
    return np.swapaxes(np.conj(x), -1, -2)


def pauli_parts(d):
    """P^0, P^x, P^y, P^z of a density matrix in the basis (alpha, beta) x
    AO: P^k = sum_st D_{s mu, t nu} (sigma_k)_ts."""
    n = d.shape[0] // 2
    aa, ab, ba, bb = d[:n, :n], d[:n, n:], d[n:, :n], d[n:, n:]
    return np.array([aa + bb, ab + ba, 1j * (ab - ba), aa - bb])


# ---------------------------------------------------------------- x2c

def check_x2c(mf):
    from pyscf import scf
    if not isinstance(mf, scf.ghf.GHF) or hasattr(mf, 'xc'):
        raise NotImplementedError('xdens2c: scf.GHF(mol).x2c1e() only (no Kohn-Sham)')
    if getattr(mf, 'with_x2c', None) is None:
        raise NotImplementedError('xdens2c: a GHF reference without the X2C core, use scf.GHF(mol).x2c1e()')
    if mf.mol.spin != 0 or mf.mol.nelectron % 2:
        raise NotImplementedError('xdens2c: closed-shell molecules only')
    if not mf.converged:
        raise RuntimeError('xdens2c: the SCF did not converge')


def x2c_response(mf, gauge=(0, 0, 0), tol=1e-11):
    """D and dD/dB_x,y,z of the GHF reference for the perturbation
    1/2 B.(L + sigma), fixed core, basis (alpha, beta) x AO."""
    from scipy.sparse.linalg import LinearOperator, gmres
    mol = mf.mol
    s = mol.intor('int1e_ovlp')
    with mol.with_common_orig(gauge):
        ang = -1j * mol.intor('int1e_cg_irxp', comp=3)
    c, occ = mf.mo_coeff, mf.mo_occ > 0
    co, cv = c[:, occ], c[:, ~occ]
    gaps = mf.mo_energy[~occ, None] - mf.mo_energy[occ]
    shape = gaps.shape

    def density(x):
        t = cv @ x @ dagger(co)
        return t + dagger(t)

    def induced(x):
        # the response of a closed shell to a magnetic field has no charge
        # density, but the Coulomb term is left in: it costs little here
        vj, vk = mf.get_jk(mol, density(x), hermi=1)
        return dagger(cv) @ (vj - vk) @ co

    def pack(x):
        return np.concatenate([x.real.ravel(), x.imag.ravel()])

    def unpack(v):
        return (v[:v.size // 2] + 1j * v[v.size // 2:]).reshape(shape)

    # the induced potential is linear over the real numbers only
    size = 2 * gaps.size
    op = LinearOperator((size, size), dtype=float,
                        matvec=lambda v: v + pack(induced(unpack(v)) / gaps))
    dm1, res = [], []
    for b in range(3):
        h1 = 0.5 * (np.kron(np.eye(2), ang[b]) + np.kron(PAULI[b], s))
        rhs = pack(-(dagger(cv) @ h1 @ co) / gaps)
        x, _ = gmres(op, rhs, rtol=tol, atol=0, restart=min(size, 100), maxiter=50)
        res.append(float(np.linalg.norm(op.matvec(x) - rhs) / max(np.linalg.norm(rhs), 1e-12)))
        dm1.append(density(unpack(x)))
    if not all(x <= MAX_RESIDUAL for x in res):
        raise RuntimeError('xdens2c: response equations not converged (%s)' % res)
    return mf.make_rdm1(), np.array(dm1), {'response_relative_residual': res}


# ----------------------------------------------------------------- 4c

def first_order_fock(mf, obj, dm1):
    """dF/dB and dS/dB of the four-component calculation, AO basis; obj is
    the NMR object with the balance and gauge."""
    mol = mf.mol
    h1 = obj.get_fock()
    if x4c.is_dks(mf):
        from pyscf import lib
        from pyscf.prop.nmr import dks
        ni = mf._numint
        hyb = dks._xc_type(mf)[1]
        mem = max(2000, mf.max_memory * .8 - lib.current_memory()[0])
        kern = dks.closed_shell_kernel(ni, mol, mf.grids, mf.xc, mf.make_rdm1(), mem)
        v1 = dks.kernel_response(ni, mol, mf.grids, mf.xc, kern, dm1, obj.spin_density, mem)
        if abs(hyb) > 1e-10:
            v1 = v1 - hyb * mf.get_k(mol, dm1, hermi=1)
    else:
        v1 = mf.get_veff(mol, dm1, hermi=1)
    return h1 + v1, obj.get_ovlp(mol)


def decouple(e, c, s, f1, s1):
    """The decoupling U = (R, X R) of the positive-energy space of F C = S C e
    and its derivatives dU for the perturbations F1, S1."""
    n = c.shape[0] // 2
    pos, neg = c[:, n:], c[:, :n]
    x = np.linalg.solve(pos[:n].T, pos[n:].T).T                 # C_S C_L^-1
    sll, sss = s[:n, :n], s[n:, n:]
    # S^-1 S~ = V a V^-1 with V+ S V = 1, and R = (S^-1 S~)^-1/2
    from scipy.linalg import eigh
    stilde = sll + dagger(x) @ sss @ x
    a, v = eigh(stilde, sll)
    vinv = dagger(v) @ sll
    r = (v / np.sqrt(a)) @ vinv
    root = np.sqrt(a)
    divided = -1 / (np.outer(root, root) * (root[:, None] + root))
    u = np.vstack([r, x @ r])
    du = []
    for fb, sb in zip(f1, s1):
        mix = -(dagger(neg) @ fb @ pos - (dagger(neg) @ sb @ pos) * e[n:]) / (e[:n, None] - e[n:])
        dc = neg @ mix                                          # pos-pos rotations leave X unchanged
        dx = np.linalg.solve(pos[:n].T, (dc[n:] - x @ dc[:n]).T).T
        t = dagger(dx) @ sss @ x
        dst = sb[:n, :n] + t + dagger(t) + dagger(x) @ sb[n:, n:] @ x
        # V^-1 dA V with A = S^-1 S~
        da = dagger(v) @ dst @ v - (dagger(v) @ sb[:n, :n] @ v) * a
        dr = v @ (da * divided) @ vinv
        du.append(np.vstack([dr, dx @ r + x @ dr]))
    return u, np.array(du)


def fourc_response(mf, gauge=None, balance='RMB', spin_density='betasigma'):
    """D and dD/dB_x,y,z of the two-component representation of a
    four-component calculation, basis (alpha, beta) x AO."""
    from pyscf.prop import nmr
    mol = mf.mol
    x4c.check_reference(mf)
    dm1, checks = x4c.solve_response(mf, gauge, balance, spin_density=spin_density)
    if x4c.is_dks(mf):
        obj = nmr.DKS(mf)
        obj.spin_density = spin_density
    else:
        obj = nmr.DHF(mf)
    obj.mb = balance
    obj.gauge_orig = gauge
    f1, s1 = first_order_fock(mf, obj, dm1)
    s, dm0 = mf.get_ovlp(), mf.make_rdm1()
    u, du = decouple(mf.mo_energy, mf.mo_coeff, s, f1, s1)

    n = mol.nao_2c()
    rinv = np.linalg.inv(u[:n])
    p0 = rinv @ dm0[:n, :n] @ dagger(rinv)
    p1 = []
    for d, w in zip(dm1, du):
        t = w[:n] @ p0 @ dagger(u[:n])
        p1.append(rinv @ (d[:n, :n] - t - dagger(t)) @ dagger(rinv))
    # the two-component densities must give back the four-component ones,
    # also in the blocks that were not used
    err = abs(u @ p0 @ dagger(u) - dm0).max()
    for d, w, p in zip(dm1, du, p1):
        t = w @ p0 @ dagger(u)
        err = max(err, abs(u @ p @ dagger(u) + t + dagger(t) - d).max())
    checks['back_transformation_error'] = float(err)
    if not err <= 1e-6:
        raise RuntimeError('xdens2c: the two-component densities do not reproduce the '
                           'four-component ones (%.1e)' % err)
    sph = np.vstack(mol.sph2spinor_coeff())
    return sph @ p0 @ dagger(sph), np.array([sph @ p @ dagger(sph) for p in p1]), checks


# ------------------------------------------------ current at points

def tensor_from_spinors(mol, p, xyz, gauge=None, step=2e-3):
    """T_ab at the points xyz (bohr): the Pauli current of the density
    P + B dP/dB in the field-dependent basis with explicit complex London
    phases, differentiated numerically (two steps, Richardson). Shares no
    formula with GIMIC. p[b, k]: P^k at zero field (b=0) and dP^k/dB_b."""
    ao = mol.eval_gto('GTOval_sph_deriv1' if not mol.cart else 'GTOval_cart_deriv1', xyz)
    centre = np.zeros((mol.nao, 3))
    for ia, (_, _, p0, p1) in enumerate(mol.aoslice_by_atom()):
        centre[p0:p1] = mol.atom_coord(ia)

    def current(b, h):
        field = h * np.eye(3)[b]
        dens = p[0] + h * p[b + 1]
        phi, dphi = ao[0].astype(complex), ao[1:].astype(complex)
        if gauge is None:           # exp(-i/2 (B x R).r)
            q = 0.5 * np.cross(field, centre)
            phase = np.exp(-1j * xyz @ q.T)
            dphi = (dphi - 1j * q.T[:, None] * phi) * phase
            phi = phi * phase
            a = 0.5 * np.cross(field, xyz)
        else:
            a = 0.5 * np.cross(field, xyz - np.asarray(gauge))
        # rho^k = sum phi_mu P^k_mu,nu phi_nu*, grad from both sides
        right = np.einsum('kmn,pn->kpm', dens, phi.conj())
        grad = np.einsum('xpm,kpm->xkp', dphi, right)           # (grad psi) psi*
        rho = np.einsum('pm,kpm->kp', phi, right).real
        ds = 2 * grad[:, 1:].real                               # d_m s_n
        return (grad[:, 0].imag + rho[0] * a.T + 0.5 * np.einsum('amn,mnp->ap', EPS, ds)).T

    t = np.zeros((len(xyz), 3, 3))
    for b in range(3):
        d1, d2 = [(current(b, h) - current(b, -h)) / (2 * h) for h in (step, step / 2)]
        t[:, :, b] = (4 * d2 - d1) / 3
    return t


def tensor_from_matrices(phi, dphi, xyz, p, centre=None, gauge=None):
    """The formulas of the format document in GIMIC's basis; phi (point,
    function), dphi (xyz, point, function), centre: atom of each function."""
    t = np.zeros((len(xyz), 3, 3))
    dens = np.einsum('pk,kl,pl->p', phi, p[0, 0].real, phi)
    for b in range(3):
        e = np.eye(3)[b]
        w = [np.einsum('kl,pl,mpk->mp', m, phi, dphi, optimize=True)
             for m in (p[b + 1, 0].imag, *p[b + 1, 1:].real)]
        if gauge is None:
            f = np.cross(xyz[:, None, :], centre[None])[:, :, b]     # (r x R_k)_b
            y = phi @ p[0, 0].real
            # n A and the London terms of the orbital current add up to
            # 1/2 sum P_kl phi_k phi_l e_b x (r - R_k) + 1/2 (f_k - f_l) ...
            w[0] = w[0] + 0.5 * (np.einsum('pk,mpk->mp', y * f - (phi * f) @ p[0, 0].real, dphi)
                                 + np.einsum('pk,pkm->mp', y * phi, np.cross(e, xyz[:, None] - centre[None])))
            for k in range(1, 4):
                m = p[0, k].imag
                y, z = phi @ m.T, (phi * f) @ m.T
                v = np.einsum('pk,pk,km->pm', y, phi, centre)
                w[k] = w[k] + 0.5 * (np.einsum('pk,mpk->mp', z - y * f, dphi)
                                     - np.array([np.cross(np.eye(3)[i], v)[:, b] for i in range(3)]))
        else:
            w[0] = w[0] + 0.5 * dens * np.cross(e, xyz - np.asarray(gauge)).T
        t[:, :, b] = w[0].T + np.einsum('amn,nmp->pa', EPS, np.array(w[1:]))
    return t


# ------------------------------------------------------------- files

def write_xdens2c(path, p, gauge=None):
    """The header, then P^0, P^x, P^y, P^z (real part, imaginary part) at
    zero field and their derivatives with respect to B_x, B_y, B_z. Column by
    column, one number per line. gauge None: London orbitals."""
    n = p.shape[-1]
    if p.shape != (4, 4, n, n) or not np.all(np.isfinite(p)):
        raise ValueError('xdens2c: unexpected shape or non-finite elements')
    with open(path, 'w') as f:
        f.write('%s %d\n%s\n%d\n%d\n' % (FORMAT, VERSION, DENSITY_TYPE, n, gauge is None))
        f.write('%.15g %.15g %.15g\n' % tuple((0, 0, 0) if gauge is None else gauge))
        for block in p:
            for m in block:
                for part in (m.real, m.imag):
                    np.savetxt(f, part.T.reshape(-1), fmt='%22.14E')
                    f.write('\n')


def symmetry_error(p):
    """the largest element of the parts that are zero for a closed shell"""
    return float(max(abs(p[0, 0].imag).max(), abs(p[0, 1:].real).max(),
                     abs(p[1:, 0].real).max(), abs(p[1:, 1:].imag).max(),
                     abs(p - dagger(p)).max()))


def _write(mf, outdir, d0, d1, gauge, info, checks):
    from pyscf import lib
    import pyscf
    mol = mf.mol
    outdir = Path(outdir)
    for name in ('MOL', 'XDENS_2C', 'xdens2c.json', 'XDENS', 'XDENS4C', 'XDENS_NUC'):
        if (outdir / name).exists():
            raise FileExistsError('xdens2c: %s exists in %s; use a new directory' % (name, outdir))
    p_ao = np.array([pauli_parts(d) for d in (d0, *d1)])
    checks['symmetry_error'] = symmetry_error(p_ao)
    if not checks['symmetry_error'] <= MAX_SYMMETRY_ERROR * max(1.0, float(abs(p_ao).max())):
        raise RuntimeError('xdens2c: the densities lack the time-reversal symmetry of a closed '
                           'shell (%.1e)' % checks['symmetry_error'])
    # exactly zero in the file
    p_ao = 0.5 * (p_ao + dagger(p_ao))
    p_ao[0, 0], p_ao[0, 1:] = p_ao[0, 0].real, 1j * p_ao[0, 1:].imag
    p_ao[1:, 0], p_ao[1:, 1:] = 1j * p_ao[1:, 0].imag, p_ao[1:, 1:].real

    molc, blocks, to_gimic = p2g._to_gimic(mf)
    p = np.array([[to_gimic(m) for m in block] for block in p_ao])
    xyz = x4c.reference_points(mol)
    t_ref = tensor_from_spinors(mol, p_ao, xyz, gauge)
    order, scale = p2g._gimic_order_and_scale(molc, blocks)
    phi = (molc.eval_gto('GTOval_cart_deriv1', xyz) * scale)[:, :, order]
    centre = np.zeros((molc.nao_cart(), 3))
    for ia, (_, _, p0, p1) in enumerate(molc.aoslice_by_atom()):
        centre[p0:p1] = mol.atom_coord(ia)
    err = float(abs(tensor_from_matrices(phi[0], phi[1:], xyz, p, centre[order], gauge) - t_ref).max())
    if not (np.all(np.isfinite(t_ref)) and err <= MAX_FORMAT_ERROR * max(1.0, float(abs(t_ref).max()))):
        raise RuntimeError('xdens2c: the matrices do not reproduce the current of the spinors (%.1e)' % err)
    checks['format_vs_spinors_max_error'] = err
    checks['electrons'] = float(np.einsum('ij,ji', p_ao[0, 0].real, mol.intor('int1e_ovlp')))

    info = dict({
        'format': FORMAT, 'version': VERSION, 'density_type': DENSITY_TYPE, 'experimental': True},
        **info)
    info.update({
        'gauge': 'London' if gauge is None else 'common origin',
        'gauge_origin_bohr': None if gauge is None else [float(x) for x in gauge],
        'london_phase': 'exp(-i/2 (B x R).r)',
        'derivatives': 'dP/dB in au for the Hamiltonian +1/2 B.(L + sigma), without prefactors',
        'spin_axes': 'x, y, z of the coordinates in MOL',
        'c_au': float(lib.param.LIGHT_SPEED),
        'nuclear_model': 'gaussian' if mol.nucmod else 'point',
        'charge': int(mol.charge), 'nelectron': int(mol.nelectron), 'nbas_cart': int(p.shape[-1]),
        'basis': mol.basis if isinstance(mol.basis, str) else 'custom',
        'geometry_bohr': [[mol.atom_symbol(i)] + [float(x) for x in mol.atom_coord(i)]
                          for i in range(mol.natm)],
        'programs': {'pyscf': pyscf.__version__},
        'checks': dict({'scf_energy': float(mf.e_tot)}, **checks),
        'reference': {
            'points_bohr': xyz.tolist(),
            'tensor': 'T[point][current][field], particle current per unit field, au',
            'T': t_ref.tolist()},
    })
    outdir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=outdir) as tmp:
        tmp = Path(tmp)
        p2g.write_mol(molc, blocks, tmp / 'MOL')
        write_xdens2c(tmp / 'XDENS_2C', p, gauge)
        info['files'] = {name: {'sha256': x4c.sha256(tmp / name)} for name in ('MOL', 'XDENS_2C')}
        (tmp / 'xdens2c.json').write_text(json.dumps(info, indent=1, allow_nan=False) + '\n')
        for name in ('MOL', 'XDENS_2C', 'xdens2c.json'):
            os.replace(tmp / name, outdir / name)
    return info


def export_x2c(mf, outdir='.', gauge=(0, 0, 0)):
    """Files for a GHF reference with the one-electron X2C core. Returns the
    dict written to xdens2c.json."""
    check_x2c(mf)
    gauge = [float(x) for x in gauge]
    d0, d1, checks = x2c_response(mf, gauge)
    return _write(mf, outdir, d0, d1, gauge, {
        'producer': 'x2c', 'hamiltonian': 'one-electron spin-orbit X2C (PySCF x2c1e)', 'method': 'GHF',
        'response': 'coupled, frozen decoupling'}, checks)


def export_4c(mf, outdir='.', gauge=None, balance='RMB', spin_density='betasigma'):
    """Files for the two-component representation of a Dirac-Hartree-Fock or
    Dirac-Kohn-Sham reference. gauge None: London orbitals."""
    balance = balance.upper()
    x4c.format_version(gauge, balance)
    if gauge is not None:
        gauge = [float(x) for x in gauge]
    d0, d1, checks = fourc_response(mf, gauge, balance, spin_density)
    info = {'producer': '4c', 'hamiltonian': 'Dirac-Coulomb, decoupled with the converged Fock matrix',
            'method': 'DKS' if x4c.is_dks(mf) else 'DHF', 'balance': balance,
            'response': 'coupled, decoupling follows the field'}
    if x4c.is_dks(mf):
        info.update(xc=str(mf.xc), spin_density=spin_density, xc_grid_level=mf.grids.level)
    return _write(mf, outdir, d0, d1, gauge, info, checks)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('xyz', help='geometry in angstrom')
    ap.add_argument('outdir')
    ap.add_argument('--basis', required=True)
    ap.add_argument('--charge', type=int, default=0)
    ap.add_argument('--producer', choices=('x2c', '4c'), required=True)
    ap.add_argument('--gauge', type=float, nargs=3, default=None, metavar=('X', 'Y', 'Z'),
                    help='common gauge origin in bohr (default: 0 0 0 for x2c, London orbitals for 4c)')
    ap.add_argument('--balance', type=str.upper, choices=('RMB', 'RKB'), default='RMB')
    ap.add_argument('--xc', default=None, help='4c: Dirac-Kohn-Sham functional instead of Hartree-Fock')
    ap.add_argument('--grid', type=int, default=5, help='PySCF grid level for --xc (default 5)')
    ap.add_argument('--spin-density', choices=('betasigma', 'sigma'), default='betasigma')
    a = ap.parse_args()
    from pyscf import dft, gto, scf
    mol = gto.M(atom=a.xyz, basis=a.basis, charge=a.charge, unit='Angstrom')
    if a.producer == 'x2c':
        if a.xc is not None:
            ap.error('--xc goes with --producer 4c')
        mf = scf.GHF(mol).x2c1e()
        mf.conv_tol, mf.conv_tol_grad = 1e-12, 1e-8
        mf.kernel()
        info = export_x2c(mf, a.outdir, a.gauge or (0, 0, 0))
    else:
        if a.xc is None:
            mf = scf.dhf.DHF(mol)
        else:
            mf = dft.dks.DKS(mol)
            mf.xc = a.xc
            mf.grids.level = a.grid
        mf.conv_tol, mf.conv_tol_grad = 1e-12, 1e-7
        mf.kernel()
        info = export_4c(mf, a.outdir, a.gauge, a.balance, a.spin_density)
    c = info['checks']
    print('EXPERIMENTAL two-component export (%s, %s, %s).' % (info['producer'], info['method'], info['gauge']))
    print('E = %.10f Eh, response residual %.1e, symmetry %.1e, format check %.1e au'
          % (c['scf_energy'], max(c['response_relative_residual']), c['symmetry_error'],
             c['format_vs_spinors_max_error']))


if __name__ == '__main__':
    main()
