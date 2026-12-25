#!/usr/bin/env python3
"""
xdens2c: write GIMIC input for two-component (spin-orbit) current densities
(experimental).

Writes MOL, XDENS_2C and xdens2c.json from a closed-shell calculation in
PySCF, as specified in doc/two-component-density-format.md. GIMIC reads the
files with the keyword xdens2c="XDENS_2C" and computes the Pauli current:
the orbital current plus half the curl of the induced spin density. It uses
the non-relativistic current operator, without picture-change correction.

Three producers:

x2c   Two-component Hartree-Fock (GHF) with PySCF's one-electron spin-orbit
      X2C core. The field enters as 1/2 B.(L + sigma) with a common gauge
      origin, and the X2C transformation does not respond to the field
      (frozen decoupling). This is a model for development and tests: its
      currents depend on the gauge origin.

x2c-giao
      Spin-orbit X2C Hartree-Fock or Kohn-Sham (closed shell) with London
      orbitals. The X2C transformation is that of the one-electron Dirac
      equation and follows the field; the two-electron interaction is not
      transformed. So the electrons do not screen the spin-orbit coupling
      of the nuclei. --screening snso reduces the spin-orbit coupling of
      the nuclei by the screened-nuclear factors of Boettger, a simple
      model of that screening. Needs an uncontracted basis.

4c    The exact two-component representation of a four-component Dirac
      Hartree-Fock or Kohn-Sham calculation with coupled response, as for
      xdens4c.py: the positive-energy spinors are decoupled with the
      converged Fock matrix (molecular mean-field X2C) and the decoupling
      follows the field. London orbitals by default. The density matrices
      hold the same state as those of xdens4c.py, so the difference between
      the currents of the two files is the picture-change error of the
      non-relativistic current operator, and nothing else.

The x2c-giao and 4c producers need pyscf-properties of mariavd/pyscf-properties, see
xdens4c.py.

Command line:
    xdens2c.py molecule.xyz outdir --basis cc-pvdz-dk --producer x2c
               [--gauge X Y Z]      (common gauge origin in bohr, default 0 0 0)
    xdens2c.py molecule.xyz outdir --basis unc-cc-pvdz --producer x2c-giao
               [--xc PBE0] [--grid LEVEL] [--spin-free] [--screening snso]
    xdens2c.py molecule.xyz outdir --basis unc-cc-pvdz --producer 4c
               [--balance RMB|RKB] [--gauge X Y Z] [--xc PBE] [--grid LEVEL]
               [--spin-density betasigma|sigma]      (as in xdens4c.py)

From Python:
    mf = scf.GHF(mol).x2c1e(); mf.conv_tol_grad = 1e-8; mf.kernel()
    xdens2c.export_x2c(mf, 'outdir', gauge=(0, 0, 0))
    xdens2c.export_x2c_giao(xdens2c.x2c_scf(mol, xc='PBE0'), 'outdir')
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

def xc_type(mf):
    """Type of the semilocal part of the functional and the fraction of exact
    exchange. Meta-GGA and range-separated functionals are not done here."""
    from pyscf.prop.nmr import dks
    found = dks._xc_type(mf)      # two values before pyscf-properties PR 12
    if found[0] == 'MGGA' or any(x is not None for x in found[2:]):
        raise NotImplementedError('xdens2c: meta-GGA and range-separated functionals (%s)' % mf.xc)
    return found[0], found[1]


def first_order_fock(mf, obj, dm1):
    """dF/dB and dS/dB of the four-component calculation, AO basis; obj is
    the NMR object with the balance and gauge."""
    mol = mf.mol
    h1 = obj.get_fock()
    if x4c.is_dks(mf):
        from pyscf import lib
        from pyscf.prop.nmr import dks
        ni = mf._numint
        hyb = xc_type(mf)[1]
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


# ----------------------------------------- x2c with London orbitals

def _dirac_one_electron(mol):
    """h, S and dh/dB, dS/dB of the one-electron Dirac equation with
    restricted magnetic balance and London orbitals, spinor basis."""
    from pyscf import lib, scf
    c = lib.param.LIGHT_SPEED
    mf = scf.dhf.DHF(mol)
    h, s = mf.get_hcore(), mf.get_ovlp()
    n = mol.nao_2c()
    ovl = mol.intor('int1e_govlp_spinor', 3)
    tg = mol.intor('int1e_spgsp_spinor', 3)
    vg = mol.intor('int1e_gnuc_spinor', 3)
    wg = mol.intor('int1e_spgnucsp_spinor', 3)
    t1 = mol.intor('int1e_giao_sa10sp_spinor', 3)
    v1 = mol.intor('int1e_giao_sa10nucsp_spinor', 3)
    t1, v1 = t1 + dagger(t1), v1 + dagger(v1)
    h1 = np.zeros((3, 2 * n, 2 * n), complex)
    s1 = np.zeros_like(h1)
    h1[:, :n, :n] = vg
    h1[:, n:, :n] = 0.5 * (tg + t1)
    h1[:, :n, n:] = dagger(h1[:, n:, :n])
    h1[:, n:, n:] = (wg + v1) * (0.25 / c**2) - 0.5 * (tg + t1)
    s1[:, :n, :n] = ovl
    s1[:, n:, n:] = (tg + t1) * (0.25 / c**2)
    return h, s, h1, s1


SCREENINGS = ('none', 'snso')


def snso_factors(mol):
    """sqrt(Q(l)/Z) of each spherical basis function for the screened-nuclear
    spin-orbit model of Boettger [Phys. Rev. B 62, 7809 (2000)]: Q = 0, 2,
    10, 28 for s, p, d, f and l(l+1)(2l+1)/3 beyond. Where Q(l) is not below
    the nuclear charge, the Q of the highest l for which it is below is
    taken (as in the modified scheme of Filatov, Zou and Cremer), so that
    hydrogen is not screened."""
    q = []
    for ib in range(mol.nbas):
        l, z = mol.bas_angular(ib), mol.atom_charge(mol.bas_atom(ib))
        ql = [k * (k + 1) * (2 * k + 1) / 3 for k in range(l + 1)]
        if l == 0 or z <= 0:
            use = 0.0
        else:
            use = max([0.0] + [x for x in ql if x < z])
            q_l = ql[l]
            use = q_l if q_l < z else use
        q += [np.sqrt(use / z) if z > 0 else 0.0] * ((2 * l + 1) * mol.bas_nctr(ib))
    return np.array(q)


def _screen_spin_orbit(mol, h, h1):
    """Scale the spin-orbit part of W = (sigma.pi) V (sigma.pi) and of its
    field derivative in the small-small block of the Dirac matrices by
    1 - sqrt(Q_k Q_l / (Z_k Z_l)). In the field derivative the spin-dependent
    part contains V sigma_b as well, from sigma.(pi x V pi) with
    pi x pi = -i B. It belongs to the spin Zeeman term and is not scaled."""
    from pyscf import lib
    c = lib.param.LIGHT_SPEED
    n = mol.nao_2c()
    sph = np.vstack(mol.sph2spinor_coeff())
    q = snso_factors(mol)
    scale = np.kron(np.ones((2, 2)), np.outer(q, q))
    w0 = mol.intor('int1e_spnucsp_spinor')
    v1 = mol.intor('int1e_giao_sa10nucsp_spinor', 3)
    w1 = mol.intor('int1e_spgnucsp_spinor', 3) + v1 + dagger(v1)
    vnuc = mol.intor('int1e_nuc')
    pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])

    def change(w, zeeman=None):
        a = sph @ w @ dagger(sph)
        so = a - _spin_free(a)
        if zeeman is not None:
            so = so - zeeman
        return -dagger(sph) @ (so * scale) @ sph
    h, h1 = h.copy(), h1.copy()
    h[n:, n:] += change(w0) * (0.25 / c**2)
    for b in range(3):
        h1[b, n:, n:] += change(w1[b], np.kron(pauli[b], vnuc)) * (0.25 / c**2)
    return h, h1


def x2c_core(mol, spin_free=False, screening='none'):
    """The one-electron X2C Hamiltonian and its field derivative for London
    orbitals, in the basis (alpha, beta) x AO. The transformation is that of
    the one-electron Dirac equation in the same basis and follows the field.
    spin_free: without the spin-dependent part (spin-orbit coupling and the
    spin Zeeman term) of the transformed Hamiltonian. It is dropped after the
    decoupling, so the energy is not that of the usual spin-free X2C.
    screening='snso': the spin-orbit coupling of the nuclei is reduced by the
    factors of snso_factors(), a model of the screening by the electrons."""
    from scipy.linalg import eigh
    if any(mol.bas_nprim(i) != 1 for i in range(mol.nbas)):
        raise NotImplementedError('xdens2c: the X2C transformation needs an uncontracted basis (unc-...)')
    if screening not in SCREENINGS:
        raise ValueError('xdens2c: screening must be one of %s' % (SCREENINGS,))
    h, s, h1, s1 = _dirac_one_electron(mol)
    if screening == 'snso':
        h, h1 = _screen_spin_orbit(mol, h, h1)
    e, c = eigh(h, s)
    u, du = decouple(e, c, s, h1, s1)
    core = dagger(u) @ h @ u
    core1 = []
    for w, hb in zip(du, h1):
        t = dagger(w) @ h @ u
        core1.append(t + dagger(t) + dagger(u) @ hb @ u)
    sph = np.vstack(mol.sph2spinor_coeff())
    core = sph @ core @ dagger(sph)
    core1 = np.array([sph @ x @ dagger(sph) for x in core1])
    if spin_free:
        core, core1 = _spin_free(core), np.array([_spin_free(x) for x in core1])
    return core, core1


def _spin_free(h):
    return np.kron(np.eye(2), 0.5 * pauli_parts(h)[0])


def x2c_scf(mol, xc=None, grid=5, spin_free=False, screening='none'):
    """GHF or closed-shell GKS with that core, converged. The two-electron
    interaction is the untransformed Coulomb interaction."""
    from pyscf import dft, scf
    if mol.spin != 0 or mol.nelectron % 2:
        raise NotImplementedError('xdens2c: closed-shell molecules only')
    core, core1 = x2c_core(mol, spin_free, screening)
    mf = scf.GHF(mol) if xc is None else dft.GKS(mol)
    if xc is not None:
        mf.xc = xc
        mf.grids.level = grid
    mf.get_hcore = lambda *args, **kwargs: core
    mf._keys = set(mf._keys) | {'x2c_giao_core1', 'x2c_giao_spin_free', 'x2c_giao_screening'}
    mf.x2c_giao_core1, mf.x2c_giao_spin_free, mf.x2c_giao_screening = core1, spin_free, screening
    mf.conv_tol, mf.conv_tol_grad, mf.max_cycle = 1e-11, 1e-8, 200
    mf.kernel(dm0=np.kron(np.eye(2), 0.5 * scf.RHF(mol).get_init_guess()))
    return mf


def x2c_giao_response(mf, tol=1e-10):
    """D and dD/dB_x,y,z of x2c_scf(), London orbitals, basis (alpha, beta)
    x AO. The spin-density kernel is the triplet kernel, as for 4c."""
    from pyscf import dft, lib
    from pyscf.prop.nmr import dhf, dks
    from pyscf.scf import _vhf
    mol = mf.mol
    if not mf.converged:
        raise RuntimeError('xdens2c: the SCF did not converge')
    n = mol.nao_2c()
    sph = np.vstack(mol.sph2spinor_coeff())
    d0 = mf.make_rdm1()

    def to_spinor(d):
        return dagger(sph) @ d @ sph

    def large(d):
        """spinor density as the large block of a four-component one"""
        out = np.zeros(d.shape[:-2] + (2 * n, 2 * n), complex)
        out[..., :n, :n] = d
        return out

    def back(v):
        return np.array([sph @ x[:n, :n] @ dagger(sph) for x in v])

    is_ks = hasattr(mf, 'xc')
    hyb, kern = 1.0, None
    f1 = np.array(mf.x2c_giao_core1)
    # Coulomb and exchange integrals over London orbitals
    vj, vk = _vhf.rdirect_mapdm('int2e_g1_spinor', 'a4ij', ('lk->s2ij', 'jk->s1il'),
                                np.array(to_spinor(d0), order='C'), 3, mol._atm, mol._bas, mol._env)
    vj = np.array([lib.hermi_triu(x, 1) for x in vj])
    vk = vk + dagger(vk)
    if is_ks:
        ref = dft.dks.DKS(mol)
        ref.xc, ref.grids = mf.xc, mf.grids
        ni = ref._numint
        xctype, hyb = xc_type(ref)
        mem = max(2000, mf.max_memory * .8 - lib.current_memory()[0])
        if xctype != 'HF':
            d4 = large(to_spinor(d0))
            vxc, kern = dks.closed_shell_kernel(ni, mol, mf.grids, mf.xc, d4, mem, with_vxc=True)
            f1 += back(dks.explicit_xc_matrices(ni, mol, mf.grids, xctype, vxc, kern, d4, 'RMB', None,
                                                'sigma', mem))
    f1 += back(vj - hyb * vk)
    s1 = np.array([sph @ x @ dagger(sph) for x in mol.intor('int1e_govlp_spinor', 3)])

    c, occ = mf.mo_coeff, mf.mo_occ > 0
    co = c[:, occ]
    nmo, nocc = c.shape[1], co.shape[1]

    def density(x):
        t = np.einsum('pa,xai,qi->xpq', c, x.reshape(-1, nmo, nocc), co.conj(), optimize=True)
        return t + dagger(t)

    def induced(x):
        # no induced charge density, hence no Coulomb term
        d = density(x)
        v = np.zeros_like(d)
        if abs(hyb) > 1e-10:
            v -= hyb * np.array([mf.get_k(mol, y, hermi=1) for y in d])
        if kern is not None:
            v += back(dks.kernel_response(ni, mol, mf.grids, mf.xc, kern, large(to_spinor(d)), 'sigma', mem))
        return (dagger(c) @ v @ co).ravel()

    h1mo, s1mo = dagger(c) @ f1 @ co, dagger(c) @ s1 @ co
    mo1 = dhf._solve_withs1_real(induced, mf.mo_energy, mf.mo_occ, h1mo, s1mo, max_cycle=200, tol=tol)[0]
    mo1 = np.asarray(mo1).reshape(3, nmo, nocc)
    d1 = density(mo1)
    e = mf.mo_energy
    rhs = (h1mo - s1mo * e[occ])[:, ~occ]
    resid = rhs + induced(mo1).reshape(mo1.shape)[:, ~occ] + (e[~occ, None] - e[occ]) * mo1[:, ~occ]
    rel = [float(np.linalg.norm(r) / max(np.linalg.norm(b), 1e-12)) for r, b in zip(resid, rhs)]
    if not all(x <= MAX_RESIDUAL for x in rel):
        raise RuntimeError('xdens2c: response equations not converged (%s)' % rel)
    s = np.kron(np.eye(2), mol.intor('int1e_ovlp'))
    return d0, d1, {
        'response_relative_residual': rel,
        'idempotency_error': [float(abs(x @ s @ d0 + d0 @ s @ x + d0 @ y @ d0 - x).max())
                              for x, y in zip(d1, s1)]}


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


def export_x2c_giao(mf, outdir='.'):
    """Files for a reference made by x2c_scf(), London orbitals."""
    d0, d1, checks = x2c_giao_response(mf)
    is_ks = hasattr(mf, 'xc')
    info = {'producer': 'x2c-giao', 'method': 'GKS' if is_ks else 'GHF',
            'hamiltonian': 'one-electron %s X2C, untransformed two-electron interaction'
                           % ('spin-free' if mf.x2c_giao_spin_free else 'spin-orbit'),
            'response': 'coupled, decoupling follows the field'}
    info['spin_orbit_screening'] = getattr(mf, 'x2c_giao_screening', 'none')
    if is_ks:
        info.update(xc=str(mf.xc), spin_density='sigma', xc_grid_level=mf.grids.level)
    return _write(mf, outdir, d0, d1, None, info, checks)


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
    ap.add_argument('--producer', choices=('x2c', 'x2c-giao', '4c'), required=True)
    ap.add_argument('--gauge', type=float, nargs=3, default=None, metavar=('X', 'Y', 'Z'),
                    help='common gauge origin in bohr (default: 0 0 0 for x2c, London orbitals for 4c; not for x2c-giao)')
    ap.add_argument('--balance', type=str.upper, choices=('RMB', 'RKB'), default='RMB')
    ap.add_argument('--xc', default=None, help='4c, x2c-giao: Kohn-Sham functional instead of Hartree-Fock')
    ap.add_argument('--grid', type=int, default=5, help='PySCF grid level for --xc (default 5)')
    ap.add_argument('--spin-density', choices=('betasigma', 'sigma'), default='betasigma')
    ap.add_argument('--spin-free', action='store_true', help='x2c-giao: without spin-orbit coupling')
    ap.add_argument('--screening', choices=SCREENINGS, default='none',
                    help='x2c-giao: snso reduces the spin-orbit coupling of the nuclei by the '
                         'screened-nuclear factors of Boettger (default: none)')
    a = ap.parse_args()
    if a.spin_free and a.producer != 'x2c-giao':
        ap.error('--spin-free goes with --producer x2c-giao')
    if a.screening != 'none' and a.producer != 'x2c-giao':
        ap.error('--screening goes with --producer x2c-giao')
    from pyscf import dft, gto, scf
    mol = gto.M(atom=a.xyz, basis=a.basis, charge=a.charge, unit='Angstrom')
    if a.producer == 'x2c':
        if a.xc is not None:
            ap.error('--xc goes with --producer 4c or x2c-giao')
        mf = scf.GHF(mol).x2c1e()
        mf.conv_tol, mf.conv_tol_grad = 1e-12, 1e-8
        mf.kernel()
        info = export_x2c(mf, a.outdir, a.gauge or (0, 0, 0))
    elif a.producer == 'x2c-giao':
        if a.gauge is not None:
            ap.error('--producer x2c-giao uses London orbitals, --gauge is not possible')
        info = export_x2c_giao(x2c_scf(mol, a.xc, a.grid, a.spin_free, a.screening), a.outdir)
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
