#!/usr/bin/env python3
"""
xdens2c_open: GIMIC input for two-component (spin-orbit) currents of
open-shell molecules (experimental).

Writes MOL, XDENS_2C (format version 2) and xdens2c.json for a molecule with
unpaired electrons, as specified in doc/two-component-density-format.md.
GIMIC reads the files with xdens2c="XDENS_2C" and gives the thermal average
of the Pauli current density at Properties.temperature,

    T_ab(r; T) = T^orb_ab(r) - S(S+1)/(6kT) sum_u J_au(r) g_bu ,

or one of its two parts (xdens2c_part=orbital or curie). J_u is the current
at zero field of the state with the effective spin along u, per unit of
spin; with two-component orbitals it is almost entirely the curl of the spin
density.

Two producers:

x2c   Generalised Hartree-Fock, or Kohn-Sham with --xc, with the
      one-electron spin-orbit X2C Hamiltonian and London orbitals, as the producer x2c-giao of
      xdens2c.py: the transformation is that of the one-electron Dirac
      equation and follows the field, the two-electron interaction is not
      transformed. Three determinants magnetised along the principal axes
      of the g tensor give the zero-field currents and g; the orbital part
      comes from the response of each determinant to the field direction
      that exerts no torque on its magnetisation. The spin-orbit coupling
      is that of the bare nuclei, without the screening by the other
      electrons: the deviations of g from 2 that it causes come out too
      large (60 to 80 % for NH2). By default it is therefore reduced by the
      screened-nuclear factors of Boettger (--screening snso, see
      xdens2c.py), which removes most of that error; --screening none
      switches that off. Needs an uncontracted basis.

4c    The exact two-component representation of the Kramers-unrestricted
      Dirac-Hartree-Fock (with --xc: Dirac-Kohn-Sham) determinants of
      xdens4c_open.py and of their
      response: each determinant is decoupled with its own converged Fock
      matrix and the decoupling follows the field. The densities hold the
      same state as those of xdens4c_open.py, so the difference between the
      currents of the two files is the picture-change error of the
      non-relativistic current operator.

Needs pyscf.prop.nmr.dhf_ku (and dks_ku for Kohn-Sham; GGA also the mcfun
library) of mariavd/pyscf-properties.

Limits: Hartree-Fock or Kohn-Sham with LDA, GGA and global hybrids; one
unpaired electron or a state whose zero-field splitting is small compared
with kT; no orbital degeneracy.

Command line:
    xdens2c_open.py molecule.xyz outdir --basis unc-cc-pvdz --producer x2c
               [--charge 0] [--spin 1]   (number of unpaired electrons)
               [--screening none] [--xc PBE0] [--grid 5]
    xdens2c_open.py molecule.xyz outdir --basis unc-cc-pvdz --producer 4c
               [--xc PBE0] [--grid 5] [--spin-density betasigma|sigma]
               [--charge 0] [--spin 1]
               [--balance RMB|RKB]  (default RMB)
               [--gauge X Y Z]      (common gauge origin in bohr instead of
                                     London orbitals)

From Python:
    import xdens2c_open
    xdens2c_open.export_x2c(mol, 'outdir')        # mol.spin = 1
    xdens2c_open.export_4c(mol, 'outdir')
"""
import argparse
import importlib.util
import json
import os
import tempfile
from pathlib import Path

import numpy as np


def _load(name):
    spec = importlib.util.spec_from_file_location(
        name, Path(__file__).resolve().parent / (name + '.py'))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


x2c = _load('xdens2c')
x4o = _load('xdens4c_open')
x4c = x2c.x4c
p2g = x2c.p2g
dagger = x2c.dagger

VERSION = 2
MAX_FORMAT_ERROR = 1e-8


def fourc_determinants(pnmr):
    """The Pauli matrices P^0, P^x, P^y, P^z (spherical AO basis) of the
    determinants of a dhf_ku.PNMR object after kernel(), and of their
    response to the field directions pnmr.fields: p0[i, k], p1[i, k]. Also
    the largest error of the back transformation to four components."""
    mol = pnmr.mol
    n = mol.nao_2c()
    sph = np.vstack(mol.sph2spinor_coeff())
    p0, p1, err = [], [], 0.0
    for i, mf in enumerate(pnmr.mfs):
        obj = pnmr.response(i)._with_setup()
        f = pnmr.fields[i]
        dm0 = mf.make_rdm1()
        dm1 = obj.density_response(pnmr.mo1[i])
        f1 = np.einsum('x,xpq->pq', f, obj.get_fock(dm0)) + obj.induced_potential(dm1)
        s1 = np.einsum('x,xpq->pq', f, obj.get_ovlp(mol))
        u, du = x2c.decouple(mf.mo_energy, mf.mo_coeff, mf.get_ovlp(), [f1], [s1])
        rinv = np.linalg.inv(u[:n])
        d0 = rinv @ dm0[:n, :n] @ dagger(rinv)
        t = du[0][:n] @ d0 @ dagger(u[:n])
        d1 = rinv @ (dm1[:n, :n] - t - dagger(t)) @ dagger(rinv)
        t = du[0] @ d0 @ dagger(u)
        err = max(err, abs(u @ d0 @ dagger(u) - dm0).max(),
                  abs(u @ d1 @ dagger(u) + t + dagger(t) - dm1).max())
        p0.append(x2c.pauli_parts(sph @ d0 @ dagger(sph)))
        p1.append(x2c.pauli_parts(sph @ d1 @ dagger(sph)))
    return np.array(p0), np.array(p1), float(err)


def current_from_spinors(mol, p0, p1, field, xyz, gauge=None, step=2e-3):
    """The Pauli current (GIMIC's sign) of the density P0 + h P1 in the
    field h * field, with explicit complex London phases: its value at
    h = 0 and its derivative with respect to h (two steps, Richardson).
    Shares no formula with GIMIC. p0[k], p1[k]: spherical AO basis."""
    ao = mol.eval_gto('GTOval_sph_deriv1', xyz)
    centre = np.zeros((mol.nao, 3))
    for ia, (_, _, a0, a1) in enumerate(mol.aoslice_by_atom()):
        centre[a0:a1] = mol.atom_coord(ia)

    def current(h):
        b = h * np.asarray(field, float)
        dens = p0 + h * p1
        phi, dphi = ao[0].astype(complex), ao[1:].astype(complex)
        if gauge is None:           # exp(-i/2 (B x R).r)
            q = 0.5 * np.cross(b, centre)
            phase = np.exp(-1j * xyz @ q.T)
            dphi = (dphi - 1j * q.T[:, None] * phi) * phase
            phi = phi * phase
            a = 0.5 * np.cross(b, xyz)
        else:
            a = 0.5 * np.cross(b, xyz - np.asarray(gauge))
        right = np.einsum('kmn,pn->kpm', dens, phi.conj())
        grad = np.einsum('xpm,kpm->xkp', dphi, right)           # (grad psi) psi*
        rho = np.einsum('pm,kpm->kp', phi, right).real
        ds = 2 * grad[:, 1:].real                               # d_m s_n
        return (grad[:, 0].imag + rho[0] * a.T + 0.5 * np.einsum('amn,mnp->ap', x2c.EPS, ds)).T

    d1, d2 = [(current(h) - current(-h)) / (2 * h) for h in (step, step / 2)]
    return current(0.0), (4 * d2 - d1) / 3


def tensors_from_matrices(phi, dphi, xyz, m0, m1, mz, weights, centre, gauge):
    """T_orb[point, a, b] and J[point, a, u] from the matrices of the file
    with the formulas of the format document."""
    n = phi.shape[1]
    p = np.zeros((4, 4, n, n), complex)
    p[1:, 0], p[1:, 1:] = 1j * m1[:, 0], m1[:, 1:]
    t = x2c.tensor_from_matrices(phi, dphi, xyz, p, centre, gauge)
    for i in range(3):
        p = np.zeros((4, 4, n, n), complex)
        p[0, 0], p[0, 1:] = m0[i, 0], 1j * m0[i, 1:]
        t += np.einsum('pac,bc->pab', x2c.tensor_from_matrices(phi, dphi, xyz, p, centre, gauge),
                       weights[:, i])
    p = np.zeros((4, 4, n, n), complex)
    p[1:, 0], p[1:, 1:] = 1j * mz[:, 0], mz[:, 1:]
    # without unperturbed matrices this is the current of the matrices alone
    j = x2c.tensor_from_matrices(phi, dphi, xyz, p, centre, (0, 0, 0))
    return t, j


def write_xdens2c(path, gauge, spin, g, weights, m0, m1, mz):
    """Format version 2. m0[i] = Re P^0, Im P^x, Im P^y, Im P^z of
    determinant i; m1[b] = Im dP^0/dB_b, Re dP^k/dB_b of the orbital
    response; mz[u] = Im P^0, Re P^k of the zero-field state with the
    effective spin along u, per unit of spin."""
    m0, m1, mz = (np.asarray(x, float) for x in (m0, m1, mz))
    n = m0.shape[-1]
    if not m0.shape == m1.shape == mz.shape == (3, 4, n, n):
        raise ValueError('xdens2c_open: unexpected matrix shapes')
    g, weights = np.asarray(g, float), np.asarray(weights, float)
    if g.shape != (3, 3) or weights.shape != (3, 3, 3):
        raise ValueError('xdens2c_open: unexpected shape of g or of the weights')
    if not all(np.all(np.isfinite(x)) for x in (m0, m1, mz, g, weights)):
        raise ValueError('xdens2c_open: non-finite numbers')
    with open(path, 'w') as f:
        f.write('%s %d\n%s\n%d\n%d\n' % (x2c.FORMAT, VERSION, x2c.DENSITY_TYPE, n, gauge is None))
        f.write('%.15g %.15g %.15g\n' % tuple((0, 0, 0) if gauge is None else gauge))
        f.write('%.15g\n' % spin)
        for row in g:                                   # g[field b][spin u]
            f.write('%.15g %.15g %.15g\n' % tuple(row))
        for b in range(3):                              # weights[b][i][c]
            for i in range(3):
                f.write('%.15g %.15g %.15g\n' % tuple(weights[b, i]))
        for m in (*m0.reshape(12, n, n), *m1.reshape(12, n, n), *mz.reshape(12, n, n)):
            np.savetxt(f, m.T.reshape(-1), fmt='%22.14E')
            f.write('\n')


def _write(mol, mf, outdir, p0, p1, fields, directions, spin, g, gauge, info, checks):
    """p0[i, k], p1[i, k]: Pauli matrices of determinant i (magnetised along
    directions[i]) and of its response to the field direction fields[i]."""
    import pyscf
    from pyscf import lib
    outdir = Path(outdir)
    for name in ('MOL', 'XDENS_2C', 'xdens2c.json', 'XDENS', 'XDENS4C', 'XDENS_NUC'):
        if (outdir / name).exists():
            raise FileExistsError('xdens2c_open: %s exists in %s; use a new directory'
                                  % (name, outdir))
    herm = float(max(abs(p0 - dagger(p0)).max(), abs(p1 - dagger(p1)).max()))
    if not herm <= x2c.MAX_SYMMETRY_ERROR * max(1.0, float(abs(p0).max()), float(abs(p1).max())):
        raise RuntimeError('xdens2c_open: the density matrices are not Hermitian (%.1e)' % herm)
    checks['hermiticity_error'] = herm
    p0, p1 = 0.5 * (p0 + dagger(p0)), 0.5 * (p1 + dagger(p1))
    finv = np.linalg.inv(fields)
    weights = np.einsum('bi,ic->bic', finv, fields)

    molc, blocks, to_gimic = p2g._to_gimic(mf)

    def conv(m):
        return np.array([to_gimic(x) for x in m])

    def even(p):        # Re P^0, Im P^k
        return np.concatenate([p[:1].real, p[1:].imag])

    def odd(p):         # Im P^0, Re P^k
        return np.concatenate([p[:1].imag, p[1:].real])

    m0 = np.array([conv(even(p)) for p in p0])
    mz = np.tensordot(np.linalg.inv(directions), np.array([conv(odd(p)) for p in p0]), axes=1) / spin
    m1 = np.tensordot(finv, np.array([conv(odd(p)) for p in p1]), axes=1)

    # the whole conversion against the current of the spinors
    xyz = x4c.reference_points(mol)
    ref = [current_from_spinors(mol, p0[i], p1[i], fields[i], xyz, gauge) for i in range(3)]
    t_ref = np.einsum('bi,ipa->pab', finv, np.array([r[1] for r in ref]))
    j_ref = np.einsum('ui,ipa->pau', np.linalg.inv(directions), np.array([r[0] for r in ref])) / spin
    order, scale = p2g._gimic_order_and_scale(molc, blocks)
    phi = (molc.eval_gto('GTOval_cart_deriv1', xyz) * scale)[:, :, order]
    centre = np.zeros((molc.nao_cart(), 3))
    for ia, (_, _, a0, a1) in enumerate(molc.aoslice_by_atom()):
        centre[a0:a1] = mol.atom_coord(ia)
    t, j = tensors_from_matrices(phi[0], phi[1:], xyz, m0, m1, mz, weights, centre[order], gauge)
    err = float(max(abs(t - t_ref).max(), abs(j - j_ref).max()))
    scale_ref = max(1.0, float(abs(t_ref).max()), float(abs(j_ref).max()))
    if not (np.all(np.isfinite(t_ref)) and np.all(np.isfinite(j_ref))
            and err <= MAX_FORMAT_ERROR * scale_ref):
        raise RuntimeError('xdens2c_open: the matrices do not reproduce the current of the '
                           'spinors (%.1e)' % err)
    checks['format_vs_spinors_max_error'] = err
    s = mol.intor('int1e_ovlp')
    checks['electrons'] = [float(np.einsum('ij,ji', p[0].real, s)) for p in p0]
    checks['spin_directions'] = np.asarray(directions).tolist()
    checks['field_directions'] = np.asarray(fields).tolist()
    checks['unperturbed_direction_dependence'] = float(abs(m0 - m0.mean(axis=0)).max())

    info = dict({'format': x2c.FORMAT, 'version': VERSION, 'density_type': x2c.DENSITY_TYPE,
                 'experimental': True}, **info)
    info.update({
        'gauge': 'London' if gauge is None else 'common origin',
        'gauge_origin_bohr': None if gauge is None else [float(x) for x in gauge],
        'london_phase': 'exp(-i/2 (B x R).r)',
        'derivatives': 'dP/dB in au for the Hamiltonian +1/2 B.(L + sigma), without prefactors',
        'spin_axes': 'x, y, z of the coordinates in MOL',
        'c_au': float(lib.param.LIGHT_SPEED),
        'nuclear_model': 'gaussian' if mol.nucmod else 'point',
        'charge': int(mol.charge), 'nelectron': int(mol.nelectron), 'spin': float(spin),
        'nbas_cart': int(m0.shape[-1]),
        'basis': mol.basis if isinstance(mol.basis, str) else 'custom',
        'geometry_bohr': [[mol.atom_symbol(i)] + [float(x) for x in mol.atom_coord(i)]
                          for i in range(mol.natm)],
        'programs': {'pyscf': pyscf.__version__, 'pyscf-properties': x4c.properties_revision()},
        'g': {'tensor': 'g[field][effective spin]', 'value': np.asarray(g).tolist()},
        'checks': checks,
        'reference_points': {
            'points_bohr': xyz.tolist(),
            'tensors': 'GIMIC convention (minus the electronic charge current), au. '
                       'T_orb[point][current][field]: per unit field. '
                       'J[point][current][effective spin]: zero-field current per unit of spin. '
                       'T(T) = T_orb - S(S+1)/(6kT) sum_u J[..][u] g[field][u]',
            'T_orb': t_ref.tolist(),
            'J': j_ref.tolist(),
        },
    })
    outdir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=outdir) as tmp:
        tmp = Path(tmp)
        p2g.write_mol(molc, blocks, tmp / 'MOL')
        write_xdens2c(tmp / 'XDENS_2C', gauge, spin, g, weights, m0, m1, mz)
        info['files'] = {name: {'sha256': x4c.sha256(tmp / name)} for name in ('MOL', 'XDENS_2C')}
        (tmp / 'xdens2c.json').write_text(json.dumps(info, indent=1, allow_nan=False) + '\n')
        for name in ('MOL', 'XDENS_2C', 'xdens2c.json'):
            os.replace(tmp / name, outdir / name)
    return info


# ------------------------------------------------------- X2C producer

PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


def london_two_electron(mol, dm, hyb=1.0):
    """Derivative of the two-electron part of the Fock matrix with respect
    to the field at fixed density, from the phases of the London orbitals;
    basis (alpha, beta) x AO, any Hermitian density. The third term is the
    Coulomb potential of the first-order charge density of the unperturbed
    density matrix. It vanishes for a closed shell. hyb scales the exchange
    (Kohn-Sham)."""
    from pyscf import lib
    from pyscf.scf import _vhf
    sph = np.vstack(mol.sph2spinor_coeff())
    d = np.array(dagger(sph) @ dm @ sph, order='C')
    arg = (3, mol._atm, mol._bas, mol._env)
    vj, vk = _vhf.rdirect_mapdm('int2e_g1_spinor', 'a4ij', ('lk->s2ij', 'jk->s1il'), d, *arg)
    vd = _vhf.rdirect_mapdm('int2e_g1_spinor', 'a4ij', ('ji->s2kl',), d, *arg)
    vd = np.asarray(vd).reshape(vj.shape)
    v = np.array([lib.hermi_triu(x, 1) for x in vj]) - hyb * (vk + dagger(vk))
    v = v + np.array([lib.hermi_triu(x, 1) for x in vd])
    return np.array([sph @ x @ dagger(sph) for x in v])


def _ghf_numint():
    """Numerical integration of pyscf.prop.nmr.dks_ku (a functional of the
    density and the spin density vector that is invariant under rotations
    of the spin) for density matrices in the basis (alpha, beta) x AO."""
    from pyscf.prop.nmr import dks_ku

    class GHFNumInt(dks_ku.NumInt):
        def get_vxc(self, mol, grids, xc_code, dms, spin=0, relativity=0, hermi=1,
                    max_memory=2000, verbose=None):
            sph = np.vstack(mol.sph2spinor_coeff())
            dms = np.asarray(dms)
            n, exc, v = dks_ku.NumInt.get_vxc(self, mol, grids, xc_code,
                                              dagger(sph) @ dms @ sph,
                                              max_memory=max_memory)
            return n, exc, sph @ v @ dagger(sph)

        r_vxc = nr_vxc = get_vxc
    return GHFNumInt()


def x2c_reference(mol, core, direction, uhf, conv_tol=1e-12, conv_tol_grad=1e-8, xc=None,
                  grid=None, collinear=None):
    """Converged generalised Hartree-Fock determinant with the one-electron
    X2C Hamiltonian core, started with the spin density of the unrestricted
    calculation uhf turned to direction. xc: generalised Kohn-Sham with
    this functional (LDA, GGA or a global hybrid), PySCF grid level grid and
    the form collinear of the functional (see pyscf.prop.nmr.dks_ku)."""
    from pyscf import scf, dft
    from pyscf.prop.nmr import dhf_ku
    u = np.asarray(direction, float)
    u = u / np.linalg.norm(u)
    da, db = uhf.make_rdm1()
    dm = np.kron(np.eye(2), 0.5 * (da + db)) + np.kron(np.einsum('x,xst->st', u, PAULI), 0.5 * (da - db))
    if xc is None:
        mf = scf.GHF(mol)
    else:
        mf = dft.GKS(mol)
        mf.xc = xc
        ni = _ghf_numint()
        if collinear is None:
            collinear = 'ncol' if ni._xc_type(xc) == 'LDA' else 'mcol'
        ni.collinear, ni.spin_density = collinear, 'sigma'
        mf._numint = ni
        # the pruning of the grid takes the density matrix for a spinor one
        mf.small_rho_cutoff = 0
        if grid is not None:
            mf.grids.level = grid
        x2c.xc_type(mf)
    mf.get_hcore = lambda *args, **kwargs: core
    mf.conv_tol, mf.conv_tol_grad, mf.max_cycle = conv_tol, conv_tol_grad, 200
    mf.direct_scf_tol = min(mf.direct_scf_tol, 1e-15)
    mf.verbose = 0
    # hold the direction of the magnetisation, see dhf_ku.constrain_spin
    dhf_ku.constrain_spin(mf, np.array([np.kron(x, mol.intor('int1e_ovlp')) for x in PAULI]))
    mf.kernel(dm0=dm)
    if not mf.converged:
        raise RuntimeError('xdens2c_open: the X2C calculation did not converge for the '
                           'magnetisation along %s' % (direction,))
    # One electron feels no field of its own: the two spin states stay
    # degenerate and the diagonalisation returns any combination of them
    homo = np.where(mf.mo_occ > 0)[0][-1]
    if homo + 1 < len(mf.mo_occ) and mf.mo_energy[homo + 1] - mf.mo_energy[homo] < 1e-9:
        pair = mf.mo_coeff[:, homo:homo + 2]
        su = np.kron(np.einsum('x,xst->st', u, PAULI), mol.intor('int1e_ovlp'))
        _, v = np.linalg.eigh(dagger(pair) @ su @ pair)
        mf.mo_coeff[:, homo:homo + 2] = pair @ v[:, ::-1]
    return mf


def _x2c_classes():
    """The response of one determinant and the driver, with the machinery of
    pyscf.prop.nmr.dhf_ku (spin-rotation modes, torque-free field direction,
    principal axes) and two-component matrices."""
    from pyscf.prop.nmr import dhf_ku

    class Response(dhf_ku._Response):
        def __init__(self, mf, core1):
            self._scf, self.mol = mf, mf.mol
            self.verbose, self.stdout = 0, mf.stdout
            self.mb, self.gauge_orig, self.rotation_origin = 'RMB', None, None
            self.core1 = core1
            self.hyb = x2c.xc_type(mf)[1] if hasattr(mf, 'xc') else 1.0
            self._sph = np.vstack(mf.mol.sph2spinor_coeff())

        def _xc(self, with_kernel=True):
            """vxc, fxc on the grid and the terms vpot, vker of the London
            orbitals (see dks_ku.explicit_xc_matrices), kept on the SCF
            object; None without a semilocal functional."""
            mf = self._scf
            if not hasattr(mf, 'xc') or mf._numint._xc_type(mf.xc) == 'HF':
                return None
            from pyscf.prop.nmr import dks_ku
            sph = self._sph
            cache = mf.__dict__.setdefault('_ku_cache', {})
            if 'fxc' not in cache and (with_kernel or 'vxc' not in cache):
                d = dagger(sph) @ mf.make_rdm1() @ sph
                vxc, fxc = dks_ku.cache_kernel(mf, d, 2 if with_kernel else 1)
                vpot, vker = dks_ku.explicit_xc_matrices(mf, vxc, fxc, d)
                cache['vxc'] = vxc
                cache['vpot'] = np.array([sph @ x @ dagger(sph) for x in vpot])
                if with_kernel:
                    cache['fxc'] = fxc
                    cache['vker'] = np.array([sph @ x @ dagger(sph) for x in vker])
            return cache

        def _fock_without_xc(self, dm0):
            return self.core1 + london_two_electron(self.mol, dm0, self.hyb)

        def get_fock(self, dm0=None, gauge_orig=None):
            """First-order Fock matrix at fixed density matrix. The
            exchange-correlation terms belong to the density matrix of the
            reference."""
            if dm0 is None:
                dm0 = self._scf.make_rdm1()
            h1 = self._fock_without_xc(dm0)
            xc = self._xc()
            if xc is not None:
                h1 = h1 + xc['vpot'] + xc['vker']
            return h1

        def energy_derivative(self):
            """dE/dB of the determinant at zero field,
            E1 = Tr[D (h1 + G1[D]/2)] + int v_xc . rho^(b) - Tr[W S1]."""
            mf = self._scf
            dm0 = mf.make_rdm1()
            occ = mf.mo_occ > 0
            co = mf.mo_coeff[:, occ]
            w = (co * mf.mo_energy[occ]) @ dagger(co)
            h1 = 0.5 * (self._fock_without_xc(dm0) + self._fock_without_xc(np.zeros_like(dm0)))
            xc = self._xc(with_kernel=False)
            if xc is not None:
                h1 = h1 + xc['vpot']
            return (np.einsum('xij,ji->x', h1, dm0)
                    - np.einsum('xij,ji->x', self.get_ovlp(), w)).real

        def induced_potential(self, dm1):
            """Change of the Fock matrix for a Hermitian change of the
            density matrix (one matrix)."""
            mf = self._scf
            if abs(self.hyb) > 1e-10:
                vj, vk = mf.get_jk(self.mol, dm1, hermi=0)
                v = vj - self.hyb * vk
            else:
                v = mf.get_j(self.mol, dm1, hermi=0)
            xc = self._xc()
            if xc is not None:
                from pyscf.prop.nmr import dks_ku
                sph = self._sph
                v = v + sph @ dks_ku.kernel_matrices(mf, xc['fxc'], dagger(sph) @ dm1 @ sph)[0] @ dagger(sph)
            return v

        def get_ovlp(self, mol=None):
            sph = self._sph
            return np.array([sph @ x @ dagger(sph)
                             for x in self.mol.intor('int1e_govlp_spinor', 3)])

        def _setup(self):
            mf = self._scf
            c = mf.mo_coeff
            self._occ = mf.mo_occ > 0
            self._vir = ~self._occ
            co = c[:, self._occ]
            self._gap = mf.mo_energy[self._vir][:, None] - mf.mo_energy[self._occ]
            self._shape = (self._vir.sum(), self._occ.sum())

            def vind(x):
                x = np.asarray(x).reshape(-1, c.shape[1], co.shape[1])
                d = np.einsum('pa,xai,qi->xpq', c, x, co.conj(), optimize=True)
                d = d + dagger(d)
                v = [self.induced_potential(y) for y in d]
                return np.einsum('pa,xpq,qi->xai', c.conj(), np.array(v), co, optimize=True).ravel()
            self._vind = vind

        def _spin_matrices(self):
            return np.array([np.kron(p, self.mol.intor('int1e_ovlp')) for p in PAULI])

        def _spin_rotations(self):
            c = self._scf.mo_coeff
            co, cv = c[:, self._occ], c[:, self._vir]
            return [-0.5j * dagger(cv) @ s @ co for s in self._spin_matrices()]

        def _magnetisation(self):
            return np.einsum('xij,ji->x', self._spin_matrices(), self._scf.make_rdm1()).real

        def _ket_derivative_overlap(self, origin):
            # <mu | -(i/2) [(R_nu - origin) x r]_b | nu>
            mol = self.mol
            centre = np.zeros((mol.nao, 3))
            for ia, (_, _, a0, a1) in enumerate(mol.aoslice_by_atom()):
                centre[a0:a1] = mol.atom_coord(ia) - np.asarray(origin)
            with mol.with_common_origin((0, 0, 0)):
                r = mol.intor('int1e_r', 3)
            s01 = -0.5j * np.einsum('bcd,nc,dmn->bmn', x2c.EPS, centre, r)
            return np.array([np.kron(np.eye(2), x) for x in s01])

        def shielding(self, f, mo1):
            raise NotImplementedError

    class Driver(dhf_ku.PNMR):
        def __init__(self, mol, screening=x2c.DEFAULT_SCREENING, xc=None, grid=None, collinear=None):
            dhf_ku.PNMR.__init__(self, mol)
            self.screening = screening
            self.xc, self.grid, self.collinear = xc, grid, collinear
            if any(mol.bas_nprim(i) != 1 for i in range(mol.nbas)):
                raise NotImplementedError('xdens2c_open: the X2C producer needs an uncontracted basis (unc-...)')
            self.core, self.core1 = x2c.x2c_core(mol, screening=screening)
            self._keys = set(self.__dict__.keys())

        def _start(self):
            if self.xc is None:
                return dhf_ku.PNMR._start(self)
            from pyscf.prop.nmr import dks_ku
            return dks_ku.start(self.mol, self.xc, self.grid)

        def _reference(self, direction, uhf):
            return x2c_reference(self.mol, self.core, direction, uhf, self.scf_conv_tol,
                                 self.scf_conv_tol_grad, self.xc, self.grid, self.collinear)

        def _magnetisation(self, mf):
            return self._response(mf)._magnetisation()

        def _response(self, mf):
            return Response(mf, self.core1)

        def _hyperfine(self):
            # needs the transformed hyperfine operator
            self.hfc = self.hfc_reduced = None

        def kernel(self):
            self.zero_field()
            self.mo1, self.info, fields = [], [], []
            for i in range(3):
                f, mo1, info = self.response(i).torque_free_response(self.conv_tol,
                                                                     self.max_cycle_cphf)
                fields.append(f)
                self.mo1.append(mo1)
                self.info.append(info)
            self.fields = np.array(fields)
            return self.g

    return Response, Driver


def x2c_driver(mol, screening=x2c.DEFAULT_SCREENING, xc=None, grid=None, collinear=None):
    """Object with the three X2C determinants of mol; kernel() gives the g
    tensor and the response. Attributes as dhf_ku.PNMR, without hyperfine
    tensors and shieldings. screening: see xdens2c.x2c_core. xc, grid,
    collinear: Kohn-Sham, see x2c_reference."""
    x4o.check_molecule(mol)
    return _x2c_classes()[1](mol, screening, xc, grid, collinear)


def _check_same_molecule(mol, other):
    """The densities are those of the driver and the spin, the charge and
    the geometry written to the files those of mol: they must be one
    molecule (a doublet driver with a quartet mol scales the Curie term by
    5/3)."""
    same = (mol.spin == other.spin and mol.nelectron == other.nelectron
            and all(np.array_equal(a, b) for a, b in ((mol._atm, other._atm), (mol._bas, other._bas),
                                                       (mol._env, other._env))))
    if not same:
        raise ValueError('xdens2c_open: the driver was set up for another molecule (geometry, basis set, '
                         'charge or spin) than the one to export')


def export_x2c(mol, outdir='.', screening=x2c.DEFAULT_SCREENING, driver=None, xc=None, grid=None):
    """Files for generalised Hartree-Fock or Kohn-Sham (xc, grid)
    determinants with the one-electron spin-orbit X2C Hamiltonian and London
    orbitals (as the producer x2c-giao of xdens2c.py). driver: an
    x2c_driver(mol) that has been set up."""
    from pyscf.prop.nmr import dhf_ku
    if driver is None:
        driver = x2c_driver(mol, screening, xc, grid)
    _check_same_molecule(mol, driver.mol)
    driver.kernel()
    x4o.check_soft_modes(driver, 'xdens2c_open')
    p0 = np.array([x2c.pauli_parts(mf.make_rdm1()) for mf in driver.mfs])
    p1 = np.array([x2c.pauli_parts(driver.response(i)._with_setup().density_response(driver.mo1[i]))
                   for i in range(3)])
    checks = {
        'scf_energy': [float(mf.e_tot) for mf in driver.mfs],
        'soft_mode_energies': [i['soft_mode_energies'] for i in driver.info],
        'response_relative_residual': [i['relative_residual'] for i in driver.info],
        'residual_torque': [i['residual_torque'] for i in driver.info],
        'scf_gradient_spin_rotation': [i['scf_gradient_spin_rotation'] for i in driver.info],
        'scf_gradient_rest': [i['scf_gradient_rest'] for i in driver.info],
        'spin_constraint': [i['spin_constraint'] for i in driver.info],
        'zero_field_splitting': x4o.zero_field_splitting(driver),
    }
    info = {'producer': 'x2c', 'method': 'GHF' if driver.xc is None else 'GKS',
            'hamiltonian': 'one-electron spin-orbit X2C, untransformed two-electron interaction',
            'spin_orbit_screening': driver.screening,
            'reference': 'three determinants with orthogonal magnetisations',
            'response': 'coupled, torque-free field direction per determinant, decoupling '
                        'follows the field'}
    if driver.xc is not None:
        info.update(xc=str(driver.xc), collinear=driver.mfs[0]._numint.collinear,
                    xc_grid_level=int(driver.mfs[0].grids.level))
    return _write(mol, driver.mfs[0], outdir, p0, p1, driver.fields, driver.directions,
                  dhf_ku.effective_spin(mol), driver.g, None, info, checks)


def export_4c(mol, outdir='.', gauge=None, balance='RMB', temperature=298.15, pnmr=None,
              xc=None, grid=None, spin_density='betasigma'):
    """Files for the two-component representation of the Kramers-unrestricted
    Dirac-Hartree-Fock or Dirac-Kohn-Sham (xc, grid, spin_density)
    determinants of mol. gauge None: London orbitals. The temperature only
    enters the shieldings quoted in the JSON file. pnmr: a dhf_ku.PNMR or
    dks_ku.PNMR object of this molecule, if one has been set up already."""
    from pyscf.prop.nmr import dhf_ku
    x4o.check_molecule(mol)
    balance = balance.upper()
    x4c.format_version(gauge, balance)
    if gauge is not None:
        gauge = [float(x) for x in gauge]
        if len(gauge) != 3 or not np.all(np.isfinite(gauge)):
            raise ValueError('xdens2c_open: the gauge origin must be three finite numbers')
    if pnmr is None:
        if xc is None:
            pnmr = dhf_ku.PNMR(mol, temperature)
        else:
            from pyscf.prop.nmr import dks_ku
            pnmr = dks_ku.PNMR(mol, xc, temperature)
            pnmr.grids_level, pnmr.spin_density = grid, spin_density
        pnmr.verbose = 0
    pnmr.mb, pnmr.gauge_orig, pnmr.temperature = balance, gauge, temperature
    pnmr.kernel()
    x4o.check_soft_modes(pnmr, 'xdens2c_open')
    _check_same_molecule(mol, pnmr.mol)
    p0, p1, err = fourc_determinants(pnmr)
    if not err <= 1e-6:
        raise RuntimeError('xdens2c_open: the two-component densities do not reproduce the '
                           'four-component ones (%.1e)' % err)
    checks = {
        'scf_energy': [float(mf.e_tot) for mf in pnmr.mfs],
        'soft_mode_energies': [i['soft_mode_energies'] for i in pnmr.info],
        'response_relative_residual': [i['relative_residual'] for i in pnmr.info],
        'residual_torque': [i['residual_torque'] for i in pnmr.info],
        'scf_gradient_spin_rotation': [i['scf_gradient_spin_rotation'] for i in pnmr.info],
        'scf_gradient_rest': [i['scf_gradient_rest'] for i in pnmr.info],
        'back_transformation_error': err,
        'spin_constraint': [i['spin_constraint'] for i in pnmr.info],
        'zero_field_splitting': x4o.zero_field_splitting(pnmr),
    }
    info = {'producer': '4c', 'hamiltonian': 'Dirac-Coulomb, decoupled with the converged Fock '
            'matrix of each determinant', 'method': 'DKS' if hasattr(pnmr, 'xc') else 'DHF',
            'reference': 'Kramers-unrestricted, three determinants', 'balance': balance,
            'response': 'coupled, torque-free field direction per determinant, decoupling '
                        'follows the field',
            'four_component': {
                'hyperfine_MHz': {'tensor': 'A[nucleus][effective spin][nuclear moment]',
                                  'value': pnmr.hfc.tolist()},
                'shielding_ppm': {'tensor': 'sigma[nucleus][field][nuclear moment]',
                                  'temperature_K': float(temperature),
                                  'orbital': pnmr.sigma_orb.tolist(),
                                  'curie': pnmr.sigma_curie.tolist()}}}
    if hasattr(pnmr, 'xc'):
        ni = pnmr.mfs[0]._numint
        info.update(xc=str(pnmr.xc), collinear=ni.collinear, spin_density=ni.spin_density,
                    xc_grid_level=int(pnmr.mfs[0].grids.level))
    return _write(mol, pnmr.mfs[0], outdir, p0, p1, pnmr.fields, pnmr.directions,
                  dhf_ku.effective_spin(mol), pnmr.g, gauge, info, checks)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('xyz')
    ap.add_argument('outdir')
    ap.add_argument('--basis', required=True)
    ap.add_argument('--producer', required=True, choices=('x2c', '4c'))
    ap.add_argument('--screening', choices=x2c.SCREENINGS, default=None,
                    help='x2c: snso reduces the spin-orbit coupling of the nuclei by the '
                         'screened-nuclear factors of Boettger, none uses the bare nuclei '
                         '(default: %s)' % x2c.DEFAULT_SCREENING)
    ap.add_argument('--charge', type=int, default=0)
    ap.add_argument('--spin', type=int, default=1, help='number of unpaired electrons (default 1)')
    ap.add_argument('--balance', choices=('RMB', 'RKB'), default='RMB')
    ap.add_argument('--gauge', type=float, nargs=3, default=None, metavar=('X', 'Y', 'Z'),
                    help='common gauge origin in bohr (default: London orbitals)')
    ap.add_argument('--xc', default=None,
                    help='Kohn-Sham functional instead of Hartree-Fock (LDA, GGA, global hybrid)')
    ap.add_argument('--grid', type=int, default=5, help='PySCF grid level for --xc (default 5)')
    ap.add_argument('--spin-density', choices=('betasigma', 'sigma'), default='betasigma',
                    help='4c with --xc: spin density of the functional (default betasigma)')
    args = ap.parse_args()
    from pyscf import gto
    mol = gto.M(atom=args.xyz, basis=args.basis, charge=args.charge, spin=args.spin,
                unit='Angstrom')
    if args.producer == 'x2c':
        if args.gauge is not None or args.balance != 'RMB' or args.spin_density != 'betasigma':
            ap.error('--gauge, --balance and --spin-density go with --producer 4c')
        info = export_x2c(mol, args.outdir, args.screening or x2c.DEFAULT_SCREENING, xc=args.xc, grid=args.grid)
    else:
        if args.screening is not None:
            ap.error('--screening goes with --producer x2c')
        info = export_4c(mol, args.outdir, args.gauge, args.balance, xc=args.xc,
                         grid=args.grid, spin_density=args.spin_density)
    print('EXPERIMENTAL open-shell two-component export (producer %s, %s, format version %d).'
          % (info['producer'], info['gauge'], info['version']))
    print('E = %.10f Eh, g (diagonal) %s' % (info['checks']['scf_energy'][0],
                                              np.diag(info['g']['value']).round(7)))
    print('response residual %.1e, format check %.1e au'
          % (max(info['checks']['response_relative_residual']),
             info['checks']['format_vs_spinors_max_error']))


if __name__ == '__main__':
    main()
