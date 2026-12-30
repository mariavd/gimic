#!/usr/bin/env python3
"""
xdens4c: write GIMIC input for four-component current densities (experimental).

Writes MOL, XDENS4C and xdens4c.json from a closed-shell Dirac-Coulomb
Hartree-Fock or Kohn-Sham calculation with coupled response in PySCF, as
specified in
doc/four-component-density-format.md. GIMIC reads the files with the
keyword xdens4c="XDENS4C".

The default is restricted magnetic balance (RMB) with London orbitals:
the current does not depend on a gauge origin. For comparisons, --balance
RKB selects restricted kinetic balance and --gauge a common gauge origin.
RKB with a common origin is written in version 1 of the format, the other
three in version 2. A common origin, above all with RKB, makes the current
depend strongly on the origin; do not use it for ring-current strengths.

Needs PySCF and pyscf-properties with the real-linear DHF response solver
(mariavd/pyscf-properties f364feb or later). A Kohn-Sham reference (--xc;
LDA, GGA and meta-GGA functionals with global or range-separated exact
exchange) needs pyscf.prop.nmr.dks of that fork, which
has the exchange-correlation kernel of the spin-density response and the
exchange-correlation terms of the field-dependent basis; the current
operator and the files are the same as for Hartree-Fock. For basis sets
whose small-component overlap has eigenvalues below 1e-6 (diffuse or
uncontracted sets, heavy atoms), use mariavd/pyscf PR 1 or set
pyscf.scf.hf.remove_overlap_zero_eigenvalue = False before the SCF;
the exporter refuses a reference whose spinor space was reduced.

Command line:
    xdens4c.py molecule.xyz outdir --basis unc-cc-pvdz [--charge 0]
               [--balance RMB|RKB]  (default RMB)
               [--gauge X Y Z]      (common gauge origin in bohr instead of
                                     London orbitals)
               [--xc PBE]           (Dirac-Kohn-Sham instead of Hartree-Fock)
               [--grid LEVEL]       (PySCF grid level for --xc, default 5)
               [--tau-gauge dobson|ms]
                                    (meta-GGA: kinetic energy density
                                     tau(pi) - |j|^2/2n, the default, or
                                     tau(pi) of Maximoff and Scuseria)
               [--spin-density betasigma|sigma]
                                    (spin density of the kernel, default
                                     betasigma as in PySCF's ground state;
                                     sigma as in DIRAC and ReSpect)
               [--nuclei K L ...]   (the response to the magnetic moments of
                                     these nuclei instead of to a field:
                                     MOL, XDENS4C_NUC and xdens4c_nuc.json
                                     for the spin-spin couplings, format
                                     version 4, read with nucleus=K;
                                     no meta-GGAs)

From Python, after mf = scf.dhf.DHF(mol).run(conv_tol=1e-12, conv_tol_grad=1e-7):
    import xdens4c
    xdens4c.export(mf, 'outdir')                                  # RMB, London
    xdens4c.export(mf, 'outdir', gauge=(0, 0, 0), balance='RKB')  # version 1
mf can also be a dft.dks.DKS object (not the Kramers-restricted or
collinear-only variants that pyscf.prop.nmr.dks refuses).
    xdens4c.export_nuclear(mf, 'outdir', [1, 2])                  # version 4
"""
import argparse
import hashlib
import importlib.util
import json
import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np

FORMAT = 'GIMIC-XDENS4C'
PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
EPS = np.zeros((3, 3, 3))
EPS[0, 1, 2] = EPS[1, 2, 0] = EPS[2, 0, 1] = 1
EPS[0, 2, 1] = EPS[2, 1, 0] = EPS[1, 0, 2] = -1
MAX_SCF_GRAD = 1e-7
MAX_RESIDUAL = 1e-8   # relative residual of the response equations
# relative norm of the time-odd part of the reference density matrix:
# 1e-11 for converged closed shells, about 1 for broken-symmetry determinants
MAX_TIME_REVERSAL_DEFECT = 1e-6
ZERO_RHS = 1e-12      # below this norm of the right-hand side the residual is absolute
MAX_FORMAT_ERROR = 1e-10

_spec = importlib.util.spec_from_file_location(
    'pyscf2gimic', Path(__file__).resolve().parent / 'pyscf2gimic.py')
p2g = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(p2g)


def is_dks(mf):
    from pyscf import dft
    return isinstance(mf, dft.dks.KohnShamDFT)


def is_meta_gga(mf):
    return is_dks(mf) and mf._numint._xc_type(mf.xc) == 'MGGA'


def time_reversal_defect(mf):
    """||S^1/2 (D - T D T^-1) S^1/2|| / ||S^1/2 D S^1/2|| (Frobenius norms)
    for the density matrix D of the reference and the time-reversal
    operator T. Zero for a closed shell; it does not depend on how the
    occupied spinors are mixed among themselves."""
    from pyscf import scf
    dm = mf.make_rdm1()
    s = mf.get_ovlp()
    odd = dm - scf.dhf.time_reversal_matrix(mf.mol, dm)
    num = np.einsum('ij,ji->', s @ odd, s @ odd.conj().T).real
    den = np.einsum('ij,ji->', s @ dm, s @ dm.conj().T).real
    return float(np.sqrt(max(num, 0.) / den))


def check_reference(mf):
    """Refuse anything but a converged, closed-shell, full-rank
    Dirac-Coulomb HF or Kohn-Sham reference with tight thresholds.
    Closed shell means time-reversal symmetric, not only spin = 0 and an
    even number of electrons: a broken-symmetry determinant (opposite
    spins on the two atoms of a stretched bond) has both, and the
    closed-shell response equations give nonsense for it."""
    from pyscf import lib, scf
    mol = mf.mol
    if mol.has_ecp() or getattr(mol, '_pseudo', None):
        raise NotImplementedError('xdens4c: all-electron calculations only: the Dirac-Coulomb Hamiltonian '
                                  'has no effective core potentials or pseudopotentials')
    if not isinstance(mf, scf.dhf.DHF):
        raise NotImplementedError('xdens4c: Dirac-Hartree-Fock (scf.dhf.DHF) or '
                                  'Dirac-Kohn-Sham (dft.dks.DKS) only')
    if is_dks(mf):
        try:
            from pyscf.prop.nmr import dks
        except ImportError:
            raise NotImplementedError('xdens4c: a Kohn-Sham reference needs pyscf.prop.nmr.dks '
                                      '(mariavd/pyscf-properties)')
        # reference types and functional classes without a kernel (VV10)
        dks._check_method(mf)
        dks._xc_type(mf)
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
    defect = time_reversal_defect(mf)
    # written so that a NaN fails
    if not defect <= MAX_TIME_REVERSAL_DEFECT:
        raise RuntimeError('xdens4c: the reference is not time-reversal symmetric '
                           '(relative time-odd part of the density matrix %.1e, limit '
                           '%.0e): not a closed shell. Open-shell and broken-symmetry '
                           'references go through xdens4c_open.py' % (defect, MAX_TIME_REVERSAL_DEFECT))
    return grad


def solve_response(mf, gauge=None, balance='RMB', tol=1e-10, spin_density='betasigma',
                   tau_gauge='dobson'):
    """dD/dB_x,y,z in the four-component AO basis and the quality checks of
    the solution. gauge: common gauge origin (bohr), None for London
    orbitals. spin_density: definition used in the exchange-correlation
    kernel of a Kohn-Sham reference; tau_gauge: gauge-invariant form of the
    kinetic energy density of a meta-GGA ('dobson' or 'ms')."""
    from pyscf.prop import nmr
    mol = mf.mol
    if is_dks(mf):
        obj = nmr.DKS(mf)
        obj.spin_density = spin_density
        if is_meta_gga(mf):
            if tau_gauge not in ('dobson', 'ms'):
                raise ValueError("xdens4c: tau_gauge must be 'dobson' or 'ms'")
            obj.tau_gauge = tau_gauge
    else:
        obj = nmr.DHF(mf)
    obj.mb = balance
    obj.gauge_orig = None if gauge is None else tuple(float(x) for x in gauge)
    obj.cphf = True
    obj.conv_tol = tol
    obj.max_cycle_cphf = 200
    h1 = obj.get_fock()
    s1 = obj.get_ovlp(mol)
    c = mf.mo_coeff
    occ = mf.mo_occ > 0
    co, cv = c[:, occ], c[:, ~occ]
    mo1 = obj.solve_mo1(h1=c.conj().T @ h1 @ co, s1=c.conj().T @ s1 @ co)[0]
    tmp = (c @ mo1) @ co.conj().T
    dm1 = tmp + tmp.conj().transpose(0, 2, 1)

    # unpreconditioned residual of the coupled equations, all virtuals
    # including the negative-energy ones, relative to the right-hand side.
    # The induced potential is that of the method: Coulomb and exchange for
    # Hartree-Fock, kernel and scaled exchange for Kohn-Sham.
    v1 = obj.gen_vind(mf, c, mf.mo_occ)(mo1).reshape(mo1.shape)[:, ~occ, :]
    gaps = mf.mo_energy[~occ, None] - mf.mo_energy[occ]
    s1vo = (cv.conj().T @ s1 @ co) * mf.mo_energy[occ]
    rhs = cv.conj().T @ h1 @ co - s1vo
    res = rhs + v1 + gaps * mo1[:, ~occ, :]
    # a field direction without a right-hand side (symmetry) has no
    # relative residual: the residual itself must then be negligible
    rel = []
    for b in range(3):
        norm = float(np.linalg.norm(rhs[b]))
        rel.append(float(np.linalg.norm(res[b])) / (norm if norm > ZERO_RHS else 1.0))

    s = mf.get_ovlp()
    dm0 = mf.make_rdm1()
    checks = {
        'response_relative_residual': rel,
        # d Tr(SD)/dB and d(DSD - D)/dB, with the overlap derivative
        'trace_S_dD': [float(abs(np.trace(s @ dm1[b]) + np.trace(s1[b] @ dm0))) for b in range(3)],
        'idempotency_error': [float(abs(dm1[b] @ s @ dm0 + dm0 @ s @ dm1[b]
                                        + dm0 @ s1[b] @ dm0 - dm1[b]).max())
                              for b in range(3)],
        'hermiticity_error': float(abs(dm1 - dm1.conj().transpose(0, 2, 1)).max()),
    }
    if not np.all(np.isfinite(dm1)):
        raise RuntimeError('xdens4c: the first-order density is not finite')
    # written so that a NaN fails
    if not all(x <= MAX_RESIDUAL for x in rel):
        raise RuntimeError('xdens4c: response equations not converged '
                           '(relative residuals %s)' % ' '.join('%.1e' % x for x in rel))
    return dm1, checks


def scalar_spin(mol, dsl):
    """n and s^x, s^y, s^z of a small-large block in PySCF's real spherical
    basis."""
    ns = mol.nao_nr()
    u = np.vstack(mol.sph2spinor_coeff())          # rows: (spin, scalar AO)
    p = (u @ dsl @ u.conj().T).reshape(2, ns, 2, ns)
    n = p[0, :, 0, :] + p[1, :, 1, :]
    return n, np.array([np.einsum('sktl,ts->kl', p, x) for x in PAULI])


def scalar_spin_matrices(mol, dm1):
    """A[b] and B[b, n] of equation (1) in PySCF's real spherical basis."""
    n2c = mol.nao_2c()
    ns = [scalar_spin(mol, d[n2c:, :n2c]) for d in dm1]
    return np.array([n.imag for n, s in ns]), np.array([s.real for n, s in ns])


def unperturbed_matrices(mol, dm0):
    """N and S^x, S^y, S^z of equation (2), and the size of the parts that
    are zero by time-reversal symmetry."""
    n2c = mol.nao_2c()
    n, s = scalar_spin(mol, dm0[n2c:, :n2c])
    return np.concatenate([n.real[None], s.imag]), float(max(abs(n.imag).max(), abs(s.real).max()))


def tensor_from_spinors(mol, dm1, xyz, dm0=None, gauge=None, balance='RKB', nucleus=None):
    """T_ab = c Tr4[alpha_a rho^(b)] at the points xyz (bohr), from the
    four-component spinors with explicit Dirac matrices: shares no code with
    the scalar-spin matrices.

        rho^(b) = Phi D^(b) Phi^+ + Phi^(b) D0 Phi^+ + Phi D0 Phi^(b)+

    gauge None: London orbitals. RKB with a common origin has a
    field-independent basis and needs no dm0.

    nucleus: position (bohr) of a nucleus whose magnetic moment is the
    perturbation instead of a field; dm1 is then the response to the moment
    and the vector potential of the magnetic balance is e_b x r_K / r_K^3.
    There is no London phase."""
    from pyscf import lib
    c = lib.param.LIGHT_SPEED
    n2c, npt = mol.nao_2c(), len(xyz)
    large = mol.eval_gto('GTOval_spinor', xyz)
    small = mol.eval_gto('GTOval_sp_spinor', xyz) / (2 * c)
    phi = np.zeros((4, npt, 2 * n2c), complex)
    phi[:2, :, :n2c] = large
    phi[2:, :, n2c:] = small
    alpha = np.zeros((3, 4, 4), complex)
    alpha[:, :2, 2:] = PAULI
    alpha[:, 2:, :2] = PAULI
    london, rmb = gauge is None and nucleus is None, balance == 'RMB'
    centre = np.zeros((n2c, 3))
    for ia, (_, _, p0, p1) in enumerate(mol.aoslice_2c_by_atom()):
        centre[p0:p1] = mol.atom_coord(ia)
    if nucleus is not None:
        r_k = xyz - np.reshape(nucleus, (1, 3))
        pot = [np.broadcast_to((np.cross(e, r_k) / (np.linalg.norm(r_k, axis=1)**3)[:, None])[:, None, :],
                               (npt, n2c, 3)) for e in np.eye(3)]
    else:
        r_mu = xyz[:, None, :] - (centre[None] if london else np.reshape(gauge, (1, 1, 3)))
        pot = [0.5 * np.cross(e, r_mu) for e in np.eye(3)]
    t = np.zeros((npt, 3, 3))
    for b in range(3):
        rho = np.einsum('xpn,ypn->pxy', phi @ dm1[b], phi.conj())
        if london or rmb:
            phi1 = np.zeros_like(phi)
            if london:           # phase: -(i/2) (R x r)_b
                phi1 += phi * np.tile(-0.5j * np.cross(centre[None], xyz[:, None, :])[:, :, b], 2)
            if rmb:              # (1/2c) sigma.a chi, a = 1/2 e_b x rho for a field
                phi1[2:, :, n2c:] += np.einsum('mst,tpn,pnm->spn', PAULI, large, pot[b]) / (2 * c)
            x = np.einsum('xpn,ypn->pxy', phi1 @ dm0, phi.conj())
            rho += x + x.conj().transpose(0, 2, 1)
        for i in range(3):
            t[:, i, b] = (c * np.einsum('xy,pyx->p', alpha[i], rho)).real
    return t


def tensor_from_matrices(phi, dphi, xyz, a, b, m0=None, centre=None, gauge=None, balance='RKB',
                         nucleus=None):
    """Equations (1), (2) and (4) from the matrices of the file; phi (point,
    function) and dphi (xyz, point, function), centre: atom of each
    function. nucleus: position of the nucleus whose moment is the
    perturbation (equation (4))."""
    t = np.zeros((len(xyz), 3, 3))
    london, rmb = gauge is None and nucleus is None, balance == 'RMB'
    for f in range(3):
        w = [np.einsum('kl,pl,mpk->mp', m, phi, dphi, optimize=True) for m in (a[f], *b[f])]
        if london or rmb:
            if nucleus is not None:
                # 2 r_K / r_K^3 in place of rho_k: the factor 1/2 follows
                r_k = xyz - np.reshape(nucleus, (1, 3))
                rho = np.broadcast_to((2 * r_k / (np.linalg.norm(r_k, axis=1)**3)[:, None])[:, None, :],
                                      (len(xyz), phi.shape[1], 3))
            else:
                rho = xyz[:, None, :] - (centre[None] if london else np.reshape(gauge, (1, 1, 3)))
            ebr = np.cross(np.eye(3)[f], rho)                                  # (p, k, 3)
            if london:
                phase = np.cross(centre[None], xyz[:, None, :])[:, :, f]       # (R x r)_f
            for q, m in enumerate(m0):
                y = phi @ m.T                                                  # y_k = M_kl phi_l
                v = np.zeros((3, len(xyz)))
                if london:
                    v += np.einsum('pk,mpk->mp', (phi * phase) @ m.T - y * phase, dphi)
                if rmb:
                    v += np.einsum('pk,pk,pkm->mp', y, phi, ebr)
                w[q] = w[q] + (0.5 if q == 0 else -0.5) * v
        t[:, :, f] = w[0].T + np.einsum('amn,nmp->pa', EPS, np.array(w[1:]))
    return t


def reference_points(mol):
    """A few points near the atoms but off every symmetry element of the
    common molecular shapes, in bohr."""
    shifts = np.array([[0.31, 0.17, -0.23], [-0.42, 0.29, 0.37], [0.13, -0.51, 0.44]])
    pts = [r + s for r in mol.atom_coords() for s in shifts]
    centre = mol.atom_coords().mean(axis=0)
    pts.append(centre + [0.77, -0.61, 0.53])
    return np.array(pts)


def format_version(gauge, balance):
    """1 for RKB with a common gauge origin, 2 for the field-dependent
    basis sets (London orbitals, RMB or both)."""
    if balance not in ('RMB', 'RKB'):
        raise ValueError('xdens4c: balance must be RMB or RKB')
    return 1 if balance == 'RKB' and gauge is not None else 2


def write_xdens4c(path, a, b, m0=None, gauge=None, balance='RKB'):
    """Version 1 (RKB, common origin) has no m0. Version 2 has two more
    header lines and N, S^x, S^y, S^z in m0. Then the 12 matrices, field x,
    y, z; per field A, B^x, B^y, B^z. Column by column, one number per line,
    a blank line after each matrix. The version follows from gauge and
    balance, and m0 must be there exactly when it is needed."""
    version = format_version(gauge, balance)
    if (m0 is None) != (version == 1):
        raise ValueError('xdens4c: %s, %s is format version %d, which %s N and S'
                         % (balance, 'London' if gauge is None else 'common origin', version,
                            'has no' if version == 1 else 'needs'))
    a, b = np.asarray(a, float), np.asarray(b, float)
    n = a.shape[1]
    if a.shape != (3, n, n) or b.shape != (3, 3, n, n) or (m0 is not None and np.shape(m0) != (4, n, n)):
        raise ValueError('xdens4c: unexpected matrix shapes')
    if gauge is not None and (np.shape(gauge) != (3,) or not np.all(np.isfinite(gauge))):
        raise ValueError('xdens4c: the gauge origin must be three finite numbers')
    mats = [m for fld in range(3) for m in (a[fld], *b[fld])]
    if not all(np.all(np.isfinite(m)) for m in mats + ([] if m0 is None else list(m0))):
        raise ValueError('xdens4c: a matrix has non-finite elements')
    with open(path, 'w') as f:
        f.write('%s %d\n%d\n' % (FORMAT, version, n))
        if m0 is not None:
            f.write('%d %d\n' % (gauge is None, balance == 'RMB'))
            f.write('%.15g %.15g %.15g\n' % tuple((0, 0, 0) if gauge is None else gauge))
            mats = list(m0) + mats
        for m in mats:
            np.savetxt(f, m.T.reshape(-1), fmt='%22.14E')
            f.write('\n')


def nuclear_coupling_object(mf, spin_density='betasigma'):
    """pyscf.prop.ssc.dhf.SSC, or ssc.dks.SSC for a Kohn-Sham reference
    (LDA and GGA functionals with global or range-separated exact exchange;
    no meta-GGAs)."""
    if is_dks(mf):
        try:
            from pyscf.prop.ssc import dks as ssc_dks
        except ImportError:
            raise NotImplementedError('xdens4c: a Kohn-Sham reference with --nuclei needs '
                                      'pyscf.prop.ssc.dks (mariavd/pyscf-properties)')
        obj = ssc_dks.SSC(mf)
        obj.spin_density = spin_density
    else:
        from pyscf.prop.ssc import dhf as ssc_dhf
        obj = ssc_dhf.SSC(mf)
    obj.verbose = mf.verbose
    obj.cphf = True
    return obj


def solve_nuclear_response(mf, atoms, balance='RMB', tol=1e-10, spin_density='betasigma'):
    """dD/dm_x,y,z for the magnetic moments of the nuclei atoms (0-based,
    sorted) in the four-component AO basis, shape (nucleus, 3, n4c, n4c),
    the vir-occ amplitudes and the quality checks. The perturbation is
    c alpha.(m x r_K)/r_K^3 without the factor alpha^2 of the vector
    potential, as in pyscf.prop.ssc.dhf.

    RMB is the approximation of that module: the response is solved in the
    kinetically balanced basis and the projection of the magnetically
    balanced small-component functions on it is taken out afterwards."""
    from pyscf.prop.ssc import dhf as ssc
    mol = mf.mol
    c = mf.mo_coeff
    occ = mf.mo_occ > 0
    co, cv = c[:, occ], c[:, ~occ]
    obj = nuclear_coupling_object(mf, spin_density)
    obj.conv_tol = tol
    obj.max_cycle_cphf = 200
    obj.nuc_pair = [(k, k) for k in atoms]      # the second index is the perturbing nucleus
    obj.mb = 'RKB'
    h1 = np.asarray(ssc.make_h1(mol, c, mf.mo_occ, atoms))
    mo1 = np.asarray(obj.solve_mo1(h1=h1)[0]).reshape(h1.shape)

    # unpreconditioned residual of (e_a - e_i) x + v[x] = -h1, all virtuals
    # including the negative-energy ones, relative to the right-hand side.
    # The induced potential is that of the method: Coulomb and exchange for
    # Hartree-Fock, kernel and scaled exchange for Kohn-Sham.
    gen_vind = getattr(obj, 'gen_vind', None)
    if gen_vind is None:          # pyscf-properties before ssc.dks: Hartree-Fock only
        v1 = ssc.gen_vind(mf, c, mf.mo_occ)(mo1).reshape(h1.shape)
    else:
        v1 = gen_vind(mf, c, mf.mo_occ)(mo1).reshape(h1.shape)
    gaps = mf.mo_energy[~occ, None] - mf.mo_energy[occ]
    res = h1 + v1 + gaps * mo1
    rel = []
    for x, y in zip(res, h1):
        norm = float(np.linalg.norm(y))
        rel.append(float(np.linalg.norm(x)) / (norm if norm > ZERO_RHS else 1.0))
    if not all(x <= MAX_RESIDUAL for x in rel):
        raise RuntimeError('xdens4c: response equations not converged '
                           '(relative residuals %s)' % ' '.join('%.1e' % x for x in rel))
    if balance == 'RMB':
        # the module's own correction, alone: no right-hand side, no solver
        obj.mb = 'RMB'
        mo1 = mo1 + np.asarray(obj.solve_mo1(h1=np.zeros_like(h1), with_cphf=False)[0]).reshape(h1.shape)
    tmp = (cv @ mo1) @ co.conj().T
    dm1 = (tmp + tmp.conj().transpose(0, 2, 1)).reshape(len(atoms), 3, *tmp.shape[1:])
    if not np.all(np.isfinite(dm1)):
        raise RuntimeError('xdens4c: the first-order density is not finite')
    s = mf.get_ovlp()
    dm0 = mf.make_rdm1()
    flat = dm1.reshape(-1, *dm1.shape[2:])
    checks = {
        'response_relative_residual': rel,
        'trace_S_dD': float(max(abs(np.trace(s @ d)) for d in flat)),
        'idempotency_error': float(max(abs(d @ s @ dm0 + dm0 @ s @ d - d).max() for d in flat)),
        'hermiticity_error': float(abs(flat - flat.conj().transpose(0, 2, 1)).max()),
    }
    return dm1, mo1, checks


def coupling_tensors(mf, atoms, mo1, balance='RMB', spin_density='betasigma'):
    """The reduced coupling tensors of pyscf.prop.ssc.dhf in au for the
    response mo1 of solve_nuclear_response: {(L, K): 3 x 3} for the
    perturbing nuclei K in atoms and all other atoms L, 0-based. Row:
    component at L, column: component of the moment of K."""
    from pyscf.prop.ssc import dhf as ssc
    mol = mf.mol
    pairs = [(l, k) for k in atoms for l in range(mol.natm) if l != k]
    obj = nuclear_coupling_object(mf, spin_density)
    obj.mb = balance
    obj.nuc_pair = pairs
    e11 = ssc.make_para(obj, mol, mo1, mf.mo_coeff, mf.mo_occ, pairs)
    if balance == 'RMB':
        e11 = e11 + ssc.make_dia(obj, mol, mf.make_rdm1(), pairs, mb='RMB')
    return dict(zip(pairs, e11))


def write_xdens4c_nuclear(path, nuclei, a, b, m0=None, balance='RMB'):
    """Version 4: the response to the magnetic moments of the nuclei
    (atom numbers from 1). Header: format and version, the number of basis
    functions, mu (1 for RMB), the number of nuclei, their atom numbers.
    Then N, S^x, S^y, S^z if mu = 1, and for each nucleus the 12 matrices,
    moment along x, y, z; per direction A, B^x, B^y, B^z."""
    if balance not in ('RMB', 'RKB'):
        raise ValueError('xdens4c: balance must be RMB or RKB')
    a, b = np.asarray(a, float), np.asarray(b, float)
    n, nnuc = a.shape[-1], len(nuclei)
    if nnuc < 1 or len(set(nuclei)) != nnuc or min(nuclei) < 1:
        raise ValueError('xdens4c: the nuclei must be different atom numbers from 1')
    if a.shape != (nnuc, 3, n, n) or b.shape != (nnuc, 3, 3, n, n) or \
            (m0 is not None and np.shape(m0) != (4, n, n)):
        raise ValueError('xdens4c: unexpected matrix shapes')
    if (m0 is None) != (balance == 'RKB'):
        raise ValueError('xdens4c: N and S are needed for RMB and only for RMB')
    mats = [m for k in range(nnuc) for d in range(3) for m in (a[k, d], *b[k, d])]
    if m0 is not None:
        mats = list(m0) + mats
    if not all(np.all(np.isfinite(m)) for m in mats):
        raise ValueError('xdens4c: a matrix has non-finite elements')
    with open(path, 'w') as f:
        f.write('%s 4\n%d\n%d\n%d\n%s\n' % (FORMAT, n, balance == 'RMB', nnuc,
                                            ' '.join('%d' % k for k in nuclei)))
        for m in mats:
            np.savetxt(f, m.T.reshape(-1), fmt='%22.14E')
            f.write('\n')


def export_nuclear(mf, outdir, nuclei, balance='RMB', spin_density='betasigma'):
    """Write MOL, XDENS4C_NUC and xdens4c_nuc.json into outdir: the
    four-component response to the magnetic moments of the nuclei (atom
    numbers from 1), format version 4. GIMIC integrates the magnetic field
    of the induced current at the other nuclei, which is the whole indirect
    spin-spin coupling. Hartree-Fock, or Kohn-Sham with LDA and GGA
    functionals and global or range-separated exact exchange (spin_density:
    definition used in the kernel). Returns the dict written to
    xdens4c_nuc.json, which holds the analytic coupling tensors of
    pyscf.prop.ssc.dhf or ssc.dks for comparison."""
    from pyscf import lib
    from pyscf.data import nist
    import pyscf
    mol = mf.mol
    if not isinstance(balance, str) or balance.upper() not in ('RMB', 'RKB'):
        raise ValueError("xdens4c: balance must be 'RMB' or 'RKB'")
    balance = balance.upper()
    nuclei = sorted(int(k) for k in nuclei)
    if not nuclei or len(set(nuclei)) != len(nuclei) or nuclei[0] < 1 or nuclei[-1] > mol.natm:
        raise ValueError('xdens4c: nuclei are different atom numbers between 1 and %d' % mol.natm)
    grad = check_reference(mf)
    dks = is_dks(mf)
    if is_meta_gga(mf):
        raise NotImplementedError('xdens4c: the response to nuclear moments is not '
                                  'implemented for meta-GGA functionals')
    outdir = Path(outdir)
    for name in ('MOL', 'XDENS4C', 'XDENS4C_NUC', 'xdens4c.json', 'xdens4c_nuc.json', 'XDENS',
                 'XDENS_NUC'):
        if (outdir / name).exists():
            raise FileExistsError('xdens4c: %s exists in %s; use a new directory'
                                  % (name, outdir))
    atoms = [k - 1 for k in nuclei]
    dm0 = mf.make_rdm1()
    dm1, mo1, checks = solve_nuclear_response(mf, atoms, balance, spin_density=spin_density)
    checks['time_reversal_defect'] = time_reversal_defect(mf)

    molc, blocks, to_gimic = p2g._to_gimic(mf)
    ab = [scalar_spin_matrices(mol, d) for d in dm1]
    a = np.array([[to_gimic(x) for x in y[0]] for y in ab])
    b = np.array([[[to_gimic(x) for x in z] for z in y[1]] for y in ab])
    m0 = None
    if balance == 'RMB':
        m0, checks['time_reversal_error'] = unperturbed_matrices(mol, dm0)
        m0 = np.array([to_gimic(x) for x in m0])

    # check of the whole conversion: equation (4) in GIMIC's basis against
    # the four-component trace
    xyz = reference_points(mol)
    order, scale = p2g._gimic_order_and_scale(molc, blocks)
    phi = (molc.eval_gto('GTOval_cart_deriv1', xyz) * scale)[:, :, order]
    t_ref, err = [], 0.0
    for i, k in enumerate(atoms):
        pos = mol.atom_coord(k)
        t_ref.append(tensor_from_spinors(mol, dm1[i], xyz, dm0, balance=balance, nucleus=pos))
        t = tensor_from_matrices(phi[0], phi[1:], xyz, a[i], b[i], m0, balance=balance, nucleus=pos)
        if not np.all(np.isfinite(t_ref[-1])):
            raise RuntimeError('xdens4c: the four-component current is not finite')
        err = max(err, float(abs(t - t_ref[-1]).max()) / max(1.0, float(abs(t_ref[-1]).max())))
    # in memory, before anything is written; written so that a NaN fails
    if not err <= MAX_FORMAT_ERROR:
        raise RuntimeError('xdens4c: the matrices do not reproduce the '
                           'four-component current (%.1e)' % err)
    checks['format_vs_spinors_max_error'] = err

    au2si = 1.26726063e9        # au in 10^19 T^2 J^-1, as in GIMIC
    couplings = [{'at': l + 1, 'moment_of': k + 1, 'K_au': e.tolist(),
                  'K_1e19_T2_per_J': (e * au2si).tolist(),
                  'K_iso_1e19_T2_per_J': float(np.trace(e) / 3 * au2si)}
                 for (l, k), e in coupling_tensors(mf, atoms, mo1, balance, spin_density).items()]
    nremoved = 2 * mol.nao_2c() - mf.mo_coeff.shape[1]
    info = {
        'format': FORMAT,
        'version': 4,
        'experimental': True,
        'perturbation': 'nuclear magnetic moments',
        'nuclei': nuclei,
        'hamiltonian': 'Dirac-Coulomb',
        'ssss': 'full',
        'method': 'DKS' if dks else 'DHF',
        'balance': balance,
        'balance_note': 'RMB as approximated in pyscf.prop.ssc.dhf: the couplings are not '
                        'exactly symmetric in the two nuclei' if balance == 'RMB' else None,
        'response': 'coupled',
        'c_au': float(lib.param.LIGHT_SPEED),
        'alpha': float(nist.ALPHA),
        'nuclear_model': 'gaussian' if mol.nucmod else 'point',
        'charge': int(mol.charge),
        'nelectron': int(mol.nelectron),
        'nbas_cart': int(a.shape[-1]),
        'basis': mol.basis if isinstance(mol.basis, str) else 'custom',
        'geometry_bohr': [[mol.atom_symbol(i)] + [float(x) for x in mol.atom_coord(i)]
                          for i in range(mol.natm)],
        'programs': {'pyscf': pyscf.__version__, 'pyscf-properties': properties_revision()},
        'checks': dict({
            'scf_energy': float(mf.e_tot),
            'scf_conv_tol': float(mf.conv_tol),
            'scf_conv_tol_grad': float(grad),
            'functions_removed': int(nremoved),
            'smallest_overlap_eigenvalue': float(np.linalg.eigvalsh(mf.get_ovlp()).min()),
        }, **checks),
        'couplings': {
            'tensor': 'reduced coupling tensor of pyscf.prop.ssc (dhf or dks), row: component at the '
                      'nucleus "at", column: component of the moment',
            'pairs': couplings,
        },
        'reference': {
            'points_bohr': xyz.tolist(),
            'tensor': 'T[nucleus][point][current][moment], GIMIC convention, per unit of '
                      'moment / alpha^2, au',
            'T': [t.tolist() for t in t_ref],
        },
    }
    if dks:
        info['xc'] = str(mf.xc)
        info['spin_density'] = spin_density
        info['xc_grid'] = {'level': mf.grids.level, 'points': int(mf.grids.weights.size),
                           'prune': getattr(mf.grids.prune, '__name__', None)}
        info['checks']['xc_grid_electrons'] = float(np.dot(
            mf._numint.get_rho(mol, dm0, mf.grids).real, mf.grids.weights))
    outdir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=outdir) as tmp:
        tmp = Path(tmp)
        p2g.write_mol(molc, blocks, tmp / 'MOL')
        write_xdens4c_nuclear(tmp / 'XDENS4C_NUC', nuclei, a, b, m0, balance)
        info['files'] = {'MOL': {'sha256': sha256(tmp / 'MOL')},
                         'XDENS4C_NUC': {'sha256': sha256(tmp / 'XDENS4C_NUC')}}
        text = json.dumps(info, indent=1, allow_nan=False) + '\n'
        (tmp / 'xdens4c_nuc.json').write_text(text)
        for name in ('MOL', 'XDENS4C_NUC', 'xdens4c_nuc.json'):
            os.replace(tmp / name, outdir / name)
    return info


def properties_revision():
    """What identifies the pyscf-properties code that solved the response
    equations: the Git commit of its checkout, else a digest of nmr/dhf.py."""
    import pyscf.prop.nmr.dhf as mod
    path = Path(mod.__file__).resolve()
    try:
        rev = subprocess.run(['git', '-C', str(path.parent), 'rev-parse', 'HEAD'], stdout=subprocess.PIPE,
                             stderr=subprocess.DEVNULL, universal_newlines=True, timeout=30)
        dirty = subprocess.run(['git', '-C', str(path.parent), 'status', '--porcelain', '--', str(path)],
                               stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, universal_newlines=True,
                               timeout=30)
        if rev.returncode == 0 and rev.stdout.strip():
            return rev.stdout.strip() + (' (nmr/dhf.py modified)' if dirty.stdout.strip() else '')
    except (OSError, subprocess.SubprocessError):
        pass
    return 'nmr/dhf.py sha256 ' + hashlib.sha256(path.read_bytes()).hexdigest()


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def export(mf, outdir='.', gauge=None, balance='RMB', programs=None, spin_density='betasigma',
           tau_gauge='dobson'):
    """Write MOL, XDENS4C and xdens4c.json into outdir. gauge: common gauge
    origin in bohr, None for London orbitals. Returns the dict written to
    xdens4c.json.

    Until 22 December 2026 the default was RKB with the gauge origin at
    (0, 0, 0), and programs was the fourth argument: for that model, call
    export(mf, outdir, gauge=(0, 0, 0), balance='RKB')."""
    from pyscf import lib
    import pyscf
    mol = mf.mol
    if not isinstance(balance, str):
        raise TypeError("xdens4c: balance must be 'RMB' or 'RKB'; pass programs by keyword")
    balance = balance.upper()
    version = format_version(gauge, balance)
    if gauge is not None:
        gauge = [float(x) for x in gauge]
        if len(gauge) != 3 or not np.all(np.isfinite(gauge)):
            raise ValueError('xdens4c: the gauge origin must be three finite numbers')
    grad = check_reference(mf)
    dks = is_dks(mf)
    outdir = Path(outdir)
    for name in ('MOL', 'XDENS4C', 'xdens4c.json', 'XDENS', 'XDENS_NUC'):
        if (outdir / name).exists():
            raise FileExistsError('xdens4c: %s exists in %s; use a new directory'
                                  % (name, outdir))
    dm0 = mf.make_rdm1()
    dm1, checks = solve_response(mf, gauge, balance, spin_density=spin_density,
                                 tau_gauge=tau_gauge)
    checks['time_reversal_defect'] = time_reversal_defect(mf)
    a_sph, b_sph = scalar_spin_matrices(mol, dm1)

    molc, blocks, to_gimic = p2g._to_gimic(mf)
    a = np.array([to_gimic(x) for x in a_sph])
    b = np.array([[to_gimic(x) for x in y] for y in b_sph])
    m0 = None
    if version == 2:
        m0, checks['time_reversal_error'] = unperturbed_matrices(mol, dm0)
        m0 = np.array([to_gimic(x) for x in m0])

    # check of the whole conversion: equation (1) or (2) in GIMIC's basis
    # against the four-component trace
    xyz = reference_points(mol)
    t_ref = tensor_from_spinors(mol, dm1, xyz, dm0, gauge, balance)
    order, scale = p2g._gimic_order_and_scale(molc, blocks)
    phi = (molc.eval_gto('GTOval_cart_deriv1', xyz) * scale)[:, :, order]
    centre = np.zeros((molc.nao_cart(), 3))
    for ia, (_, _, p0, p1) in enumerate(molc.aoslice_by_atom()):
        centre[p0:p1] = mol.atom_coord(ia)
    t = tensor_from_matrices(phi[0], phi[1:], xyz, a, b, m0, centre[order], gauge, balance)
    err = float(abs(t - t_ref).max())
    # in memory, before anything is written; written so that a NaN fails
    if not (np.all(np.isfinite(t_ref)) and err <= MAX_FORMAT_ERROR * max(1.0, float(abs(t_ref).max()))):
        raise RuntimeError('xdens4c: the matrices do not reproduce the '
                           'four-component current (%.1e)' % err)
    checks['format_vs_spinors_max_error'] = err

    nremoved = 2 * mol.nao_2c() - mf.mo_coeff.shape[1]
    s4c = mf.get_ovlp()
    info = {
        'format': FORMAT,
        'version': version,
        'experimental': True,
        'hamiltonian': 'Dirac-Coulomb',
        'ssss': 'full',
        'method': 'DKS' if dks else 'DHF',
        'balance': balance,
        'gauge': 'London' if gauge is None else 'common origin',
        'gauge_origin_bohr': None if gauge is None else [float(x) for x in gauge],
        'response': 'coupled',
        'c_au': float(lib.param.LIGHT_SPEED),
        'nuclear_model': 'gaussian' if mol.nucmod else 'point',
        'charge': int(mol.charge),
        'nelectron': int(mol.nelectron),
        'nbas_cart': int(a.shape[1]),
        'basis': mol.basis if isinstance(mol.basis, str) else 'custom',
        'geometry_bohr': [[mol.atom_symbol(i)] + [float(x) for x in mol.atom_coord(i)]
                          for i in range(mol.natm)],
        'programs': dict({'pyscf': pyscf.__version__, 'pyscf-properties': properties_revision()},
                         **(programs or {})),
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
    if dks:
        # after 'method' for readers; none of this enters GIMIC
        info['xc'] = str(mf.xc)
        info['spin_density'] = spin_density
        if is_meta_gga(mf):
            info['tau_gauge'] = tau_gauge
        info['xc_grid'] = {'level': mf.grids.level, 'points': int(mf.grids.weights.size),
                           'prune': getattr(mf.grids.prune, '__name__', None)}
        # the density integrated on the grid; the number of electrons if
        # the grid is adequate
        info['checks']['xc_grid_electrons'] = float(np.dot(
            mf._numint.get_rho(mol, dm0, mf.grids).real, mf.grids.weights))
    # nothing is left in outdir unless all three files are complete; a
    # non-finite number anywhere in the JSON data is an error
    outdir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=outdir) as tmp:
        tmp = Path(tmp)
        p2g.write_mol(molc, blocks, tmp / 'MOL')
        write_xdens4c(tmp / 'XDENS4C', a, b, m0, gauge, balance)
        # gimic-prepare compares these with the files it finds
        info['files'] = {'MOL': {'sha256': sha256(tmp / 'MOL')},
                         'XDENS4C': {'sha256': sha256(tmp / 'XDENS4C')}}
        text = json.dumps(info, indent=1, allow_nan=False) + '\n'
        (tmp / 'xdens4c.json').write_text(text)
        for name in ('MOL', 'XDENS4C', 'xdens4c.json'):
            os.replace(tmp / name, outdir / name)
    return info


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('xyz', help='geometry in angstrom')
    ap.add_argument('outdir')
    ap.add_argument('--basis', required=True)
    ap.add_argument('--charge', type=int, default=0)
    ap.add_argument('--balance', type=str.upper, choices=('RMB', 'RKB'), default='RMB',
                    help='restricted magnetic (default) or kinetic balance')
    ap.add_argument('--gauge', type=float, nargs=3, default=None, metavar=('X', 'Y', 'Z'),
                    help='common gauge origin in bohr (default: London orbitals)')
    ap.add_argument('--xc', default=None,
                    help='exchange-correlation functional: Dirac-Kohn-Sham instead of '
                         'Hartree-Fock (LDA, GGA or meta-GGA, also with global or '
                         'range-separated exact exchange)')
    ap.add_argument('--grid', type=int, default=5, help='PySCF grid level for --xc (default 5)')
    ap.add_argument('--tau-gauge', choices=('dobson', 'ms'), default='dobson',
                    help='kinetic energy density of a meta-GGA in the field: '
                         'tau(pi) - |j|^2/2n (default) or tau(pi)')
    ap.add_argument('--spin-density', choices=('betasigma', 'sigma'), default='betasigma',
                    help='spin density in the kernel for --xc (default betasigma)')
    ap.add_argument('--nuclei', type=int, nargs='+', default=None, metavar='K',
                    help='the response to the magnetic moments of these nuclei (atom numbers '
                         'from 1) instead of to a field: XDENS4C_NUC for the spin-spin '
                         'couplings (Hartree-Fock, or --xc with an LDA, GGA or hybrid)')
    args = ap.parse_args()
    if args.nuclei and args.gauge is not None:
        ap.error('--nuclei does not go with --gauge')
    from pyscf import gto, scf
    mol = gto.M(atom=args.xyz, basis=args.basis, charge=args.charge, unit='Angstrom')
    if args.xc is None:
        mf = scf.dhf.DHF(mol)
    else:
        from pyscf import dft
        mf = dft.dks.DKS(mol)
        mf.xc = args.xc
        mf.grids.level = args.grid
    mf.conv_tol, mf.conv_tol_grad = 1e-12, 1e-7
    mf.kernel()
    if args.nuclei:
        info = export_nuclear(mf, args.outdir, args.nuclei, args.balance,
                              spin_density=args.spin_density)
        print('EXPERIMENTAL four-component export of the response to the magnetic moments of '
              'the nuclei %s (%s%s, %s, format version 4).'
              % (' '.join('%d' % k for k in info['nuclei']), info['method'],
                 ' ' + info['xc'] if 'xc' in info else '', info['balance']))
        print('E = %.10f Eh, response residual %.1e, format check %.1e'
              % (info['checks']['scf_energy'], max(info['checks']['response_relative_residual']),
                 info['checks']['format_vs_spinors_max_error']))
        print('isotropic reduced couplings of pyscf.prop.ssc (10^19 T^2/J):')
        for x in info['couplings']['pairs']:
            print('  at %d, moment of %d: %14.6f' % (x['at'], x['moment_of'], x['K_iso_1e19_T2_per_J']))
        return
    info = export(mf, args.outdir, args.gauge, args.balance, spin_density=args.spin_density,
                  tau_gauge=args.tau_gauge)
    print('EXPERIMENTAL four-component export (%s%s, %s, %s, format version %d).'
          % (info['method'], ' ' + info['xc'] if 'xc' in info else '',
             info['balance'], info['gauge'], info['version']))
    print('E = %.10f Eh, response residual %.1e, format check %.1e au'
          % (info['checks']['scf_energy'],
             max(info['checks']['response_relative_residual']),
             info['checks']['format_vs_spinors_max_error']))


if __name__ == '__main__':
    main()
