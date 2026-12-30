#!/usr/bin/env python3
"""
xdensff: write GIMIC input for the current density in a finite magnetic
field (experimental).

Writes MOL, XDENS_FF and xdensff.json as specified in
doc/finite-field-density-format.md. GIMIC reads the files with the keyword
xdensff="XDENS_FF". The density is that of a self-consistent calculation in
the field B itself, not a derivative with respect to it: the current holds
all orders in B.

The calculation is done in PySCF with LONDON ORBITALS,
chi exp(-i/2 [B x (R - G)].r), so that the current does not depend on the
gauge origin. This needs the pyscf.london module of
https://github.com/mariavd/pyscf (density fitted Coulomb and exchange);
released PySCF has no integrals over London orbitals at finite field, and
the script stops without the module. With --spin on the calculation is
unrestricted (Hartree-Fock or Kohn-Sham) with the spin quantised along the
field and the multiplicity of --multiplicity, majority spin against the
field; it is written as spinors.

--common-origin   a common gauge origin instead (--gauge, default 0 0 0), with
            released PySCF. The field enters the one-electron Hamiltonian as

                1/2 B.L_G + 1/8 [B x (r - G)]^2        (--spin off)
                ... + 1/2 B.sigma                      (--spin on)

            The current depends on G and is not divergence free in a finite
            basis set: integrated current strengths can be completely wrong.
            GIMIC stops for such a file unless its input has
            Advanced.allow_common_origin=on. For tests of the code. The
            --spin lines below describe this case.

Other states of pyscf.london (generalised calculations with a free spin
direction, occupations chosen with occupy_blocks or follow_orbitals) are
exported from Python: for a converged calculation mf of that module,

    export_london(mf, outdir)

and for orbitals of any other program in London or common-origin form,
export_orbitals. The files hold the state that was given: which state it is
(its occupations, and whether it is the same state as at another field or
at the opposite field) is for the caller to say and to check.

--spin off  complex restricted Hartree-Fock or Kohn-Sham (LDA, GGA and their
            hybrids; these functionals do not depend on the current). Closed
            shells. Only P^0 is written.
--spin on   complex generalised Hartree-Fock with the spin Zeeman term.
            Closed and open shells (--multiplicity); the spin is free to
            turn. P^0, P^x, P^y, P^z are written and GIMIC adds the spin
            current, half the curl of the spin density.

Command line:
    xdensff.py molecule.xyz outdir --basis aug-cc-pvtz --field 0 0 0.01
               [--tesla] [--gauge X Y Z] [--xc PBE] [--grid LEVEL]
               [--spin on] [--charge Q] [--multiplicity M] [--common-origin]

The field is in atomic units (1 au = 235051.757 T) unless --tesla is given.

From Python:
    mf = xdensff.field_scf(mol, field=(0, 0, 0.01), gauge=(0, 0, 0))
    xdensff.export(mf, 'outdir')
    mf = xdensff.london_scf(mol, field=(0, 0, 0.01))      # London orbitals
    xdensff.export_london(mf, 'outdir')
"""
import argparse
import importlib.util
import json
import os
import tempfile
from pathlib import Path

import numpy as np

FORMAT = 'GIMIC-XDENSFF'
VERSION = 1
AU_TESLA = 2.35051757077e5   # CODATA 2022, hbar/(e a0^2)
MAX_FORMAT_ERROR = 1e-9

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


# ---------------------------------------------------------------- SCF

def field_hamiltonian(mol, field, gauge=(0, 0, 0)):
    """1/2 B.L_G + 1/8 [B x (r - G)]^2 in the AO basis (Hermitian, complex)."""
    b = np.asarray(field, dtype=float)
    with mol.with_common_orig(gauge):
        ang = -1j * mol.intor('int1e_cg_irxp', comp=3)          # L_G = r_G x p
        rr = mol.intor('int1e_rr', comp=9).reshape(3, 3, mol.nao, mol.nao)
    para = 0.5 * np.einsum('b,bmn->mn', b, ang)
    dia = 0.125 * (b @ b * (rr[0, 0] + rr[1, 1] + rr[2, 2]) - np.einsum('a,abmn,b->mn', b, rr, b))
    return para + dia


def field_scf(mol, field, gauge=(0, 0, 0), spin=False, xc=None, grid=5, conv_tol=1e-13, conv_tol_grad=None,
              verbose=None):
    """Self-consistent calculation in the uniform field (atomic units) with
    the common gauge origin `gauge` (bohr), started from the field-free
    solution. Returns the converged PySCF object, with the attributes
    xdensff_field, xdensff_gauge and xdensff_spin that export() reads.

    GIMIC prints j/|B|, so an error of the density matrix is divided by the
    field strength: the default conv_tol_grad is 1e-7 |B|, at most 1e-9."""
    from pyscf import dft, scf
    field = np.asarray(field, dtype=float)
    gauge = np.asarray(gauge, dtype=float)
    if field.shape != (3,) or not np.linalg.norm(field) > 0:
        raise ValueError('xdensff: the field must be a non-zero vector')
    n = mol.nao
    hfield = field_hamiltonian(mol, field, gauge)
    if conv_tol_grad is None:
        conv_tol_grad = min(1e-9, 1e-7 * float(np.linalg.norm(field)))

    if not spin:
        if mol.spin != 0:
            raise NotImplementedError('xdensff: open shells need the spin Zeeman term (--spin on)')
        if xc is None:
            mf0, mf = scf.RHF(mol), scf.RHF(mol)
        else:
            mf0, mf = dft.RKS(mol), dft.RKS(mol)
            for m in (mf0, mf):
                m.xc = xc
                m.grids.level = grid
            if mf._numint._xc_type(xc) not in ('LDA', 'GGA', 'HF'):
                raise NotImplementedError('xdensff: %s depends on the kinetic energy density, which must '
                                          'be made gauge invariant in a field; LDA, GGA and hybrids only' % xc)
        hcore = mf.get_hcore() + hfield
    else:
        if xc is not None:
            raise NotImplementedError('xdensff: --spin on is Hartree-Fock only')
        mf0 = scf.RHF(mol) if mol.spin == 0 else scf.UHF(mol)
        mf = scf.GHF(mol)
        s = mol.intor('int1e_ovlp')
        hcore = (np.kron(np.eye(2), scf.hf.get_hcore(mol) + hfield)
                 + 0.5 * np.einsum('b,bst,mn->smtn', field, PAULI, s).reshape(2 * n, 2 * n))
    for m in (mf0, mf):
        m.conv_tol, m.conv_tol_grad = conv_tol, conv_tol_grad
        m.max_cycle = 200
        m.direct_scf_tol = 1e-15
        if verbose is not None:
            m.verbose = verbose
    mf0.kernel()
    if not mf0.converged:
        raise RuntimeError('xdensff: the field-free SCF did not converge')
    dm0 = mf0.make_rdm1()
    if spin:
        if mol.spin == 0:
            dm0 = np.kron(np.eye(2), 0.5 * dm0)
        else:
            # the majority spin against the field: lowest for +1/2 B.sigma
            axis = -field / np.linalg.norm(field)
            dm0 = (np.kron(np.eye(2), 0.5 * (dm0[0] + dm0[1]))
                   + np.kron(np.einsum('b,bst->st', axis, PAULI), 0.5 * (dm0[0] - dm0[1])))
    mf.get_hcore = lambda *args, **kwargs: hcore
    mf.kernel(dm0=dm0.astype(complex))
    if not mf.converged:
        raise RuntimeError('xdensff: the SCF in the field did not converge')
    mf.xdensff_field, mf.xdensff_gauge, mf.xdensff_spin = field, gauge, bool(spin)
    mf.xdensff_e0 = float(mf0.e_tot)
    return mf


# ------------------------------------------------ current at points

def _phases(mol, xyz, field, gauge, london):
    """AO values and gradients at the points; with London orbitals each
    function times exp(-i/2 [B x (R - G)].r)"""
    ao = mol.eval_gto('GTOval_cart_deriv1' if mol.cart else 'GTOval_sph_deriv1', xyz)
    phi, dphi = ao[0].astype(complex), ao[1:].astype(complex)
    if london:
        centre = np.zeros((mol.nao, 3))
        for ia, (_, _, p0, p1) in enumerate(mol.aoslice_by_atom()):
            centre[p0:p1] = mol.atom_coord(ia)
        q = 0.5 * np.cross(field, centre - gauge)
        phase = np.exp(-1j * xyz @ q.T)
        dphi = (dphi - 1j * q.T[:, None] * phi) * phase
        phi = phi * phase
    return phi, dphi


def current_from_orbitals(mol, c, xyz, field, gauge=(0, 0, 0), london=False, occ=None):
    """The particle current (au) at the points xyz (bohr) from the occupied
    orbitals themselves, without a density matrix:

        j = sum_i n_i Im psi_i+ grad psi_i + n A + 1/2 curl s,   A = 1/2 B x (r - G).

    c: coefficients (n_ao, n_orb) of spatial orbitals (occ: occupation
    numbers, default 2), or (2 n_ao, n_orb) of spinors in the basis (alpha,
    beta) x AO (default 1). Returns (total, orbital part, spin part, n, s)."""
    field, gauge = np.asarray(field, dtype=float), np.asarray(gauge, dtype=float)
    phi, dphi = _phases(mol, xyz, field, gauge, london)
    n = mol.nao
    spinor = c.shape[0] == 2 * n
    if occ is None:
        occ = np.full(c.shape[1], 1.0 if spinor else 2.0)
    comps = [c[:n], c[n:]] if spinor else [c]
    psi = np.array([phi @ x for x in comps])                         # (spin, point, orbital)
    dpsi = np.array([[d @ x for x in comps] for d in dphi])          # (xyz, spin, point, orbital)
    dens = np.einsum('spi,spi,i->p', psi.conj(), psi, occ).real
    a = 0.5 * np.cross(field, xyz - gauge)
    orb = np.einsum('spi,xspi,i->px', psi.conj(), dpsi, occ).imag + dens[:, None] * a
    sdens = np.zeros((len(xyz), 3))
    spin = np.zeros((len(xyz), 3))
    if spinor:
        sdens = np.einsum('spi,kst,tpi,i->pk', psi.conj(), PAULI, psi, occ).real
        # d_m s_k = 2 Re sum_i (d_m psi_i)+ sigma_k psi_i
        ds = 2 * np.einsum('mspi,kst,tpi,i->pmk', dpsi.conj(), PAULI, psi, occ).real
        spin = 0.5 * np.einsum('amk,pmk->pa', EPS, ds)
    return orb + spin, orb, spin, dens, sdens


def current_from_matrices(phi, dphi, xyz, p, field, gauge, centre=None):
    """The formulas of the format document in GIMIC's real basis. phi (point,
    function), dphi (xyz, point, function); centre: the atom of each function
    for London orbitals, None for a common gauge origin."""
    field, gauge = np.asarray(field, dtype=float), np.asarray(gauge, dtype=float)
    u, du = phi.astype(complex), dphi.astype(complex)
    if centre is not None:
        q = 0.5 * np.cross(field, centre - gauge)
        phase = np.exp(-1j * xyz @ q.T)
        du = (du - 1j * q.T[:, None] * u) * phase
        u = u * phase
    j = np.zeros((len(xyz), 3))
    for k, m in enumerate(p):
        w = u.conj() @ m.T                                  # w_mu = sum_nu P_mu,nu u_nu*
        g = np.einsum('xpm,pm->px', du, w)
        if k == 0:
            dens = np.einsum('pm,pm->p', u, w).real
            j += g.imag + dens[:, None] * 0.5 * np.cross(field, xyz - gauge)
        else:
            j += 0.5 * np.einsum('am,pm->pa', EPS[:, :, k - 1], 2 * g.real)
    return j


# ------------------------------------------------------------- files

def write_xdensff(path, p, field, gauge=(0, 0, 0), london=False):
    """The header, then the real and the imaginary part of P^0 (and of P^x,
    P^y, P^z if p holds four matrices), column by column, one number per
    line."""
    p = np.asarray(p)
    n = p.shape[-1]
    if p.shape not in ((1, n, n), (4, n, n)) or not np.all(np.isfinite(p)):
        raise ValueError('xdensff: unexpected shape or non-finite elements')
    with open(path, 'w') as f:
        f.write('%s %d\n%d\n%d\n' % (FORMAT, VERSION, n, bool(london)))
        f.write('%.15g %.15g %.15g\n' % tuple(gauge))
        f.write('%.15g %.15g %.15g\n' % tuple(field))
        f.write('%d\n' % len(p))
        for m in p:
            for part in (m.real, m.imag):
                np.savetxt(f, part.T.reshape(-1), fmt='%22.14E')
                f.write('\n')


class _Basis:
    """stands in for the SCF object in pyscf2gimic._to_gimic"""
    def __init__(self, mol):
        self.mol = mol


def export_orbitals(mol, c, field, outdir='.', gauge=(0, 0, 0), london=False, occ=None, info=None, ovlp=None):
    """Files for occupied orbitals with the coefficients c in the AO basis of
    mol (PySCF order): shape (n_ao, n_orb) for doubly occupied spatial
    orbitals or (2 n_ao, n_orb) for spinors, basis (alpha, beta) x AO.
    london=True: the coefficients are those of the London orbitals
    chi exp(-i/2 [B x (R - G)].r). ovlp: the overlap matrix of the spatial
    basis functions the coefficients refer to; with London orbitals it depends
    on the field, and without it the integrated spin is not written. Returns
    the dict written to xdensff.json."""
    import pyscf
    field = np.asarray(field, dtype=float)
    gauge = np.asarray(gauge, dtype=float)
    outdir = Path(outdir)
    for name in ('MOL', 'XDENS_FF', 'xdensff.json', 'XDENS', 'XDENS4C', 'XDENS_2C', 'XDENS_NUC'):
        if (outdir / name).exists():
            raise FileExistsError('xdensff: %s exists in %s; use a new directory' % (name, outdir))
    n = mol.nao
    spinor = c.shape[0] == 2 * n
    if c.shape[0] not in (n, 2 * n):
        raise ValueError('xdensff: %d coefficients per orbital for %d basis functions' % (c.shape[0], n))
    if occ is None:
        occ = np.full(c.shape[1], 1.0 if spinor else 2.0)
    d = (c * occ) @ dagger(c)
    p_ao = pauli_parts(d) if spinor else d[None]
    p_ao = 0.5 * (p_ao + dagger(p_ao))

    molc, blocks, to_gimic = p2g._to_gimic(_Basis(mol))
    p = np.array([to_gimic(m) for m in p_ao])
    xyz = x4c.reference_points(mol)
    j_ref, j_orb, j_spin, dens, sdens = current_from_orbitals(mol, c, xyz, field, gauge, london, occ)
    order, scale = p2g._gimic_order_and_scale(molc, blocks)
    phi = (molc.eval_gto('GTOval_cart_deriv1', xyz) * scale)[:, :, order]
    centre = None
    if london:
        centre = np.zeros((molc.nao_cart(), 3))
        for ia, (_, _, p0, p1) in enumerate(molc.aoslice_by_atom()):
            centre[p0:p1] = mol.atom_coord(ia)
        centre = centre[order]
    err = float(abs(current_from_matrices(phi[0], phi[1:], xyz, p, field, gauge, centre) - j_ref).max())
    if not (np.all(np.isfinite(j_ref)) and err <= MAX_FORMAT_ERROR * max(1.0, float(abs(j_ref).max()))):
        raise RuntimeError('xdensff: the matrices do not reproduce the current of the orbitals (%.1e)' % err)

    bnorm = float(np.linalg.norm(field))
    out = {
        'format': FORMAT, 'version': VERSION, 'experimental': True,
        'gauge': 'London' if london else 'common origin',
        'gauge_origin_bohr': gauge.tolist(),
        'london_phase': 'exp(-i/2 [B x (R - G)].r)',
        'field_au': field.tolist(), 'field_tesla': (field * AU_TESLA).tolist(),
        'field_strength_au': bnorm, 'field_strength_tesla': bnorm * AU_TESLA,
        'hamiltonian': '+1/2 B.(L + sigma) + 1/8 (B x r)^2' if spinor else '+1/2 B.L + 1/8 (B x r)^2',
        'matrices': 'P^0, P^x, P^y, P^z' if spinor else 'P^0',
        'spin_axes': 'x, y, z of the coordinates in MOL',
        'charge': int(mol.charge), 'nelectron': int(mol.nelectron), 'nbas_cart': int(p.shape[-1]),
        'basis': mol.basis if isinstance(mol.basis, str) else 'custom',
        'geometry_bohr': [[mol.atom_symbol(i)] + [float(x) for x in mol.atom_coord(i)]
                          for i in range(mol.natm)],
        'programs': {'pyscf': pyscf.__version__},
        'checks': {'format_vs_orbitals_max_error': err, 'electrons': float(occ.sum())},
        'reference': {
            'points_bohr': xyz.tolist(),
            'current': 'j[point][xyz], particle current in the field, au (GIMIC prints j/|B|)',
            'j': j_ref.tolist(), 'j_orbital': j_orb.tolist(), 'j_spin': j_spin.tolist(),
            'density': dens.tolist(), 'spin_density': sdens.tolist()},
    }
    if ovlp is None and not london:
        ovlp = mol.intor('int1e_ovlp')
    if ovlp is not None:
        ovlp = np.asarray(ovlp)
        if ovlp.shape != (n, n):
            raise ValueError('xdensff: the overlap matrix must be that of the %d spatial basis functions' % n)
        out['checks']['electrons_integrated'] = float(np.einsum('mn,nm', p_ao[0], ovlp).real)
        if spinor:
            out['checks']['spin_expectation_2S'] = [float(np.einsum('mn,nm', m, ovlp).real) for m in p_ao[1:]]
    if info:
        out.update({k: v for k, v in info.items() if k != 'checks'})
        out['checks'].update(info.get('checks', {}))
    outdir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=outdir) as tmp:
        tmp = Path(tmp)
        p2g.write_mol(molc, blocks, tmp / 'MOL')
        write_xdensff(tmp / 'XDENS_FF', p, field, gauge, london)
        out['files'] = {name: {'sha256': x4c.sha256(tmp / name)} for name in ('MOL', 'XDENS_FF')}
        (tmp / 'xdensff.json').write_text(json.dumps(out, indent=1, allow_nan=False) + '\n')
        for name in ('MOL', 'XDENS_FF', 'xdensff.json'):
            os.replace(tmp / name, outdir / name)
    return out


def _gradient_norm(mf):
    """norm of the orbital gradient of the stored orbitals, from a new Fock
    matrix: what the SCF reached, not the threshold it was asked for. None
    if the object cannot give it"""
    try:
        return float(np.linalg.norm(np.asarray(mf.get_grad(mf.mo_coeff, mf.mo_occ))))
    except Exception:                          # the files do not depend on it
        return None


def export(mf, outdir='.'):
    """Files for a calculation of field_scf(). Returns the dict written to
    xdensff.json."""
    if not hasattr(mf, 'xdensff_field'):
        raise ValueError('xdensff: export() takes the result of field_scf(); use export_orbitals() for '
                         'orbitals from elsewhere')
    if not mf.converged:
        raise RuntimeError('xdensff: the SCF did not converge')
    c = mf.mo_coeff[:, mf.mo_occ > 0]
    xc = getattr(mf, 'xc', None)
    info = {'producer': 'pyscf, common gauge origin',
            'method': ('GHF' if mf.xdensff_spin else 'RHF') if xc is None else 'RKS ' + str(xc),
            'spin_zeeman': mf.xdensff_spin,
            'checks': {'scf_energy': float(mf.e_tot), 'scf_energy_zero_field': mf.xdensff_e0,
                       'scf_conv_tol_grad': float(mf.conv_tol_grad),
                       'scf_gradient_norm': _gradient_norm(mf)}}
    if xc is not None:
        info['xc_grid_level'] = mf.grids.level
    return export_orbitals(mf.mol, c, mf.xdensff_field, outdir, mf.xdensff_gauge, False, info=info)


ELECTRON_TOL = 1e-8
# largest norm of the orbital gradient (hartree) export_london() accepts. PySCF
# calls a calculation converged below sqrt(conv_tol), 3e-5 with its default
# conv_tol = 1e-9, or up to 3 times that in its last cycle; orbitals of
# another field have a gradient of the order of the change of the field
GRADIENT_TOL = 1e-4


def _field_and_origin(field, gauge):
    """Both as real vectors of three finite numbers; the field not zero."""
    out = []
    for name, v in (('field', field), ('gauge origin', gauge)):
        if np.iscomplexobj(v):
            raise ValueError('xdensff: the %s must be real' % name)
        v = np.array(v, dtype=float)
        if v.shape != (3,) or not np.all(np.isfinite(v)):
            raise ValueError('xdensff: the %s must be three finite numbers' % name)
        out.append(v)
    if not np.linalg.norm(out[0]) > 0:
        raise ValueError('xdensff: the field must be a non-zero vector')
    return out


def _london_kind(mf):
    """'R', 'U' or 'G' for the calculations of pyscf.london, by class and not
    by name: a wrapped object (smearing, solvent, ...) has other occupation
    numbers or another Hamiltonian than this function knows about."""
    from pyscf import london
    names = (('R', ('RHF', 'RKS')), ('U', ('UHF', 'UKS')), ('G', ('GHF', 'GKS')))
    for kind, group in names:
        if type(mf) in [getattr(london, x) for x in group if hasattr(london, x)]:
            return kind
    raise ValueError('xdensff: export_london() takes an RHF, RKS, UHF, UKS, GHF or GKS calculation of pyscf.london, '
                     'not %s.%s; write other orbitals with export_orbitals()'
                     % (type(mf).__module__, type(mf).__name__))


def _check_occupations(mf, kind):
    """The occupation numbers of the converged object against the number of
    electrons of the molecule, before any of them is left out."""
    n = mf.mol.nao
    shape = {'R': (n,), 'U': (2, n), 'G': (2 * n,)}[kind]
    occ, c = np.asarray(mf.mo_occ), np.asarray(mf.mo_coeff)
    if occ.shape[:-1] != shape[:-1] or c.shape != shape[:-1] + (shape[-1], occ.shape[-1]):
        raise ValueError('xdensff: orbitals of shape %s and occupations of shape %s do not belong to this method'
                         % (c.shape, occ.shape))
    full = 2 if kind == 'R' else 1
    if np.iscomplexobj(occ) or not np.all(np.isfinite(occ)) or occ.min() < 0 or occ.max() > full:
        raise ValueError('xdensff: the occupation numbers must be real, between 0 and %d' % full)
    if abs(occ.sum() - mf.mol.nelectron) > ELECTRON_TOL:
        raise ValueError('xdensff: the occupied orbitals hold %.10g electrons, the molecule has %d'
                         % (occ.sum(), mf.mol.nelectron))
    if kind == 'U':
        got = occ.sum(axis=1)
        if np.abs(got - np.asarray(mf.nelec)).max() > ELECTRON_TOL:
            raise ValueError('xdensff: %.10g and %.10g electrons in the two spin channels, the calculation was set '
                             'up for %d and %d' % (got[0], got[1], mf.nelec[0], mf.nelec[1]))


def london_scf(mol, field, gauge=(0, 0, 0), spin=False, xc=None, grid=5, conv_tol=1e-13, conv_tol_grad=None,
               verbose=None):
    """Self-consistent calculation in the uniform field (atomic units) with
    London orbitals, with the pyscf.london module of
    https://github.com/mariavd/pyscf. spin=False: closed shells, no spin
    Zeeman term. spin=True: unrestricted with the spin Zeeman term, the spin
    quantised along the field, mol.spin unpaired electrons against it. The
    lowest orbitals are occupied; set up the calculation yourself and use
    export_london() for any other state. Returns the converged object."""
    try:
        from pyscf import london
    except ImportError:
        raise ImportError('xdensff: London orbitals need the pyscf.london module of https://github.com/mariavd/pyscf; '
                          'released PySCF does not have it') from None
    field, gauge = _field_and_origin(field, gauge)
    if conv_tol_grad is None:
        conv_tol_grad = min(1e-9, 1e-7 * float(np.linalg.norm(field)))
    if not spin and mol.spin != 0:
        raise NotImplementedError('xdensff: open shells need the spin Zeeman term (--spin on)')
    if xc is None:
        mf = (london.UHF if spin else london.RHF)(mol, field, origin=gauge)
    else:
        mf = (london.UKS if spin else london.RKS)(mol, field, xc=xc, origin=gauge)
        mf.grids.level = grid
    mf.conv_tol, mf.conv_tol_grad = conv_tol, conv_tol_grad
    mf.max_cycle = 200
    if verbose is not None:
        mf.verbose = verbose
    mf.kernel()
    if not mf.converged:
        raise RuntimeError('xdensff: the SCF in the field did not converge')
    return mf


def export_london(mf, outdir='.'):
    """Files for a converged calculation of the pyscf.london module (RHF,
    RKS, UHF, UKS, GHF, GKS). Unrestricted calculations are written as
    spinors. Refused: other classes, occupation numbers that do not add up to
    the electrons of the molecule (per spin channel for UHF and UKS),
    orbitals that are not orthonormal in the overlap of the present field, and
    orbitals that are not a stationary point in the present field: the norm of
    the orbital gradient, recalculated here, must be below GRADIENT_TOL. The
    last two happen when the field, the molecule or the functional is changed
    without a new kernel(); mf.converged and mf.e_tot are then those of the
    old calculation. Versions of pyscf.london with check_solution() report
    every such change, however small, and also orbitals that were read from a
    checkpoint file: run kernel() from them first. Returns the dict written to
    xdensff.json."""
    try:
        kind = _london_kind(mf)
    except ImportError:
        raise ImportError('xdensff: export_london() needs the pyscf.london module of '
                          'https://github.com/mariavd/pyscf') from None
    if not mf.converged or mf.mo_coeff is None or mf.mo_occ is None:
        raise RuntimeError('xdensff: the SCF did not converge')
    field, gauge = _field_and_origin(mf.B, mf.origin)
    _check_occupations(mf, kind)
    if hasattr(mf, 'check_solution'):
        mf.check_solution()
    # no "except" here: orbitals whose gradient cannot be calculated are not checked
    grad = float(np.linalg.norm(np.asarray(mf.get_grad(mf.mo_coeff, mf.mo_occ))))
    if not grad < GRADIENT_TOL:
        raise RuntimeError('xdensff: the orbitals are not converged in the present field: orbital gradient %.1e, '
                           'limit %.0e. Was the field, the molecule or the functional changed after the SCF? '
                           'Run kernel() again.' % (grad, GRADIENT_TOL))
    name = type(mf).__name__
    xc = getattr(mf, 'xc', None)
    tol = getattr(mf, 'conv_tol_grad', None)
    info = {'producer': 'pyscf.london, London orbitals', 'method': name if xc is None else '%s %s' % (name, xc),
            'spin_zeeman': kind != 'R',
            'checks': {'scf_energy': float(mf.e_tot), 'scf_conv_tol': float(mf.conv_tol),
                       # None: PySCF used its default, sqrt(conv_tol)
                       'scf_conv_tol_grad': None if tol is None else float(tol),
                       'scf_gradient_norm': grad}}
    if xc is not None:
        info['xc_grid_level'] = mf.grids.level
    two = mf
    if kind == 'U':
        two = mf.to_gks() if xc is not None else mf.to_ghf()
        info['nelec_against_and_along_field'] = [float(o.sum()) for o in np.asarray(mf.mo_occ)]
    occ = np.asarray(two.mo_occ, dtype=float)
    c = np.asarray(two.mo_coeff)[:, occ > 0]
    n = mf.mol.nao
    if c.shape[0] != (n if kind == 'R' else 2 * n) or abs(occ.sum() - mf.mol.nelectron) > ELECTRON_TOL:
        raise RuntimeError('xdensff: the conversion to spinors changed the orbitals or their occupation')
    # overlap of the London orbitals in the field the object has now
    s = np.asarray(mf.get_ovlp())
    if kind == 'G':
        s = s[:n, :n]
    full = s if kind == 'R' else np.kron(np.eye(2), s)
    gram = dagger(c) @ full @ c
    err = float(abs(gram - np.eye(c.shape[1])).max())
    if not err < 1e-6:
        raise RuntimeError('xdensff: the occupied orbitals are not orthonormal in the overlap of the field '
                           '(%.1e); was the field, the gauge origin or the molecule changed after the SCF?' % err)
    info['checks']['orthonormality_in_field_max_error'] = err
    out = export_orbitals(mf.mol, c, field, outdir, gauge, True, occ=occ[occ > 0], info=info, ovlp=s)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('xyz', help='geometry in angstrom')
    ap.add_argument('outdir')
    ap.add_argument('--basis', required=True)
    ap.add_argument('--field', type=float, nargs=3, required=True, metavar=('BX', 'BY', 'BZ'),
                    help='the field in atomic units (1 au = 235051.757 T)')
    ap.add_argument('--tesla', action='store_true', help='--field is in tesla')
    ap.add_argument('--gauge', type=float, nargs=3, default=(0.0, 0.0, 0.0), metavar=('X', 'Y', 'Z'),
                    help='--common-origin: the gauge origin in bohr (default 0 0 0)')
    ap.add_argument('--spin', choices=('off', 'on'), default='off',
                    help='on: spin Zeeman term and spin current (generalised Hartree-Fock; with --london '
                         'unrestricted, the spin along the field)')
    ap.add_argument('--xc', default=None, help='Kohn-Sham functional (LDA, GGA, hybrids) instead of Hartree-Fock')
    ap.add_argument('--grid', type=int, default=5, help='PySCF grid level for --xc (default 5)')
    ap.add_argument('--common-origin', action='store_true',
                    help='a common gauge origin instead of London orbitals; the current then depends on the origin and '
                         'GIMIC runs the file only with Advanced.allow_common_origin=on (for tests of the code)')
    ap.add_argument('--london', action='store_true',
                    help='London orbitals: the default, kept for old command lines')
    ap.add_argument('--charge', type=int, default=0)
    ap.add_argument('--multiplicity', type=int, default=1)
    a = ap.parse_args()
    if a.multiplicity < 1:
        ap.error('--multiplicity must be 1 (singlet), 2, 3, ...')
    from pyscf import gto
    mol = gto.M(atom=a.xyz, basis=a.basis, charge=a.charge, spin=a.multiplicity - 1, unit='Angstrom')
    field = np.array(a.field) / (AU_TESLA if a.tesla else 1.0)
    if a.london and a.common_origin:
        ap.error('--london and --common-origin exclude each other')
    if not a.common_origin:
        try:
            from pyscf import london                    # noqa: F401
        except ImportError:
            raise SystemExit('xdensff.py: London orbitals need the pyscf.london module of https://github.com/mariavd/pyscf,\n'
                             'which this PySCF does not have. Install that PySCF. (--common-origin runs with a common gauge\n'
                             'origin instead, but its currents depend on the origin and can be completely wrong; GIMIC\n'
                             'refuses such a file unless the input allows it.)')
        info = export_london(london_scf(mol, field, a.gauge, spin=(a.spin == 'on'), xc=a.xc, grid=a.grid), a.outdir)
    else:
        info = export(field_scf(mol, field, a.gauge, spin=(a.spin == 'on'), xc=a.xc, grid=a.grid), a.outdir)
    c = info['checks']
    print('EXPERIMENTAL finite-field export (%s, %s).' % (info['method'], info['gauge']))
    print('|B| = %.6g au = %.6g T' % (info['field_strength_au'], info['field_strength_tesla']))
    zero = ' (zero field %.10f)' % c['scf_energy_zero_field'] if 'scf_energy_zero_field' in c else ''
    print('E = %.10f Eh%s, format check %.1e au' % (c['scf_energy'], zero, c['format_vs_orbitals_max_error']))


if __name__ == '__main__':
    main()
