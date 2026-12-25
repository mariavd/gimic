#!/usr/bin/env python3
"""
xdens4c_open: GIMIC input for four-component currents of open-shell
molecules (experimental).

Writes MOL, XDENS4C (format version 3) and xdens4c.json for a molecule with
unpaired electrons, from Kramers-unrestricted Dirac-Coulomb Hartree-Fock
or Kohn-Sham determinants in PySCF, as specified in
doc/four-component-density-format.md.
GIMIC reads the files with xdens4c="XDENS4C" and gives the thermal average
of the current density at Properties.temperature,

    T_ab(r; T) = T^orb_ab(r) - S(S+1)/(6kT) sum_u J_au(r) g_bu ,

or one of its two parts (xdens4c_part=orbital or curie).

Needs pyscf.prop.nmr.dhf_ku (and dks_ku for Kohn-Sham; GGA also the mcfun
library) of mariavd/pyscf-properties. Three determinants
magnetised along x, y and z give the zero-field currents J_u and the g
tensor; the orbital part comes from the linear response of each determinant
to the field direction that exerts no torque on its magnetisation. The
default is restricted magnetic balance with London orbitals.

Limits: Hartree-Fock or Kohn-Sham with LDA, GGA and global hybrids; one
unpaired electron or a state whose zero-field splitting is small compared
with kT; no orbital degeneracy.

Command line:
    xdens4c_open.py molecule.xyz outdir --basis unc-cc-pvdz [--charge 0]
               [--spin 1]           (number of unpaired electrons)
               [--balance RMB|RKB]  (default RMB)
               [--gauge X Y Z]      (common gauge origin in bohr instead of
                                     London orbitals)
               [--xc PBE0] [--grid 5] [--spin-density betasigma|sigma]
                                    (Kohn-Sham instead of Hartree-Fock)

From Python:
    import xdens4c_open
    xdens4c_open.export(mol, 'outdir')            # mol.spin = 1
    xdens4c_open.export(mol, 'outdir', xc='PBE0', grid=5)
"""
import argparse
import importlib.util
import json
import os
import tempfile
from pathlib import Path

import numpy as np

_spec = importlib.util.spec_from_file_location(
    'xdens4c', Path(__file__).resolve().parent / 'xdens4c.py')
x4c = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(x4c)
p2g = x4c.p2g

VERSION = 3
MAX_SOFT_MODE = 1e-4          # hartree; 1e-8 (HF) to 1e-6 (LDA) in NH2
MAX_FORMAT_ERROR = 1e-10


def check_soft_modes(pnmr, name):
    """Stop where the determinants cannot be turned at (almost) no cost in
    energy: the thermal average of the format assumes that."""
    soft = float(np.abs([i['soft_mode_energies'] for i in pnmr.info]).max())
    if soft > MAX_SOFT_MODE:
        raise RuntimeError('%s: the spin-rotation modes of the determinants have Hessian values '
                           'up to %.1e hartree (%.0f cm-1). The effective spin cannot be turned '
                           'freely: for S > 1/2 the zero-field splitting is too large for the '
                           'thermal average of this format; for S = 1/2 the state is not a '
                           'Kramers pair' % (name, soft, soft * 219474.63))
    return soft


def zero_field_splitting(pnmr):
    """Entry of the JSON file: estimate of the zero-field splitting from the
    energies of the three determinants (None for S = 1/2)."""
    d = pnmr.zero_field_splitting()
    if d is None:
        return None
    return {'D_diagonal_hartree': [float(x) for x in d],
            'D_diagonal_cm-1': [float(x) * 219474.63 for x in d],
            'axes': np.asarray(pnmr.reference_axes).tolist(),
            'note': 'E_u - mean(E) = S (S - 1/2) D_uu for the determinant along the axis u '
                    '(rows of axes). Only the part that the Hamiltonian has (spin-orbit; no '
                    'spin-spin part without the Breit term). The thermal average of the file '
                    'neglects it: use temperatures with kT well above it.'}


def check_molecule(mol):
    if mol.spin == 0 and mol.nelectron % 2 == 0:
        raise NotImplementedError('xdens4c_open: the molecule has no unpaired electrons; '
                                  'use xdens4c.py')
    if mol.cart:
        raise NotImplementedError('xdens4c_open: use a spherical basis (mol.cart=False)')


def zero_field_matrices(mol, dm0):
    """Im n and Re s^x, s^y, s^z of the small-large block of a zero-field
    density: the part that is odd under time reversal and carries the
    zero-field current. Also N and S^n, the even part."""
    n2c = mol.nao_2c()
    n, s = x4c.scalar_spin(mol, dm0[n2c:, :n2c])
    return (np.concatenate([n.imag[None], s.real]),
            np.concatenate([n.real[None], s.imag]))


def current_from_spinors(mol, dm, xyz):
    """c Tr4[alpha_a Phi D Phi^+] at the points, GIMIC's sign, from the
    four-component spinors with explicit Dirac matrices."""
    zero = np.zeros_like(dm)
    return x4c.tensor_from_spinors(mol, [dm, zero, zero], xyz, None, (0, 0, 0), 'RKB')[:, :, 0]


def current_from_matrices(phi, dphi, m):
    """Equation (1) for one set A, B^x, B^y, B^z."""
    w = np.array([np.einsum('kl,pl,mpk->mp', x, phi, dphi, optimize=True) for x in m])
    return w[0].T + np.einsum('amn,nmp->pa', x4c.EPS, w[1:])


def basis_terms(phi, dphi, xyz, m0, centre, gauge, balance):
    """The terms of equation (2) with the unperturbed matrices only:
    t[point, current, field direction]."""
    n = phi.shape[1]
    zero_a, zero_b = np.zeros((3, n, n)), np.zeros((3, 3, n, n))
    return x4c.tensor_from_matrices(phi, dphi, xyz, zero_a, zero_b, m0, centre, gauge, balance)


def write_xdens4c(path, gauge, balance, spin, g, weights, m0, m1, mz):
    """Format version 3. m0[i] = N, S^x, S^y, S^z of determinant i; m1[b] =
    A, B^x, B^y, B^z of the orbital response to the field along b; mz[u] =
    A, B^x, B^y, B^z of the zero-field current for the effective spin along
    u, per unit of spin."""
    m0, m1, mz = (np.asarray(x, float) for x in (m0, m1, mz))
    n = m0.shape[-1]
    if not m0.shape == m1.shape == mz.shape == (3, 4, n, n):
        raise ValueError('xdens4c_open: unexpected matrix shapes')
    g, weights = np.asarray(g, float), np.asarray(weights, float)
    if g.shape != (3, 3) or weights.shape != (3, 3, 3):
        raise ValueError('xdens4c_open: unexpected shape of g or of the weights')
    if not all(np.all(np.isfinite(x)) for x in (m0, m1, mz, g, weights)):
        raise ValueError('xdens4c_open: non-finite numbers')
    with open(path, 'w') as f:
        f.write('%s %d\n%d\n' % (x4c.FORMAT, VERSION, n))
        f.write('%d %d\n' % (gauge is None, balance == 'RMB'))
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


def export(mol, outdir='.', gauge=None, balance='RMB', temperature=298.15, pnmr=None,
           xc=None, grid=None, spin_density='betasigma'):
    """Write MOL, XDENS4C and xdens4c.json into outdir; returns the dict of
    xdens4c.json. gauge: common gauge origin in bohr, None for London
    orbitals. The temperature only enters the shieldings quoted in the JSON
    file; GIMIC takes it from its own input. xc: Kohn-Sham functional (LDA,
    GGA or a global hybrid) instead of Hartree-Fock, with the PySCF grid
    level grid and the spin density 'betasigma' or 'sigma'. pnmr: a
    dhf_ku.PNMR or dks_ku.PNMR object of this molecule, if one has been set
    up already."""
    import pyscf
    from pyscf import lib
    from pyscf.prop.nmr import dhf_ku
    check_molecule(mol)
    balance = balance.upper()
    x4c.format_version(gauge, balance)          # validates balance
    if gauge is not None:
        gauge = [float(x) for x in gauge]
        if len(gauge) != 3 or not np.all(np.isfinite(gauge)):
            raise ValueError('xdens4c_open: the gauge origin must be three finite numbers')
    outdir = Path(outdir)
    for name in ('MOL', 'XDENS4C', 'xdens4c.json', 'XDENS', 'XDENS_NUC'):
        if (outdir / name).exists():
            raise FileExistsError('xdens4c_open: %s exists in %s; use a new directory'
                                  % (name, outdir))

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
    spin = dhf_ku.effective_spin(mol)
    check_soft_modes(pnmr, 'xdens4c_open')
    dm0 = [mf.make_rdm1() for mf in pnmr.mfs]
    dm1, finv = pnmr.density_response()         # dD/dB_b = sum_i finv[b, i] dD_i
    fields = pnmr.fields
    weights = np.einsum('bi,ic->bic', finv, fields)

    molc, blocks, to_gimic = p2g._to_gimic(pnmr.mfs[0])

    def conv(m):
        return np.array([to_gimic(x) for x in m])

    odd, even = zip(*(zero_field_matrices(mol, d) for d in dm0))
    m0 = np.array([conv(x) for x in even])
    # zero-field current per unit of effective spin along x, y, z
    mz = dhf_ku.unmix(pnmr.directions, np.array([conv(x) for x in odd])) / spin
    a, b = x4c.scalar_spin_matrices(mol, dm1)
    m1 = np.array([conv([a[f], *b[f]]) for f in range(3)])

    # the whole conversion against the four-component trace, per determinant
    xyz = x4c.reference_points(mol)
    order, scale = p2g._gimic_order_and_scale(molc, blocks)
    phi = (molc.eval_gto('GTOval_cart_deriv1', xyz) * scale)[:, :, order]
    centre = np.zeros((molc.nao_cart(), 3))
    for ia, (_, _, p0, p1) in enumerate(molc.aoslice_by_atom()):
        centre[p0:p1] = mol.atom_coord(ia)
    centre = centre[order]
    zero = [np.zeros_like(dm0[0])] * 3
    d_i = [pnmr.response(i)._with_setup().density_response(pnmr.mo1[i]) for i in range(3)]
    j_ref = np.array([current_from_spinors(mol, d, xyz) for d in dm0])
    r_ref = []
    for i in range(3):
        basis = x4c.tensor_from_spinors(mol, zero, xyz, dm0[i], gauge, balance)
        r_ref.append(current_from_spinors(mol, d_i[i], xyz) + basis @ fields[i])
    t_ref = np.einsum('bi,ipa->pab', finv, np.array(r_ref))
    j_ref = np.einsum('ui,ipa->pau', np.linalg.inv(pnmr.directions), j_ref) / spin

    t = np.array([current_from_matrices(phi[0], phi[1:], m) for m in m1]).transpose(1, 2, 0)
    for i in range(3):
        t += np.einsum('pac,bc->pab', basis_terms(phi[0], phi[1:], xyz, m0[i], centre, gauge, balance),
                       weights[:, i])
    j = np.array([current_from_matrices(phi[0], phi[1:], m) for m in mz]).transpose(1, 2, 0)
    err = float(max(abs(t - t_ref).max(), abs(j - j_ref).max()))
    scale_ref = max(1.0, float(abs(t_ref).max()), float(abs(j_ref).max()))
    if not (np.all(np.isfinite(t_ref)) and np.all(np.isfinite(j_ref))
            and err <= MAX_FORMAT_ERROR * scale_ref):
        raise RuntimeError('xdens4c_open: the matrices do not reproduce the '
                           'four-component currents (%.1e)' % err)
    mean = m0.mean(axis=0)

    info = {
        'format': x4c.FORMAT,
        'version': VERSION,
        'experimental': True,
        'hamiltonian': 'Dirac-Coulomb',
        'ssss': 'full',
        'method': 'DKS' if hasattr(pnmr, 'xc') else 'DHF',
        'reference': 'Kramers-unrestricted, three determinants',
        'balance': balance,
        'gauge': 'London' if gauge is None else 'common origin',
        'gauge_origin_bohr': gauge,
        'response': 'coupled, torque-free field direction per determinant',
        'c_au': float(lib.param.LIGHT_SPEED),
        'nuclear_model': 'gaussian' if mol.nucmod else 'point',
        'charge': int(mol.charge),
        'nelectron': int(mol.nelectron),
        'spin': float(spin),
        'nbas_cart': int(m0.shape[-1]),
        'basis': mol.basis if isinstance(mol.basis, str) else 'custom',
        'geometry_bohr': [[mol.atom_symbol(i)] + [float(x) for x in mol.atom_coord(i)]
                          for i in range(mol.natm)],
        'programs': {'pyscf': pyscf.__version__, 'pyscf-properties': x4c.properties_revision()},
        'g': {'tensor': 'g[field][effective spin]', 'value': pnmr.g.tolist()},
        'hyperfine_MHz': {'tensor': 'A[nucleus][effective spin][nuclear moment]',
                          'value': pnmr.hfc.tolist()},
        'shielding_ppm': {
            'tensor': 'sigma[nucleus][field][nuclear moment]',
            'temperature_K': float(temperature),
            'orbital': pnmr.sigma_orb.tolist(),
            'curie': pnmr.sigma_curie.tolist(),
        },
        'checks': {
            'scf_energy': [float(mf.e_tot) for mf in pnmr.mfs],
            'spin_directions': pnmr.directions.tolist(),
            'field_directions': fields.tolist(),
            'soft_mode_energies': [i['soft_mode_energies'] for i in pnmr.info],
            'response_relative_residual': [i['relative_residual'] for i in pnmr.info],
            'residual_torque': [i['residual_torque'] for i in pnmr.info],
            # field on the spin that holds the magnetisation of each determinant, hartree
            'spin_constraint': [i['spin_constraint'] for i in pnmr.info],
            'zero_field_splitting': zero_field_splitting(pnmr),
            'format_vs_spinors_max_error': err,
            # how much N and S^n depend on the direction of the magnetisation
            'unperturbed_direction_dependence': float(abs(m0 - mean).max()),
        },
        'reference_points': {
            'points_bohr': xyz.tolist(),
            'tensors': 'GIMIC convention (minus the electronic charge current), au. '
                       'T_orb[point][current][field]: per unit field. '
                       'J[point][current][effective spin]: zero-field current per unit of spin. '
                       'T(T) = T_orb - S(S+1)/(6kT) sum_u J[..][u] g[field][u]',
            'T_orb': t_ref.tolist(),
            'J': j_ref.tolist(),
            'kT_hartree_per_K': float(dhf_ku.KB_HARTREE),
        },
    }
    if hasattr(pnmr, 'xc'):
        ni = pnmr.mfs[0]._numint
        info.update(xc=str(pnmr.xc), collinear=ni.collinear, spin_density=ni.spin_density,
                    xc_grid_level=int(pnmr.mfs[0].grids.level))
    outdir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=outdir) as tmp:
        tmp = Path(tmp)
        p2g.write_mol(molc, blocks, tmp / 'MOL')
        write_xdens4c(tmp / 'XDENS4C', gauge, balance, spin, pnmr.g, weights, m0, m1, mz)
        info['files'] = {'MOL': {'sha256': x4c.sha256(tmp / 'MOL')},
                         'XDENS4C': {'sha256': x4c.sha256(tmp / 'XDENS4C')}}
        text = json.dumps(info, indent=1, allow_nan=False) + '\n'
        (tmp / 'xdens4c.json').write_text(text)
        for name in ('MOL', 'XDENS4C', 'xdens4c.json'):
            os.replace(tmp / name, outdir / name)
    return info


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('xyz')
    ap.add_argument('outdir')
    ap.add_argument('--basis', required=True)
    ap.add_argument('--charge', type=int, default=0)
    ap.add_argument('--spin', type=int, default=1, help='number of unpaired electrons (default 1)')
    ap.add_argument('--balance', choices=('RMB', 'RKB'), default='RMB')
    ap.add_argument('--gauge', type=float, nargs=3, default=None, metavar=('X', 'Y', 'Z'),
                    help='common gauge origin in bohr (default: London orbitals)')
    ap.add_argument('--xc', default=None,
                    help='Kohn-Sham functional instead of Hartree-Fock (LDA, GGA, global hybrid)')
    ap.add_argument('--grid', type=int, default=5, help='PySCF grid level for --xc (default 5)')
    ap.add_argument('--spin-density', choices=('betasigma', 'sigma'), default='betasigma',
                    help='spin density of the functional (--xc; default betasigma)')
    args = ap.parse_args()
    from pyscf import gto
    mol = gto.M(atom=args.xyz, basis=args.basis, charge=args.charge, spin=args.spin,
                unit='Angstrom')
    info = export(mol, args.outdir, args.gauge, args.balance, xc=args.xc, grid=args.grid,
                  spin_density=args.spin_density)
    print('EXPERIMENTAL open-shell four-component export (%s, %s, %s, format version %d).'
          % (info.get('xc', 'DHF'), info['balance'], info['gauge'], info['version']))
    print('E = %.10f Eh, g (diagonal) %s' % (info['checks']['scf_energy'][0],
                                              np.diag(info['g']['value']).round(7)))
    print('response residual %.1e, format check %.1e au'
          % (max(info['checks']['response_relative_residual']),
             info['checks']['format_vs_spinors_max_error']))


if __name__ == '__main__':
    main()
