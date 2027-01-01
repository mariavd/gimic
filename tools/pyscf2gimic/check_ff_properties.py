#!/usr/bin/env python3
"""
Check of the properties that GIMIC computes from a finite-field current
(xdensff with Essential.prop=on): the magnetic field of the current at the
nuclei and its magnetic moment, against numbers that do not come from a
current density on a grid.

For a common gauge origin G the basis set does not depend on the field or on
a nuclear moment, so the Hellmann-Feynman theorem holds for the
self-consistent state and

  * the magnetic moment about G is minus the derivative of the energy with
    respect to the field, here by finite differences of self-consistent
    calculations; its spin part is -1/2 <sigma>;
  * the field at nucleus K is minus the derivative of the energy with
    respect to a magnetic moment at K, the expectation value of
      orbital:  -alpha^2 (r_K x pi)/r_K^3,       pi = p + 1/2 B x (r - G)
      spin:     -alpha^2/2 [ (3 r_K r_K - r_K^2)/r_K^5 + 8 pi/3 delta(r_K) ] sigma
    computed here with the analytic integrals of PySCF (the term with the
    vector potential of the field on a PySCF grid, with the density alone).

Needs PySCF, numgrid and scipy, and gimic and gimic-prepare in the PATH (or
--bin DIR). Released PySCF is enough: common gauge origin only.
--xc NAME runs the closed-shell cases with a density functional (LDA, GGA or
hybrid) instead of Hartree-Fock.

    check_ff_properties.py [--bin DIR] [--work DIR] [--basis 6-31g*]
"""
import argparse
import json
import os
import shutil
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import xdensff  # noqa: E402

ALPHA2 = 1.0 / 137.0359998**2
LEVI = np.zeros((3, 3, 3))
for a, b, c in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
    LEVI[a, b, c], LEVI[a, c, b] = 1.0, -1.0


def matrices(mf):
    """P^0, P^x, P^y, P^z (zero spin matrices for a closed shell)"""
    c = mf.mo_coeff[:, mf.mo_occ > 0]
    n = mf.mol.nao
    if c.shape[0] == n:
        p0 = 2 * c @ c.conj().T
        return np.array([p0, 0 * p0, 0 * p0, 0 * p0])
    return xdensff.pauli_parts(c @ c.conj().T)


def energy_derivative(mol, field, gauge, spin, h=2e-4, xc=None):
    """-dE/dB, four-point central differences"""
    m = np.zeros(3)
    for a in range(3):
        e = {}
        for k in (-2, -1, 1, 2):
            b = np.array(field, dtype=float)
            b[a] += k * h
            e[k] = xdensff.field_scf(mol, b, gauge, spin=spin, xc=xc, conv_tol=1e-13, conv_tol_grad=1e-9).e_tot
        m[a] = -(8 * (e[1] - e[-1]) - (e[2] - e[-2])) / (12 * h)
    return m


def field_at_nucleus(mol, p, field, gauge, k):
    """orbital and spin part of the field of the electrons at nucleus k"""
    from pyscf import dft
    n = mol.nao
    rk = mol.atom_coord(k)
    with mol.with_rinv_origin(rk):
        ipvip = mol.intor('int1e_iprinvip', 9).reshape(3, 3, n, n)
        ipipv = mol.intor('int1e_ipiprinv', 9).reshape(3, 3, n, n)
    # <mu| (r_K x grad)_a / r_K^3 |nu> = eps_abc <d_b mu| 1/r_K |d_c nu>
    lk = np.einsum('abc,bcmn->amn', LEVI, ipvip)
    pso = np.real(-1j * np.einsum('amn,nm->a', lk, p[0]))
    # the term with the vector potential, with the density on a grid
    grids = dft.Grids(mol)
    grids.level = 9
    grids.prune = None
    grids.build()
    ao = mol.eval_gto('GTOval_cart' if mol.cart else 'GTOval_sph', grids.coords)
    rho = np.real(np.einsum('gm,mn,gn->g', ao, p[0], ao))
    d = grids.coords - rk
    vec = 0.5 * np.cross(np.asarray(field), grids.coords - np.asarray(gauge))
    dso = np.einsum('g,ga->a', grids.weights * rho / np.linalg.norm(d, axis=1)**3, np.cross(d, vec))
    orbital = -ALPHA2 * (pso + dso)
    # grad_a grad_b (1/r_K) = (3 r_a r_b - r^2 delta_ab)/r^5 - 4 pi/3 delta(r) delta_ab
    t = ipipv + ipvip
    t = t + t.transpose(0, 1, 3, 2)
    aok = mol.eval_gto('GTOval_cart' if mol.cart else 'GTOval_sph', rk.reshape(1, 3))[0]
    spin = np.zeros(3)
    for a in range(3):
        # magnetisation M = -1/2 s
        s_at_k = np.real(aok @ p[1 + a] @ aok)
        spin[a] = ALPHA2 * (-0.5) * (sum(np.real(np.einsum('mn,nm->', t[a, b], p[1 + b])) for b in range(3))
                                     + 4 * np.pi * s_at_k)
    return orbital, spin


def run_gimic(outdir, bindir, angular):
    env = dict(os.environ)
    if bindir:
        env['PATH'] = bindir + os.pathsep + env['PATH']
    cmd = ['gimic-prepare', '--mode', 'shielding', '--finite-field', '--allow-common-origin', '--yes', '--no-vtu',
           '--overwrite', '--angular', str(angular[0]), str(angular[1])]
    r = subprocess.run(cmd, cwd=outdir, env=env, capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(r.stdout + r.stderr)
    with open(os.path.join(outdir, 'shielding', 'ff_properties.json')) as f:
        return json.load(f)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--bin', help='directory with gimic and gimic-prepare')
    ap.add_argument('--work', default='check_ff_properties')
    ap.add_argument('--basis', default='6-31g*')
    ap.add_argument('--angular', nargs=2, type=int, default=(194, 590))
    ap.add_argument('--xc', help='density functional (LDA, GGA or hybrid) instead of Hartree-Fock; '
                                 'the closed-shell cases only')
    args = ap.parse_args()
    from pyscf import gto
    water = 'O 0 0 0.117; H 0 0.757 -0.469; H 0 -0.757 -0.469'
    cases = [
        ('h2o', dict(atom=water), (0.03, -0.02, 0.05), (0.0, 0.0, 0.0), False),
        ('h2o-origin', dict(atom=water), (0.03, -0.02, 0.05), (0.4, 0.3, -0.2), False),
        ('h2o-cation', dict(atom=water, charge=1, spin=1), (0.03, -0.02, 0.05), (0.4, 0.3, -0.2), True),
        ('h2o-cation-weak', dict(atom=water, charge=1, spin=1), (0.0, 0.001, 0.002), (0.0, 0.0, 0.0), True),
    ]
    if args.xc:
        cases = [c for c in cases if not c[4]]
    worst = 0.0
    for name, molargs, field, gauge, spin in cases:
        mol = gto.M(basis=args.basis, cart=True, verbose=0, **molargs)
        field, gauge = np.array(field), np.array(gauge)
        b = np.linalg.norm(field)
        mf = xdensff.field_scf(mol, field, gauge, spin=spin, xc=args.xc, conv_tol=1e-13, conv_tol_grad=1e-9)
        outdir = os.path.join(args.work, name)
        if os.path.isdir(outdir):
            shutil.rmtree(outdir)
        os.makedirs(outdir)
        xdensff.export(mf, outdir)
        res = run_gimic(outdir, args.bin, args.angular)
        p = matrices(mf)
        s = mol.intor('int1e_ovlp')
        print('\n%s: |B| = %.4f au, gauge origin %s, %s' % (name, b, gauge, 'GHF with spin' if spin else (args.xc or 'RHF')))

        # the moment about the gauge origin
        jint = np.array(res['current_integral_total'])
        m_gimic = np.array(res['moment_total']) + 0.5 * np.cross(gauge, jint)
        m_ref = energy_derivative(mol, field, gauge, spin, xc=args.xc)
        ms_gimic = np.array(res['moment_spin'])
        ms_ref = np.array([-0.5 * np.real(np.einsum('mn,nm->', s, p[1 + a])) for a in range(3)])
        print('  moment about G (au)  GIMIC     %s' % m_gimic)
        print('                       -dE/dB    %s' % m_ref)
        print('  spin moment (au)     GIMIC     %s' % ms_gimic)
        print('                       -<sigma>/2 %s' % ms_ref)
        err = max(abs(m_gimic - m_ref).max(), abs(ms_gimic - ms_ref).max())
        print('  largest difference %.1e au (moment %.3f au)' % (err, np.linalg.norm(m_ref)))
        worst = max(worst, err / max(np.linalg.norm(m_ref), 1e-3))

        for nuc in res['nuclei']:
            k = nuc['atom'] - 1
            orb, spn = field_at_nucleus(mol, p, field, gauge, k)
            go, gs = np.array(nuc['induced_field_orbital']), np.array(nuc['induced_field_spin'])
            print('  atom %d %-2s B_ind/|B| (ppm) orbital  GIMIC %s' % (k + 1, nuc['element'], 1e6 * go / b))
            print('                                    PySCF %s' % (1e6 * orb / b))
            if spin:
                print('            B_ind (T)       spin     GIMIC %s' % (gs * 2.35051757077e5))
                print('                                     PySCF %s' % (spn * 2.35051757077e5))
            e1 = abs(go - orb).max() / np.linalg.norm(orb)
            e2 = abs(gs - spn).max() / np.linalg.norm(spn) if spin else 0.0
            print('            relative difference: orbital %.1e, spin %.1e' % (e1, e2))
            worst = max(worst, e1, e2)
    print('\nlargest relative difference %.1e' % worst)
    return 0 if worst < 2e-4 else 1


if __name__ == '__main__':
    sys.exit(main())
