#!/usr/bin/env python3
"""
Check of equation (1) of doc/four-component-density-format.md.

The current susceptibility of a Dirac-Coulomb HF calculation (RKB, common
gauge origin) is evaluated in two ways at a few off-axis points:

  reference: T_ab = c Tr4[alpha_a Phi D^(b) Phi^+], with explicit Dirac
             matrices and physically scaled small-component spinors;
  format:    the four real matrices per field direction of XDENS4C, in
             GIMIC's Cartesian basis, order and normalisation, contracted
             with scalar basis functions and their gradients.

Needs PySCF and pyscf-properties with the real-linear DHF response solver
(mariavd/pyscf-properties f364feb or later). Takes about half a minute.
"""
import importlib.util
from pathlib import Path

import numpy as np
from pyscf import gto, lib, scf
from pyscf.prop import nmr

spec = importlib.util.spec_from_file_location(
    'pyscf2gimic', Path(__file__).resolve().parent / 'pyscf2gimic.py')
p2g = importlib.util.module_from_spec(spec)
spec.loader.exec_module(p2g)

PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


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


def main():
    mol = gto.M(atom='O 0 0 0; F 1.40 0 0; H -0.25 0.93 0.35', basis='6-31g*', verbose=0)
    mf = scf.dhf.DHF(mol).run(conv_tol=1e-12, conv_tol_grad=1e-7)
    gauge = (0.3, -0.2, 0.1)
    obj = nmr.DHF(mf)
    obj.mb, obj.gauge_orig, obj.cphf = 'RKB', gauge, True
    with mol.with_common_origin(gauge):
        u = obj.solve_mo1()[0]
    c = mf.mo_coeff
    co = c[:, mf.mo_occ > 0]
    tmp = (c @ u) @ co.conj().T
    dm1 = tmp + tmp.conj().transpose(0, 2, 1)
    n2c = mol.nao_2c()
    xyz = np.array([[0.4, 0.2, 0.3], [-0.7, 0.1, 0.8], [0.8, -0.4, -0.6],
                    [1.9, 0.5, -0.2], [0.05, 1.3, -0.9]])

    # reference: full four-component trace
    cl = lib.param.LIGHT_SPEED
    large = mol.eval_gto('GTOval_spinor', xyz)
    small = mol.eval_gto('GTOval_sp_spinor', xyz) / (2 * cl)
    phi4 = np.concatenate([np.concatenate([large, np.zeros_like(small)], axis=0),
                           np.concatenate([np.zeros_like(large), small], axis=0)], axis=2)
    alpha = np.zeros((3, 4, 4), complex)
    alpha[:, :2, 2:] = PAULI
    alpha[:, 2:, :2] = PAULI
    t_ref = np.zeros((len(xyz), 3, 3))
    for f in range(3):
        rho = np.einsum('xpm,mn,ypn->pxy', phi4, dm1[f], phi4.conj())
        for a in range(3):
            t_ref[:, a, f] = (cl * np.einsum('xy,pyx->p', alpha[a], rho)).real

    # format: matrices in GIMIC's Cartesian basis
    a_sph, b_sph = scalar_spin_matrices(mol, dm1)

    class Ref:
        pass
    ref = Ref()
    ref.mol = mol
    molc, blocks, to_gimic = p2g._to_gimic(ref)
    order, scale = p2g._gimic_order_and_scale(molc, blocks)
    a_g = np.array([to_gimic(x) for x in a_sph])
    b_g = np.array([[to_gimic(x) for x in y] for y in b_sph])
    phi = (molc.eval_gto('GTOval_cart_deriv1', xyz) * scale)[:, :, order]
    eps = np.zeros((3, 3, 3))
    eps[0, 1, 2] = eps[1, 2, 0] = eps[2, 0, 1] = 1
    eps[0, 2, 1] = eps[2, 1, 0] = eps[1, 0, 2] = -1
    t_new = np.zeros_like(t_ref)
    for f in range(3):
        for a in range(3):
            t_new[:, a, f] = np.einsum('kl,pl,pk->p', a_g[f], phi[0], phi[1 + a])
            t_new[:, a, f] += np.einsum('mn,nkl,pl,mpk->p', eps[a], b_g[f], phi[0], phi[1:])
    err = abs(t_new - t_ref).max()
    print(f'E = {mf.e_tot:.10f} Eh, {len(order)} Cartesian functions')
    print(f'max |T| = {abs(t_ref).max():.6f} au, max difference = {err:.3e} au')
    assert err < 1e-12 * abs(t_ref).max() * 100
    print('ok')


if __name__ == '__main__':
    main()
