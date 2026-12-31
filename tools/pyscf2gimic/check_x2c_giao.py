#!/usr/bin/env python3
"""
Checks of the X2C producer with London orbitals of xdens2c.py (x2c-giao),
for a small molecule in a general orientation. Needs PySCF and the
pyscf-properties of mariavd/pyscf-properties, not GIMIC.

    check_x2c_giao.py [--xc PBE0] [--grid 3]

1. Without electron-electron interaction X2C is exact: orbital energies,
   density and first-order density against those of the Dirac equation.
2. The SCF energy against scf.GHF(mol).x2c1e() (Hartree-Fock only).
3. The exchange-correlation kernel for a spin density along z against finite
   differences of the unrestricted Kohn-Sham potential, and the same result
   for a spin density along x and y (with --xc only).
4. The current density tensor of the shifted and rotated molecule.
5. The non-relativistic limit: the difference from the London-orbital
   RHF/RKS current goes to zero as 1/c^2.
6. The response in the scalar basis against the same in the spinor basis
   with the routines of the four-component code.
7. A contracted basis set: the SCF energy against scf.GHF(mol).x2c1e(),
   which also solves the Dirac equation in the primitive functions
   (Hartree-Fock only), and the current of the shifted and rotated molecule.
8. The densities in four-component form (picture-change correction): the
   number of electrons, and the current close to the fluorine nucleus
   against a four-component calculation, which must be closer than the
   Pauli current (Hartree-Fock only).
"""
import argparse
import importlib.util
import os
from pathlib import Path

import numpy as np

_spec = importlib.util.spec_from_file_location('xdens2c', Path(__file__).resolve().parent / 'xdens2c.py')
x2c = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(x2c)
dagger = x2c.dagger

BASIS = 'unc-sto-3g'
GEOMETRY = np.array([[0.1, -0.2, 0.3], [0.5, 0.4, 0.85]])      # H, F in angstrom


def molecule(coords=GEOMETRY, symbols=('H', 'F'), basis=BASIS):
    from pyscf import gto
    return gto.M(atom=[[s, tuple(x)] for s, x in zip(symbols, coords)], basis=basis, verbose=0)


def bare_scf(mol, xc=None, grid=5, **kwargs):
    """without the screening of the spin-orbit coupling: the exact results
    and PySCF's X2C that the checks compare with have none"""
    return x2c.x2c_scf(mol, xc, grid, screening='none', **kwargs)


def report(what, value, limit):
    print('%-66s %8.1e  (limit %.0e) %s' % (what, value, limit, 'ok' if value <= limit else 'FAILED'), flush=True)
    return value <= limit


def response_without_interaction(h, s, h1, s1, occ):
    from scipy.linalg import eigh
    e, c = eigh(h, s)
    o = np.zeros(len(e), bool)
    o[occ] = True
    co, d1 = c[:, o], []
    for hb, sb in zip(h1, s1):
        hmo, smo = dagger(c) @ hb @ co, dagger(c) @ sb @ co
        u = -0.5 * smo
        u[~o] = -((hmo - smo * e[o])[~o]) / (e[~o, None] - e[o])
        t = c @ u @ dagger(co)
        d1.append(t + dagger(t))
    return e, c, co @ dagger(co), d1


def check_core():
    mol = molecule(symbols=('H', 'Br'), coords=GEOMETRY * 1.4)
    n, nocc = mol.nao_2c(), mol.nelectron
    h, s, h1, s1 = x2c._dirac_one_electron(mol)
    e4, c4, d4, d41 = response_without_interaction(h, s, h1, s1, slice(n, n + nocc))
    core, core1 = x2c.x2c_core(mol)
    sph = np.vstack(mol.sph2spinor_coeff())
    ovl = np.kron(np.eye(2), mol.intor('int1e_ovlp'))
    ovl1 = np.array([sph @ x @ dagger(sph) for x in mol.intor('int1e_govlp_spinor', 3)])
    e2, _, d2, d21 = response_without_interaction(core, ovl, core1, ovl1, slice(0, nocc))
    u, du = x2c.decouple(e4, c4, s, h1, s1)
    p, p1 = dagger(sph) @ d2 @ sph, [dagger(sph) @ x @ sph for x in d21]
    err1 = 0.0
    for q, w, ref in zip(p1, du, d41):
        t = w @ p @ dagger(u)
        err1 = max(err1, abs(t + dagger(t) + u @ q @ dagger(u) - ref).max())
    ok = report('no interaction, HBr: orbital energies / largest', abs(e2 - e4[n:]).max() / abs(e2).max(), 1e-11)
    ok &= report('no interaction, HBr: density, 4c - transformed 2c', abs(u @ p @ dagger(u) - d4).max(), 1e-7)
    return report('no interaction, HBr: dD/dB, 4c - transformed 2c', err1, 1e-9) and ok


def check_energy(mf):
    from pyscf import scf
    ref = scf.GHF(mf.mol).x2c1e()
    ref.conv_tol = 1e-12
    ref.kernel(dm0=mf.make_rdm1())
    return report('SCF energy against scf.GHF(mol).x2c1e()', abs(ref.e_tot - mf.e_tot), 1e-8)


def check_kernel(mf):
    from pyscf import dft
    from pyscf.prop.nmr import dks
    mol, n = mf.mol, mf.mol.nao_2c()
    sph = np.vstack(mol.sph2spinor_coeff())

    def large(p0, pk, k=2):
        d = 0.5 * (np.kron(np.eye(2), p0) + np.kron(x2c.PAULI[k], pk))
        out = np.zeros((2 * n, 2 * n), complex)
        out[:n, :n] = dagger(sph) @ d @ sph
        return out
    p0 = x2c.pauli_parts(mf.make_rdm1())[0].real
    rng = np.random.default_rng(1)
    pz = rng.normal(size=p0.shape) * 0.1
    pz += pz.T
    ref = dft.dks.DKS(mol)
    ref.xc, ref.grids = mf.xc, mf.grids
    kern = dks.closed_shell_kernel(ref._numint, mol, mf.grids, mf.xc, large(p0, 0 * p0), 2000, with_vxc=True)[1]
    d = np.array([large(0 * p0, pz, k) for k in range(3)])
    v = dks.kernel_response(ref._numint, mol, mf.grids, mf.xc, kern, d, 'sigma', 2000)
    ni, h, pot = dft.numint.NumInt(), 1e-4, []
    for step in (h, -h):
        va, vb = ni.nr_uks(mol, mf.grids, mf.xc, 0.5 * np.array([p0 + step * pz, p0 - step * pz]))[2]
        pot.append(0.5 * (va - vb))
    want = (pot[0] - pot[1]) / (2 * h)
    err = 0.0
    for k in range(3):
        got = x2c.pauli_parts(sph @ v[k][:n, :n] @ dagger(sph)) / 2
        got[k + 1] -= want
        err = max(err, abs(got).max())
    return report('XC kernel against finite differences (largest %.2f)' % abs(want).max(), err, 1e-5)


def tensor(mf, points):
    d0, d1, _ = x2c.x2c_giao_response(mf)
    p = np.array([x2c.pauli_parts(d) for d in (d0, *d1)])
    return x2c.tensor_from_spinors(mf.mol, p, points)


def check_frame(mf, a, limit, basis=BASIS):
    from scipy.spatial.transform import Rotation
    from pyscf import lib
    rot = Rotation.from_rotvec([0.4, -0.9, 0.6]).as_matrix()
    shift = np.array([1.1, -0.7, 0.5])
    pts = x2c.x4c.reference_points(mf.mol)
    t = tensor(mf, pts)
    moved = bare_scf(molecule(GEOMETRY @ rot.T + shift, basis=basis), a.xc, a.grid)
    t2 = tensor(moved, pts @ rot.T + shift / lib.param.BOHR)
    return report('current, shifted and rotated molecule%s (largest %.2f au)'
                  % ('' if basis == BASIS else ', ' + basis, abs(t).max()),
                  abs(t2 - np.einsum('ij,pjk,lk->pil', rot, t, rot)).max(), limit)


def check_scalar_basis(mf):
    d1 = x2c.x2c_giao_response(mf)[1]
    ref = x2c.x2c_giao_response_spinors(mf)[1]
    return report('dD/dB, scalar basis against spinor basis (largest %.2f)' % abs(ref).max(),
                  abs(d1 - ref).max(), 1e-8)


def check_time_reversal(a):
    """H2 at 4 bohr with opposite spins on the atoms has spin = 0 and an
    even number of electrons, but it is not a closed shell: the response and
    both exports must refuse it and write nothing."""
    import tempfile
    from pyscf import gto, scf
    import scipy.linalg
    ok = []
    good = bare_scf(gto.M(atom='H 0 0 0; H 0 0 1.4', unit='B', basis=BASIS, verbose=0), a.xc, a.grid)
    ok.append(report('time-odd part of the density matrix, closed shell', x2c.time_reversal_defect(good), 1e-9))
    far = gto.M(atom='H 0 0 0; H 0 0 4', unit='B', basis=BASIS, verbose=0)
    n = far.nao
    da, db = np.zeros((n, n)), np.zeros((n, n))
    da[:n // 2, :n // 2] = db[n // 2:, n // 2:] = 0.3 * np.eye(n // 2)
    uhf = scf.UHF(far)
    uhf.conv_tol = 1e-12
    uhf.kernel(np.array([da, db]))
    broken = bare_scf(far, a.xc, a.grid, dm0=scipy.linalg.block_diag(*uhf.make_rdm1()))
    defect = x2c.time_reversal_defect(broken)
    refused = []
    for call in (lambda d: x2c.x2c_giao_response(broken), lambda d: x2c.x2c_giao_response_spinors(broken),
                 lambda d: x2c.export_x2c_giao(broken, d), lambda d: x2c.export_x2c_giao(broken, d, True)):
        with tempfile.TemporaryDirectory() as tmp:
            target = os.path.join(tmp, 'broken')
            try:
                call(target)
                refused.append(False)
            except RuntimeError as err:
                refused.append('time-reversal' in str(err) and not os.path.exists(target))
    print('  broken-symmetry H2 at 4 bohr: converged %s, time-odd part %.2f, refused by %d of 4 calls'
          % (broken.converged, defect, sum(refused)))
    ok.append(report('broken symmetry: calls that did not refuse', 4 - sum(refused) + (defect < 0.1), 0))
    return all(ok)


def check_picture_change(mf):
    from pyscf import lib, scf
    mol = mf.mol
    d0, d1, _ = x2c.x2c_giao_response(mf)
    pmol, dm0, dm1 = x2c.x2c_giao_fourc(mf, d0, d1)
    n = pmol.nao_2c()
    s4 = np.zeros((2 * n, 2 * n), complex)
    s4[:n, :n] = pmol.intor('int1e_ovlp_spinor')
    s4[n:, n:] = pmol.intor('int1e_spsp_spinor') * (0.5 / lib.param.LIGHT_SPEED)**2
    ok = report('four-component form: number of electrons', abs(np.einsum('ij,ji', dm0, s4) - mol.nelectron), 1e-9)
    ref = scf.dhf.DHF(mol)
    ref.conv_tol, ref.conv_tol_grad = 1e-12, 1e-7
    ref.kernel()
    ref1 = x2c.x4c.solve_response(ref)[0]
    rng = np.random.default_rng(3)
    v = rng.normal(size=(40, 3))
    pts = mol.atom_coord(1) + 0.03 * v / np.linalg.norm(v, axis=1)[:, None]
    t4 = x2c.x4c.tensor_from_spinors(mol, ref1, pts, ref.make_rdm1(), None, 'RMB')
    tx = x2c.x4c.tensor_from_spinors(pmol, dm1, pts, dm0, None, 'RMB')
    tp = x2c.tensor_from_spinors(mol, np.array([x2c.pauli_parts(d) for d in (d0, *d1)]), pts)
    err, pauli = abs(tx - t4).max() / abs(t4).max(), abs(tp - t4).max() / abs(t4).max()
    print('  0.03 bohr from F, relative to 4c: Pauli current %.1e, four-component form %.1e' % (pauli, err))
    return report('four-component form: error at 0.03 bohr from F / that of the Pauli current', err / pauli, 0.5) and ok


def check_contracted(a):
    from pyscf import scf
    basis = 'cc-pvdz'
    mf = bare_scf(molecule(basis=basis), a.xc, a.grid)
    ok = True
    if a.xc is None:
        ref = scf.GHF(mf.mol).x2c1e()
        ref.conv_tol = 1e-12
        ref.kernel(dm0=mf.make_rdm1())
        ok = report('contracted basis: SCF energy against scf.GHF(mol).x2c1e()', abs(ref.e_tot - mf.e_tot), 1e-8)
    return check_frame(mf, a, 1e-7 if a.xc is None else 1e-4, basis) and ok


def refused(what, call, error=(RuntimeError, NotImplementedError)):
    try:
        call()
    except error as e:
        print('%-58s refused: %s' % (what, str(e)[:60]))
        return
    raise AssertionError(what + ': was not refused')


def check_refusals():
    """Inputs that would give a plausible result for another molecule or
    model must stop with an error, and the valid calculation next to each
    of them must still run."""
    from pyscf import gto, lib
    water = [['O', (0, 0, 0)], ['H', (0.76, 0.59, 0)], ['H', (-0.76, 0.59, 0)]]
    mol = gto.M(atom=water, basis='unc-sto-3g', verbose=0)
    mf = x2c.x2c_scf(mol)
    x2c.x2c_giao_response(mf)                       # the valid calculation

    moved = gto.M(atom=[water[0], water[1], ['H', (-1.2, 0.8, 0)]], basis='unc-sto-3g', verbose=0)
    refused('core for another geometry', lambda: mf.get_hcore(moved))
    other = x2c.x2c_scf(mol)
    other.reset(moved)
    refused('SCF after reset to another geometry', other.kernel)
    refused('response after reset to another geometry', lambda: x2c.x2c_giao_response(other))
    refused('nuclear gradient', mf.nuc_grad_method)
    refused('geometry scanner', mf.as_scanner)
    refused('density fitting', mf.density_fit)

    ks = x2c.x2c_scf(mol, 'PBE0', 1)
    ks.xc = 'PBE'
    refused('functional changed after the SCF', lambda: x2c.x2c_giao_response(ks))
    ks.xc = 'PBE0'
    x2c.x2c_giao_response(ks)

    light = lib.param.LIGHT_SPEED
    try:
        lib.param.LIGHT_SPEED = 100.
        refused('speed of light changed after the SCF', lambda: x2c.x2c_giao_response(mf))
    finally:
        lib.param.LIGHT_SPEED = light

    occ = mf.mo_occ.copy()
    try:
        last = np.flatnonzero(occ > 0)[-2:]
        mf.mo_occ = occ.copy()
        mf.mo_occ[last] = 0.
        refused('one Kramers pair emptied', lambda: x2c.x2c_giao_response(mf))
        mf.mo_occ = occ.copy()
        mf.mo_occ[last], mf.mo_occ[last + 2] = 0.9, 0.1
        refused('fractional occupations of two Kramers pairs', lambda: x2c.x2c_giao_response(mf))
    finally:
        mf.mo_occ = occ
    x2c.x2c_giao_response(mf)

    # PySCF drops nearly dependent combinations of basis functions without a
    # word; the X2C core is that of the full basis set
    near = gto.M(atom='He 0 0 0; He 0 0 1.5', verbose=0,
                 basis={'He': [[0, [3.0, 1.0]], [0, [1.0, 1.0]], [0, [1.0003, 1.0]], [1, [1.0, 1.0]]]})
    dropped = x2c.x2c_scf(near, screening='none')
    assert dropped.mo_coeff.shape[1] < dropped.mo_coeff.shape[0]
    refused('orbitals dropped for near linear dependence', lambda: x2c.x2c_giao_response(dropped))
    rank = x2c.x2c_giao_response(mf)[2]
    assert rank['orbitals'] == rank['basis_functions'] == 2 * mol.nao

    ecp = gto.M(atom='Na 0 0 0; H 0 0 1.9', basis={'Na': 'lanl2dz', 'H': 'sto-3g'}, ecp={'Na': 'lanl2dz'},
                verbose=0)
    refused('effective core potential, core', lambda: x2c.x2c_core(ecp))
    refused('effective core potential, SCF', lambda: x2c.x2c_scf(ecp))

    # a nuclear model set after the molecule was built must reach the
    # primitive molecule of a contracted calculation
    hbr = gto.M(atom='Br 0 0 0; H 0 0 1.414', basis='sto-3g', verbose=0)
    point = x2c.x2c_core(hbr)[0]
    hbr.set_nuc_mod(0, 5e7)
    finite = x2c.x2c_core(hbr)[0]
    pmol = x2c.primitive_basis(hbr)[0]
    report('nuclear model follows into the primitive basis (must change)',
           -abs(finite - point).max(), -1e-4)
    assert pmol._env[pmol._atm[0, gto.PTR_ZETA]] == 5e7


def check_limit(mol, a):
    from pyscf import dft, lib, scf
    ref = scf.RHF(mol) if a.xc is None else dft.RKS(mol)
    if a.xc is not None:
        ref.xc = a.xc
        ref.grids.level = a.grid
    ref.conv_tol, ref.conv_tol_grad = 1e-13, 1e-8
    ref.kernel()
    p1 = x2c.p2g.perturbed_densities(ref, x2c.p2g.solve_giao_response(ref))
    p = np.zeros((4, 4, mol.nao, mol.nao), complex)
    p[0, 0], p[1:, 0] = ref.make_rdm1(), 1j * np.asarray(p1)
    pts = x2c.x4c.reference_points(mol)
    want = x2c.tensor_from_spinors(mol, p, pts)
    c0, err = lib.param.LIGHT_SPEED, []
    try:
        for scale in (5, 10):
            lib.param.LIGHT_SPEED = scale * c0
            err.append(abs(tensor(bare_scf(mol, a.xc, a.grid), pts) - want).max())
    finally:
        lib.param.LIGHT_SPEED = c0
    ok = report('current for 10 c against non-relativistic', err[1], 1e-3)
    return report('  ratio of the differences for 5 c and 10 c, minus 4', abs(err[0] / err[1] - 4), 0.1) and ok


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--xc', default=None)
    ap.add_argument('--grid', type=int, default=3)
    a = ap.parse_args()
    ok = [check_core()]
    mf = bare_scf(molecule(), a.xc, a.grid)
    ok.append(check_energy(mf) if a.xc is None else check_kernel(mf))
    # the grid does not rotate with the molecule
    ok.append(check_frame(mf, a, 1e-7 if a.xc is None else 1e-4))
    ok.append(check_limit(mf.mol, a))
    ok.append(check_scalar_basis(mf))
    ok.append(check_contracted(a))
    ok.append(check_time_reversal(a))
    if a.xc is None:
        ok.append(check_picture_change(mf))
        check_refusals()
    if not all(ok):
        raise SystemExit('FAILED')
    print('passed')


if __name__ == '__main__':
    main()
