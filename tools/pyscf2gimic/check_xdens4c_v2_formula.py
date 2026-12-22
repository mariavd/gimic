#!/usr/bin/env python3
"""
Check of the XDENS4C version 2 formula (London orbitals and restricted
magnetic balance), section "Version 2" of
doc/four-component-density-format.md.

HOF, Dirac-Coulomb HF, for RKB and RMB, each with a common gauge origin
and with London orbitals (four schemes):

1. The scalar x spin formula, equation (2), against the four-component
   trace c Tr4[alpha_a rho^(b)] with
   rho^(b) = Phi D^(b) Phi+ + Phi^(b) D0 Phi+ + Phi D0 Phi^(b)+
   built from PySCF spinors with explicit Dirac matrices, at points.
2. The shieldings from that four-component current, integrated on a DFT
   grid, against the analytic shieldings of pyscf.prop.nmr.DHF. This
   fixes the basis-function derivatives, their signs and the factor.

Needs PySCF and pyscf-properties with the real-linear DHF solver
(mariavd/pyscf-properties f364feb or later). About 4 minutes on 4 cores
with the default 6-31G; another basis as first argument.

Result of 21 December 2026 (PySCF 2.15.1, 6-31G, E = -174.8297678534):
  scheme              formula vs trace   integrated vs analytic shieldings
  RKB common origin   8.9e-16 au         7.7e-05 ppm
  RMB common origin   1.1e-15 au         1.1e-04 ppm
  RKB London          1.1e-15 au         9.7e-06 ppm
  RMB London          2.2e-15 au         1.4e-05 ppm
"""
import sys, numpy as np
from pyscf import gto, scf, dft, lib
from pyscf.prop import nmr
PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
EPS = np.zeros((3, 3, 3)); EPS[0,1,2]=EPS[1,2,0]=EPS[2,0,1]=1; EPS[0,2,1]=EPS[2,1,0]=EPS[1,0,2]=-1
c = lib.param.LIGHT_SPEED
basis = sys.argv[1] if len(sys.argv) > 1 else '6-31g'
mol = gto.M(atom='O 0 0 0; H 0.967 0 0; F -0.342 1.379 0', basis=basis, verbose=0)
mf = scf.dhf.DHF(mol); mf.conv_tol, mf.conv_tol_grad = 1e-12, 1e-7; mf.kernel()
print('E', mf.e_tot)
n2c, ns = mol.nao_2c(), mol.nao_nr()
C = mf.mo_coeff; occ = mf.mo_occ > 0; Co = C[:, occ]
D0 = mf.make_rdm1()
U = np.vstack(mol.sph2spinor_coeff())
# centre of every spinor and scalar AO
R2c = np.zeros((n2c, 3)); Rs = np.zeros((ns, 3))
for ia, (s0, s1, p0, p1) in enumerate(mol.aoslice_2c_by_atom()): R2c[p0:p1] = mol.atom_coord(ia)
for ia, (s0, s1, p0, p1) in enumerate(mol.aoslice_by_atom()): Rs[p0:p1] = mol.atom_coord(ia)

def response(mb, gauge):
    obj = nmr.DHF(mf); obj.mb = mb; obj.gauge_orig = gauge; obj.cphf = True; obj.conv_tol = 1e-11
    obj.max_cycle_cphf = 200
    mo1 = obj.solve_mo1()[0]
    sig = obj.shielding(mo1=mo1) if hasattr(obj, 'shielding') else obj.kernel(mo1=mo1)
    tmp = (C @ mo1) @ Co.conj().T
    return tmp + tmp.conj().transpose(0, 2, 1), np.asarray(sig)

def spinors(xyz):
    L = mol.eval_gto('GTOval_spinor', xyz)          # (2, p, n2c)
    S = mol.eval_gto('GTOval_sp_spinor', xyz) / (2 * c)
    return L, S

def tensor_4c(dm1, xyz, mb, gauge):
    """c Tr4[alpha_a rho^(b)], rho^(b) = Phi D1 Phi+ + Phi1 D0 Phi+ + Phi D0 Phi1+"""
    L, S = spinors(xyz)
    npt = len(xyz)
    phi = np.zeros((4, npt, 2 * n2c), complex); phi[:2, :, :n2c] = L; phi[2:, :, n2c:] = S
    phi1 = np.zeros((3, 4, npt, 2 * n2c), complex)
    london = gauge is None
    G = np.zeros(3) if london else np.asarray(gauge, float)
    for b in range(3):
        eb = np.eye(3)[b]
        if london:
            f = -0.5j * np.cross(R2c[None, :, :], xyz[:, None, :])[:, :, b]     # (p, n2c): -(i/2)(R x r)_b
            phi1[b, :2, :, :n2c] = L * f
            phi1[b, 2:, :, n2c:] = S * f
        if mb == 'RMB':
            # (1/2c) (1/2) sigma.(e_b x (r - R_mu or G)) chi
            rk = xyz[:, None, :] - (R2c[None, :, :] if london else G[None, None, :])
            a = 0.5 * np.cross(eb[None, None, :], rk)                           # (p, n2c, 3)
            sA = np.einsum('mst,tpn,pnm->spn', PAULI, L, a)
            phi1[b, 2:, :, n2c:] += sA / (2 * c)
    alpha = np.zeros((3, 4, 4), complex); alpha[:, :2, 2:] = PAULI; alpha[:, 2:, :2] = PAULI
    t = np.zeros((npt, 3, 3))
    for b in range(3):
        pc = phi.conj()
        rho = np.einsum('xpn,ypn->pxy', phi @ dm1[b], pc, optimize=True)
        x = np.einsum('xpn,ypn->pxy', phi1[b] @ D0, pc, optimize=True)
        rho = rho + x + x.conj().transpose(0, 2, 1)
        for a in range(3):
            t[:, a, b] = (c * np.einsum('xy,pyx->p', alpha[a], rho)).real
    return t

def scalar_spin(dsl):
    p = (U @ dsl @ U.conj().T).reshape(2, ns, 2, ns)
    n = p[0, :, 0, :] + p[1, :, 1, :]
    s = np.array([np.einsum('sktl,ts->kl', p, PAULI[m]) for m in range(3)])
    return n, s

def tensor_scalar(dm1, xyz, mb, gauge):
    london = gauge is None
    G = np.zeros(3) if london else np.asarray(gauge, float)
    ao = mol.eval_gto('GTOval_sph_deriv1', xyz); phi, dphi = ao[0], ao[1:]
    n0, s0 = scalar_spin(D0[n2c:, :n2c])
    print('   |Im n0| %.1e |Re s0| %.1e (zero by time reversal)' % (abs(n0.imag).max(), abs(s0.real).max()))
    N0, S0 = n0.real, s0.imag
    t = np.zeros((len(xyz), 3, 3))
    rk = xyz[:, None, :] - (Rs[None] if london else G[None, None])            # (p, k, 3)
    for b in range(3):
        n1, s1 = scalar_spin(dm1[b, n2c:, :n2c]); A, B = n1.imag, s1.real
        eb = np.eye(3)[b]
        Rxr = np.cross(Rs[None], xyz[:, None, :])[:, :, b] if london else np.zeros((len(xyz), ns))
        ebxr = np.cross(eb[None, None], rk)                                    # (p, k, 3)
        for a in range(3):
            v = np.einsum('kl,pl,pk->p', A, phi, dphi[a])
            v += np.einsum('mn,nkl,pl,mpk->p', EPS[a], B, phi, dphi)
            # London phases: [(R_l - R_k) x r]_b phi_l d phi_k
            v += 0.5 * (np.einsum('kl,pl,pk->p', N0, phi * Rxr, dphi[a]) - np.einsum('kl,pl,pk->p', N0, phi, dphi[a] * Rxr))
            v -= 0.5 * (np.einsum('mn,nkl,pl,mpk->p', EPS[a], S0, phi * Rxr, dphi)
                        - np.einsum('mn,nkl,pl,mpk->p', EPS[a], S0, phi, dphi * Rxr[None]))
            if mb == 'RMB':
                v += 0.5 * np.einsum('kl,pl,pk->p', N0, phi, phi * ebxr[:, :, a])
                v -= 0.5 * np.einsum('mn,nkl,pl,pkm->p', EPS[a], S0, phi, phi[:, :, None] * ebxr)
            t[:, a, b] = v
    return t

grids = dft.gen_grid.Grids(mol); grids.level = 5; grids.build()
xyz, w = grids.coords, grids.weights
print('grid', len(w))
# HOF/6-31G with the level 5 grid; the shielding is +alpha^2 int r x T / r^3
TOL_POINT, TOL_SIGMA = 1e-11, 2e-4      # au, ppm
failed = []
pts = np.array([r + s for r in mol.atom_coords() for s in ([0.31, 0.17, -0.23], [-0.42, 0.29, 0.37])])
for mb, gauge in (('RKB', (0., 0., 0.)), ('RMB', (0.3, -0.2, 0.5)), ('RKB', None), ('RMB', None)):
    dm1, sig = response(mb, gauge)
    print(mb, 'common origin %s' % (gauge,) if gauge is not None else 'London')
    t4 = tensor_4c(dm1, pts, mb, gauge); ts = tensor_scalar(dm1, pts, mb, gauge)
    print('   pointwise: max|T| %.4f, scalar-spin vs 4c trace %.1e' % (abs(t4).max(), abs(t4 - ts).max()))
    num = np.zeros_like(sig)
    blk = 20000
    acc = np.zeros((mol.natm, 3, 3))
    for i0 in range(0, len(w), blk):
        x = xyz[i0:i0 + blk]; T = tensor_4c(dm1, x, mb, gauge)
        for k in range(mol.natm):
            d = x - mol.atom_coord(k); r3 = np.linalg.norm(d, axis=1) ** 3
            for b in range(3):
                acc[k, b] += np.einsum('p,pm->m', w[i0:i0 + blk] / r3, np.cross(d, T[:, :, b]))
    num = acc / c ** 2 * 1e6
    print('   shieldings: analytic iso', np.einsum('kii->k', sig) / 3)
    err_t, err_s = abs(t4 - ts).max(), abs(num - sig).max()
    ok = np.isfinite(t4).all() and np.isfinite(num).all() and err_t <= TOL_POINT and err_s <= TOL_SIGMA
    print('   integrated - analytic shieldings, all elements: max %.2e ppm   %s' % (err_s, 'ok' if ok else 'FAILED'))
    if not ok:
        failed.append((mb, gauge))
sys.exit('FAILED: %s' % failed if failed else 0)
