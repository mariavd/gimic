#!/usr/bin/env python3
"""
pyscf2gimic: write GIMIC input (MOL and XDENS) from a PySCF calculation.

GIMIC needs the AO density matrix and the three GIAO magnetically perturbed
AO density matrices. PySCF computes the latter with the NMR module of the
pyscf-properties extension (pip install pyscf pyscf-properties).

Closed-shell RHF and RKS only (hybrid and pure functionals). Spherical and
Cartesian basis sets both work: spherical densities are written in the
equivalent Cartesian basis, which is what GIMIC reads.

Command line:
    pyscf2gimic.py molecule.xyz --basis def2-tzvp --xc b3lyp [--charge 0]
    pyscf2gimic.py molecule.xyz --basis def2-tzvp --hf

From Python, after an SCF calculation `mf`:
    import pyscf2gimic
    pyscf2gimic.run(mf, outdir='.')   # solves the GIAO response and writes MOL, XDENS

Validated on benzene B3LYP/def2-TZVP against the Turbomole data in
test/benzene: the current density on two planes agrees to 1% and the
ring-current strength is 12.04 nA/T (Turbomole: 11.80 nA/T).
"""
import argparse
import os
from functools import reduce

import numpy as np
from pyscf import dft, gto, lib, scf

# Cartesian component order of GIMIC's TURBOMOLE mode (gtodefs.f90)
TM_COMPS = {
    0: [(0, 0, 0)],
    1: [(1, 0, 0), (0, 1, 0), (0, 0, 1)],
    2: [(2, 0, 0), (0, 2, 0), (0, 0, 2), (1, 1, 0), (1, 0, 1), (0, 1, 1)],
    3: [(3, 0, 0), (0, 3, 0), (0, 0, 3), (2, 1, 0), (2, 0, 1), (1, 2, 0),
        (0, 2, 1), (1, 0, 2), (0, 1, 2), (1, 1, 1)],
    4: [(4, 0, 0), (0, 4, 0), (0, 0, 4), (3, 1, 0), (3, 0, 1), (1, 3, 0),
        (0, 3, 1), (1, 0, 3), (0, 1, 3), (2, 2, 0), (2, 0, 2), (0, 2, 2),
        (2, 1, 1), (1, 2, 1), (1, 1, 2)],
    5: [(5, 0, 0), (0, 5, 0), (0, 0, 5), (4, 1, 0), (4, 0, 1), (1, 4, 0),
        (0, 4, 1), (1, 0, 4), (0, 1, 4), (3, 2, 0), (3, 0, 2), (2, 3, 0),
        (0, 3, 2), (2, 0, 3), (0, 2, 3), (3, 1, 1), (1, 3, 1), (1, 1, 3),
        (2, 2, 1), (2, 1, 2), (1, 2, 2)],
}


def _pyscf_comps(l):
    """Cartesian component order of PySCF/libcint."""
    return [(i, j, l - i - j) for i in range(l, -1, -1) for j in range(l - i, -1, -1)]


def _gen_vind(mf, mo_coeff, mo_occ):
    """Induced potential for the GIAO CPHF/CPKS equations.

    Replaces pyscf.prop.nmr.rhf.gen_vind: pyscf-properties 0.1.0 assumes the
    Krylov solver passes exactly three trial vectors, which recent PySCF
    versions no longer do (ValueError: cannot reshape array ...)."""
    vresp = mf.gen_response(singlet=True, hermi=2)
    orbo = mo_coeff[:, mo_occ > 0]
    nocc = orbo.shape[1]
    nmo = mo_coeff.shape[1]

    def vind(mo1):
        dm1 = np.asarray([reduce(np.dot, (mo_coeff, x * 2, orbo.T))
                          for x in mo1.reshape(-1, nmo, nocc)])
        dm1 = dm1 - dm1.transpose(0, 2, 1)
        v1 = lib.einsum('xpq,pi,qj->xij', vresp(dm1), mo_coeff, orbo)
        return v1.reshape(mo1.shape)
    return vind


def solve_giao_response(mf):
    """First-order GIAO MO coefficients mo10, shape (3, nmo, nocc)."""
    from pyscf.prop import nmr
    import pyscf.prop.nmr.rhf as nmr_rhf
    nmr_rhf.gen_vind = _gen_vind
    if isinstance(mf, dft.rks.KohnShamDFT):
        nmrobj = nmr.RKS(mf)
    else:
        nmrobj = nmr.RHF(mf)
    nmrobj.cphf = True
    mo10, _ = nmrobj.solve_mo1()
    return mo10


def perturbed_densities(mf, mo10):
    """dD/dB_x,y,z in the AO basis (imaginary part, antisymmetric), PySCF convention."""
    occ = mf.mo_occ > 0
    c, co = mf.mo_coeff, mf.mo_coeff[:, occ]
    d = np.array([reduce(np.dot, (c, x * 2, co.T)) for x in mo10])
    return d - d.transpose(0, 2, 1)


def _shells(mol):
    """Contracted functions as (atom, l, shell, contraction), per atom, by l."""
    blocks = [(mol.bas_atom(ib), mol.bas_angular(ib), ib, ic)
              for ib in range(mol.nbas) for ic in range(mol.bas_nctr(ib))]
    blocks.sort(key=lambda b: (b[0], b[1]))   # stable: keeps the shell order within l
    return blocks


def _gimic_order_and_scale(mol, blocks):
    """AO permutation into GIMIC's TURBOMOLE order, and the factor k with
    chi_GIMIC = k * chi_PySCF for each Cartesian AO.

    GIMIC normalises each contracted x^l function to <x^l|x^l> = (2l-1)!!
    (basis.f90), and every Cartesian component of a shell shares that factor,
    as in PySCF; only the per-shell constant differs."""
    s = mol.intor('int1e_ovlp_cart')
    ao_loc = mol.ao_loc_nr()
    scale = np.ones(mol.nao)
    for _, l, ib, ic in blocks:
        nc = (l + 1) * (l + 2) // 2
        p0 = ao_loc[ib] + ic * nc
        dfac = float(np.prod(np.arange(2 * l - 1, 0, -2))) if l > 0 else 1.0
        scale[p0:p0 + nc] = np.sqrt(dfac / s[p0, p0])   # x^l is PySCF's first component
    order = []
    for lval in range(max(b[1] for b in blocks) + 1):   # all s, then all p, ...
        for _, l, ib, ic in blocks:
            if l != lval:
                continue
            if l not in TM_COMPS:
                raise NotImplementedError('GIMIC supports up to h functions')
            nc = (l + 1) * (l + 2) // 2
            p0 = ao_loc[ib] + ic * nc
            comps = _pyscf_comps(l)
            order += [p0 + comps.index(t) for t in TM_COMPS[l]]
    return np.array(order), scale


def write_mol(mol, blocks, path):
    """GIMIC MOL file (Turbomole flavour), coordinates in bohr."""
    out = ["INTGRL        1    0    1    0    0    0    0    0    0",
           "TURBOMOLE",
           "              Generated by pyscf2gimic",
           f"{mol.natm:d}    0            0.10E-08              0    0",
           "9999.00      3.00"]
    for ia in range(mol.natm):
        bl = [b for b in blocks if b[0] == ia]
        lmax = max(b[1] for b in bl)
        counts = [sum(1 for b in bl if b[1] == l) for l in range(lmax + 1)]
        out.append(f"{mol.atom_charge(ia):.1f}    1 {lmax + 1} " + " ".join(map(str, counts)))
        x, y, z = mol.atom_coord(ia)
        # older GIMIC versions read this line in fixed columns: symbol 1-2, index 3-4,
        # coordinates from 5, so keep the layout of turbo2gimic
        out.append(f"{mol.atom_pure_symbol(ia):>2s} 1 {x:18.12f} {y:18.12f} {z:18.12f}")
        for _, l, ib, ic in bl:
            exps = mol.bas_exp(ib)
            coefs = mol.bas_ctr_coeff(ib)[:, ic]   # for normalised primitives
            out.append(f"     {len(exps)}  1")
            for e, c in zip(exps, coefs):
                out.append(f"  {e:20.10f}  {c:18.10f}")
    with open(path, 'w') as f:
        f.write("\n".join(out) + "\n")


def write_xdens(dms, path):
    """XDENS: D, then dD/dBx, dD/dBy, dD/dBz, each n*n values in Fortran order."""
    with open(path, 'w') as f:
        for d in dms:
            np.savetxt(f, d.T.reshape(-1), fmt='%22.14E')
            f.write("\n")


def write_gimic(mf, mo10, outdir='.'):
    """Write MOL and XDENS from a converged closed-shell SCF and its GIAO response."""
    if not isinstance(mf, scf.hf.RHF) or isinstance(mf, scf.rohf.ROHF):
        raise NotImplementedError('pyscf2gimic handles closed-shell RHF/RKS only')
    mol = mf.mol
    d0 = mf.make_rdm1()
    d1 = perturbed_densities(mf, mo10)
    if not mol.cart:
        c = mol.cart2sph_coeff()            # chi_sph = chi_cart @ c
        d0 = c @ d0 @ c.T
        d1 = np.array([c @ x @ c.T for x in d1])
        mol = mol.copy()
        mol.cart = True
        mol.build(False, False)
    blocks = _shells(mol)
    order, scale = _gimic_order_and_scale(mol, blocks)

    def to_gimic(d):
        return (d / np.outer(scale, scale))[np.ix_(order, order)]
    # GIMIC's perturbed densities are -2 times PySCF's dD/dB (same as the
    # factor 2 that Gaussian2gimic applies to Gaussian's P1, opposite sign)
    dms = [to_gimic(d0)] + [-2.0 * to_gimic(x) for x in d1]
    os.makedirs(outdir, exist_ok=True)
    write_mol(mol, blocks, os.path.join(outdir, 'MOL'))
    write_xdens(dms, os.path.join(outdir, 'XDENS'))


def run(mf, outdir='.'):
    """Solve the GIAO response of a converged SCF and write MOL and XDENS."""
    if not mf.converged:
        raise RuntimeError('SCF not converged')
    write_gimic(mf, solve_giao_response(mf), outdir)


def main():
    p = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    p.add_argument('xyz', help='geometry in Angstrom (xyz file)')
    p.add_argument('--basis', default='def2-tzvp')
    p.add_argument('--xc', default='b3lyp', help='functional (ignored with --hf)')
    p.add_argument('--hf', action='store_true', help='Hartree-Fock instead of DFT')
    p.add_argument('--charge', type=int, default=0)
    p.add_argument('--cart', action='store_true', help='Cartesian basis functions')
    p.add_argument('-o', '--outdir', default='.')
    a = p.parse_args()
    mol = gto.M(atom=a.xyz, basis=a.basis, charge=a.charge, cart=a.cart, verbose=4)
    if mol.spin != 0:
        p.error('open-shell molecules are not supported yet')
    if a.hf:
        mf = scf.RHF(mol)
    else:
        mf = dft.RKS(mol)
        mf.xc = a.xc
    mf.conv_tol = 1e-10
    mf.kernel()
    run(mf, a.outdir)
    print(f'Wrote {os.path.join(a.outdir, "MOL")} and {os.path.join(a.outdir, "XDENS")}')


if __name__ == '__main__':
    main()
