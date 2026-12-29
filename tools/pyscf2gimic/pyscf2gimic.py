#!/usr/bin/env python3
"""
pyscf2gimic: write GIMIC input (MOL and XDENS) from a PySCF calculation.

GIMIC needs the AO density matrix and the three GIAO magnetically perturbed
AO density matrices. PySCF computes the latter with the NMR module of the
pyscf-properties extension (pip install pyscf pyscf-properties).

Closed-shell RHF and RKS, and open-shell UHF and UKS (hybrid and pure
functionals; no ROHF). For an open shell XDENS holds the four alpha matrices
and then the four beta ones: run GIMIC with openshell=true. Spherical and
Cartesian basis sets both work: spherical densities are written in the
equivalent Cartesian basis, which is what GIMIC reads.

Command line:
    pyscf2gimic.py molecule.xyz --basis def2-tzvp --xc b3lyp [--charge 0]
    pyscf2gimic.py molecule.xyz --basis def2-tzvp --hf

From Python, after an SCF calculation `mf`:
    import pyscf2gimic
    pyscf2gimic.run(mf, outdir='.')   # solves the GIAO response and writes MOL, XDENS

Orbital contributions (closed shell): --orbitals "pi=17,20-21;sigma=1-16,18,19"
writes MOL and XDENS of each group of occupied orbitals to XDENSes/<name>/;
--occ-block canonical uses perturbed canonical orbitals instead of the
symmetric occupied-occupied coefficients (see orbital_coefficients).

Validated on benzene B3LYP/def2-TZVP against the Turbomole data in
test/benzene: the current density on two planes agrees to 1% and the
ring-current strength is 12.04 nA/T (Turbomole: 11.80 nA/T).
"""
import argparse
import contextlib
import os
import sys
import tempfile
from pathlib import Path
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


def _vxc_giao_compat(orig):
    """pyscf-properties 0.1.0 asks the grid loop for min(block, ngrids) points
    per block, which recent PySCF versions reject unless it is a multiple of
    their block size (AssertionError in block_loop, for small molecules).
    Limit the memory it sees so that it picks a multiple below ngrids."""
    from pyscf.dft import numint

    def get_vxc_giao(ni, mol, grids, xc_code, dms, max_memory=2000, verbose=None, **kwargs):
        nblk = max(1, len(grids.weights) // numint.BLKSIZE)
        limit = (nblk + 0.5) * numint.BLKSIZE * 12 * 8 * mol.nao / 1e6
        return orig(ni, mol, grids, xc_code, dms, min(max_memory, limit), verbose, **kwargs)
    return get_vxc_giao


@contextlib.contextmanager
def _compat_patches():
    """The replacements that pyscf-properties 0.1.0 needs, for the duration
    of one response solve only: the helpers of pyscf.prop.nmr are restored on
    exit, so that other properties computed in the same interpreter are not
    changed by an export."""
    import pyscf.prop.nmr.rhf as nmr_rhf
    import pyscf.prop.nmr.uhf as nmr_uhf
    import pyscf.prop.nmr.rks as nmr_rks
    saved = (nmr_rhf.gen_vind, nmr_uhf.gen_vind, nmr_rks.get_vxc_giao)
    nmr_rhf.gen_vind = _gen_vind
    nmr_uhf.gen_vind = _gen_vind_uhf
    nmr_rks.get_vxc_giao = _vxc_giao_compat(saved[2])
    try:
        yield
    finally:
        nmr_rhf.gen_vind, nmr_uhf.gen_vind, nmr_rks.get_vxc_giao = saved


def check_field_free_reference(mf):
    """XDENS holds the linear response of a real, field-free reference. A
    finite-field calculation (London orbitals of pyscf.london, or complex
    orbitals from an SCF in an explicit field) is refused here: its file is
    XDENS_FF, written by xdensff.py."""
    for cls in type(mf).__mro__:
        if (cls.__module__ + '.').startswith('pyscf.london.'):
            raise NotImplementedError(
                'a finite-field London SCF object (pyscf.london) has no linear-response '
                'XDENS; export it with xdensff.export_london (XDENS_FF)')
    mo = mf.mo_coeff
    for c in (mo if isinstance(mo, (tuple, list)) else [mo]):
        c = np.asarray(c)
        if np.iscomplexobj(c) and abs(c.imag).max() > 1e-10:
            raise NotImplementedError(
                'complex orbitals: XDENS needs a real field-free reference; '
                'a finite-field calculation is exported with xdensff.py (XDENS_FF)')


def _gen_vind_uhf(mf, mo_coeff, mo_occ):
    """As _gen_vind, for UHF/UKS: pyscf-properties 0.1.0 fails when the
    numbers of alpha and beta electrons differ."""
    vresp = mf.gen_response(hermi=2)
    orbo = [mo_coeff[s][:, mo_occ[s] > 0] for s in (0, 1)]
    nocca = orbo[0].shape[1]
    nmo = mo_coeff[0].shape[1]

    def vind(mo1):
        nset = mo1.shape[0]
        part = (mo1[:, :nocca * nmo].reshape(nset, nmo, nocca),
                mo1[:, nocca * nmo:].reshape(nset, nmo, -1))
        dm1 = []
        for s in (0, 1):
            d = np.einsum('pq,xqi,ri->xpr', mo_coeff[s], part[s], orbo[s])
            dm1.append(d - d.transpose(0, 2, 1))
        v1ao = vresp(np.asarray(dm1))
        v1 = [lib.einsum('xpq,pi,qj->xij', v1ao[s], mo_coeff[s], orbo[s]).reshape(nset, -1)
              for s in (0, 1)]
        return np.hstack(v1).ravel()
    return vind


def is_open_shell(mf):
    return isinstance(mf, scf.uhf.UHF)


TAU_GAUGES = ('dobson', 'ms')


def _set_tau_gauge(nmrobj, mf, tau_gauge):
    """Meta-GGA functionals: choose the gauge-invariant kinetic energy density.
    Needs a pyscf-properties with meta-GGA shieldings (attribute tau_gauge)."""
    if not isinstance(mf, dft.rks.KohnShamDFT) or mf._numint._xc_type(mf.xc) != 'MGGA':
        return
    if tau_gauge not in TAU_GAUGES:
        raise ValueError("tau_gauge must be 'dobson' or 'ms'")
    if not hasattr(nmrobj, 'tau_gauge'):
        raise NotImplementedError(
            'this pyscf-properties has no magnetic response for meta-GGA functionals; '
            'use the fork https://github.com/mariavd/pyscf-properties (PYSCF_EXT_PATH)')
    nmrobj.tau_gauge = tau_gauge


def solve_giao_response(mf, tau_gauge='dobson', with_energies=False):
    """First-order GIAO MO coefficients mo10, shape (3, nmo, nocc); for
    UHF/UKS the pair (alpha, beta). tau_gauge: for meta-GGA functionals,
    'dobson' (tau - |j_p|^2/2n, the response couples to the induced current
    density) or 'ms' (tau with the vector potential of the external field).
    with_energies: return (mo10, mo_e10), with the first-order orbital-energy
    matrix of the occupied orbitals (see orbital_coefficients)."""
    from pyscf.prop import nmr
    check_field_free_reference(mf)
    if is_open_shell(mf):
        nmrobj = nmr.UKS(mf) if isinstance(mf, dft.rks.KohnShamDFT) else nmr.UHF(mf)
    elif isinstance(mf, dft.rks.KohnShamDFT):
        nmrobj = nmr.RKS(mf)
    else:
        nmrobj = nmr.RHF(mf)
    nmrobj.cphf = True
    _set_tau_gauge(nmrobj, mf, tau_gauge)
    with _compat_patches():
        mo10, mo_e10 = nmrobj.solve_mo1()
    if with_energies:
        return mo10, mo_e10
    return mo10


def perturbed_densities(mf, mo10):
    """dD/dB_x,y,z in the AO basis (imaginary part, antisymmetric), PySCF convention."""
    if is_open_shell(mf):
        # per spin, in the same convention: the two add up to the
        # closed-shell matrices when alpha and beta are equal
        out = []
        for s in (0, 1):
            c, co = mf.mo_coeff[s], mf.mo_coeff[s][:, mf.mo_occ[s] > 0]
            d = np.array([reduce(np.dot, (c, x, co.T)) for x in mo10[s]])
            out.append(d - d.transpose(0, 2, 1))
        return out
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
                # all digits: ten decimals limited the current to about 1e-10
                out.append(f"  {e:24.16e}  {c:24.16e}")
    with open(path, 'w') as f:
        f.write("\n".join(out) + "\n")


def write_xdens(dms, path, header=""):
    """XDENS: D, then dD/dBx, dD/dBy, dD/dBz, each n*n values in Fortran order."""
    with open(path, 'w') as f:
        f.write(header)
        for d in dms:
            np.savetxt(f, d.T.reshape(-1), fmt='%22.14E')
            f.write("\n")


def _to_gimic(mf):
    """Returns (mol_cart, blocks, f) where f maps an AO matrix of mf.mol to
    GIMIC's Cartesian basis, order and normalisation."""
    mol = mf.mol
    c = None
    if not mol.cart:
        c = mol.cart2sph_coeff()            # chi_sph = chi_cart @ c
        mol = mol.copy()
        mol.cart = True
        mol.build(False, False)
    blocks = _shells(mol)
    order, scale = _gimic_order_and_scale(mol, blocks)

    def f(d):
        if c is not None:
            d = c @ d @ c.T
        return (d / np.outer(scale, scale))[np.ix_(order, order)]
    return mol, blocks, f


def _check_closed_shell(mf, what='the densities of nuclear moments'):
    if not isinstance(mf, scf.hf.RHF) or isinstance(mf, scf.rohf.ROHF):
        raise NotImplementedError(what + ' are for closed-shell RHF/RKS only')
    if not mf.converged:
        raise RuntimeError('SCF not converged')
    check_field_free_reference(mf)


def _check_nuclear_reference(mf):
    """Closed-shell RHF/RKS, or UHF/UKS for molecules with unpaired
    electrons (the response at fixed spin projection)."""
    if isinstance(mf, scf.rohf.ROHF) or not isinstance(mf, (scf.hf.RHF, scf.uhf.UHF)):
        raise NotImplementedError('the densities of nuclear moments are for RHF/RKS and '
                                  'UHF/UKS only')
    if not mf.converged:
        raise RuntimeError('SCF not converged')
    check_field_free_reference(mf)


def _total_density(mf):
    d = mf.make_rdm1()
    return d[0] + d[1] if is_open_shell(mf) else d


def _check_reference(mf):
    if isinstance(mf, scf.rohf.ROHF) or not isinstance(mf, (scf.hf.RHF, scf.uhf.UHF)):
        raise NotImplementedError('pyscf2gimic handles RHF/RKS and UHF/UKS only')
    if not mf.converged:
        raise RuntimeError('SCF not converged')
    check_field_free_reference(mf)


def _check_uniform_target(outdir):
    if (Path(outdir) / 'XDENS_NUC').exists():
        raise FileExistsError('XDENS_NUC already exists. Use a fresh output directory '
                              'or regenerate both responses with --nuclei.')


def write_gimic(mf, mo10, outdir='.'):
    """Write MOL and XDENS from a converged SCF and its GIAO response. For
    UHF/UKS XDENS holds D, dD/dBx, dD/dBy, dD/dBz of the alpha electrons and
    then those of the beta electrons (openshell=true in GIMIC)."""
    _check_reference(mf)
    _check_uniform_target(outdir)
    mol, blocks, f = _to_gimic(mf)
    # GIMIC's perturbed densities are -2 times PySCF's dD/dB (same as the
    # factor 2 that Gaussian2gimic applies to Gaussian's P1, opposite sign)
    if is_open_shell(mf):
        # GIMIC halves the perturbed matrices of an open-shell file when it
        # reads them (the convention of TURBOMOLE's mpshift): twice more here
        d0 = mf.make_rdm1()
        d1 = perturbed_densities(mf, mo10)
        dms = []
        for s in (0, 1):
            dms += [f(d0[s])] + [-4.0 * f(x) for x in d1[s]]
    else:
        dms = [f(mf.make_rdm1())] + [-2.0 * f(x) for x in perturbed_densities(mf, mo10)]
    os.makedirs(outdir, exist_ok=True)
    write_mol(mol, blocks, os.path.join(outdir, 'MOL'))
    write_xdens(dms, os.path.join(outdir, 'XDENS'))


def nuclear_perturbed_densities(mf, atoms):
    """Response of the density to the magnetic moments of the nuclei `atoms`
    (0-based): the paramagnetic spin-orbit (PSO) perturbation
    (r_K x p) / r_K^3, without the factor alpha^2. Returns an array
    (len(atoms), 3, nao, nao) in the convention of perturbed_densities().

    The PSO operator needs no London orbitals, so the result does not depend
    on a gauge origin."""
    from pyscf.prop import ssc
    from pyscf.prop.ssc import rhf as ssc_rhf
    if is_open_shell(mf):
        # alpha and beta respond separately; the current of the orbital
        # coupling needs their sum only
        from pyscf.prop.ssc import uhf as ssc_uhf
        sscobj = ssc.UKS(mf) if isinstance(mf, dft.rks.KohnShamDFT) else ssc.UHF(mf)
        sscobj.cphf = True
        sscobj.conv_tol = 1e-11
        h1 = ssc_uhf.make_h1_pso(mf.mol, mf.mo_coeff, mf.mo_occ, list(atoms))
        mo1, _ = ssc_uhf.solve_mo1(sscobj, h1=h1)
        d = 0
        for s in (0, 1):
            occ = mf.mo_occ[s] > 0
            co, cv = mf.mo_coeff[s][:, occ], mf.mo_coeff[s][:, ~occ]
            m = np.asarray(mo1[s]).reshape(len(atoms), 3, cv.shape[1], co.shape[1])
            d = d + np.einsum('pa,kxai,qi->kxpq', cv, m, co)
        return d - d.transpose(0, 1, 3, 2)
    if isinstance(mf, dft.rks.KohnShamDFT):
        sscobj = ssc.RKS(mf)
    else:
        sscobj = ssc.RHF(mf)
    sscobj.cphf = True
    occ = mf.mo_occ > 0
    c = mf.mo_coeff
    co, cv = c[:, occ], c[:, ~occ]
    h1 = np.asarray(ssc_rhf.make_h1_pso(mf.mol, c, mf.mo_occ, list(atoms)))
    mo1, _ = ssc_rhf.solve_mo1(sscobj, h1=h1)
    mo1 = np.asarray(mo1).reshape(len(atoms), 3, cv.shape[1], co.shape[1])
    d = np.einsum('pa,kxai,qi->kxpq', cv, mo1 * 2, co)
    return d - d.transpose(0, 1, 3, 2)


def write_gimic_nuclear(mf, atoms, outdir='.', fname='XDENS_NUC'):
    """Write MOL and the densities for currents induced by nuclear magnetic
    moments: a line with the number of nuclei, a line with their indices
    (1-based, the order of MOL), then the density matrix and three perturbed
    density matrices (m_x, m_y, m_z) per nucleus, each as in XDENS. For
    UHF/UKS the matrices are the sums of alpha and beta, in the same
    closed-shell layout: read the file with openshell=false."""
    _check_nuclear_reference(mf)
    mol, blocks, f = _to_gimic(mf)
    d1 = nuclear_perturbed_densities(mf, atoms)
    dms = [f(_total_density(mf))] + [-2.0 * f(x) for k in range(len(atoms)) for x in d1[k]]
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    target = outdir / fname
    if target.resolve() in ((outdir / 'MOL').resolve(), (outdir / 'XDENS').resolve()):
        raise ValueError('Nuclear densities need a separate file')
    with tempfile.TemporaryDirectory(dir=outdir) as tmp:
        molfile = Path(tmp) / 'MOL'
        write_mol(mol, blocks, molfile)
        # Allow adding a nuclear response to the same SCF calculation.
        # A standalone nuclear export must not invalidate an existing XDENS.
        uniform = outdir / 'XDENS'
        if uniform.exists():
            existing = outdir / 'MOL'
            if not existing.exists() or existing.read_bytes() != molfile.read_bytes():
                raise ValueError('MOL differs from the existing calculation. Use a fresh directory.')
            # an open-shell XDENS starts with the alpha density
            first = f(mf.make_rdm1()[0]) if is_open_shell(mf) else dms[0]
            with uniform.open() as fh:
                for column in first.T:
                    saved = np.fromiter((float(fh.readline()) for _ in column), dtype=float)
                    if not np.allclose(saved, column, rtol=1e-10, atol=1e-12):
                        raise ValueError('XDENS has a different ground state. Use a fresh directory.')
        header = '%d\n%s\n' % (len(atoms), ' '.join(str(a + 1) for a in atoms))
        write_xdens(dms, Path(tmp) / 'nuclear', header)
        os.replace(Path(tmp) / 'nuclear', target)
        os.replace(molfile, outdir / 'MOL')


SD_COMPONENTS = ((0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2))


def nuclear_spin_densities(mf, atoms, parts='fc'):
    """Spin densities that the magnetic moments of the nuclei `atoms`
    (0-based) induce in a closed-shell molecule: the triplet responses to
    the operators O s_z of the nucleus, without the factors alpha^2 and
    g_e / 2 (PySCF's operators have g_e = 2):

        parts='fc'    O = (8 pi / 3) delta(r_K), the Fermi-contact operator
        parts='full'  that one and the six components of the spin-dipole
                      operator T_ab = (3 r_a r_b - r^2 delta_ab) / r^5,
                      r from the nucleus, in the order xx, xy, xz, yy, yz, zz

    Returns an array (len(atoms), 1 or 7, nao, nao) of real symmetric
    matrices D with

        rho_alpha(r) - rho_beta(r) = sum_pq D_pq chi_p(r) chi_q(r)

    The same operators of another nucleus L, acting on these spin densities,
    give the spin part of the reduced spin-spin coupling tensor: with
    n_cb = n^FC delta_cb + n^T_cb for the moment component b of K,

        K_LK(a,b) = alpha^4 [ (8 pi / 3) n_ab(R_L)
                              + sum_c int T_ac(r - R_L) n_cb(r) d^3r ]

    which is what pyscf.prop.ssc make_fcsd computes (make_fc: the first
    term with n^FC alone).

    The responses are solved with the triplet kernel. Hartree-Fock is close
    to or beyond a triplet instability for many molecules with multiple
    bonds; the equations then converge slowly or to useless numbers, and
    DFT is the better choice."""
    if parts not in ('fc', 'full'):
        raise ValueError("parts: 'fc' or 'full'")
    from pyscf.prop import ssc
    from pyscf.prop.ssc import rhf as ssc_rhf
    if is_open_shell(mf):
        return _nuclear_spin_densities_open(mf, atoms, parts)
    if isinstance(mf, dft.rks.KohnShamDFT):
        sscobj = ssc.RKS(mf)
    else:
        sscobj = ssc.RHF(mf)
    sscobj.cphf = True
    sscobj.conv_tol = 1e-10
    occ = mf.mo_occ > 0
    c = mf.mo_coeff
    co, cv = c[:, occ], c[:, ~occ]
    out = []
    for ia in atoms:
        # one operator at a time: the solver takes one convergence threshold
        # for all right-hand sides, and the operators of H and of a heavy
        # nucleus, or the contact and the dipole operator, differ by orders
        # of magnitude
        ops = [('Fermi-contact', np.asarray(ssc_rhf.make_h1_fc(mf.mol, c, mf.mo_occ, [ia]))[0])]
        if parts == 'full':
            # PySCF's integrals are T_ab + (8 pi / 3) delta(r_K) delta_ab
            fcsd = ssc_rhf._get_integrals_fcsd(mf.mol, ia)
            ao = mf.mol.eval_gto('GTOval', mf.mol.atom_coord(ia).reshape(1, 3))[0]
            contact = 8 * np.pi / 3 * np.outer(ao, ao)
            for a, b in SD_COMPONENTS:
                t = 0.5 * (fcsd[a, b] + fcsd[b, a])
                if a == b:
                    t = t - contact
                # 1/2: s = sigma / 2, as in make_h1_fcsd
                ops.append(('spin-dipole', 0.5 * cv.T @ t @ co))
        dms = []
        for name, h1 in ops:
            mo1 = _solve_triplet(sscobj, ssc_rhf, h1, '%s operator of atom %d' % (name, ia + 1))
            # rho_alpha - rho_beta = 2 sum_ai mo1_ai phi_a phi_i
            d = cv @ mo1 @ co.T
            dms.append(d + d.T)
        out.append(dms)
    return np.asarray(out)


def _nuclear_spin_densities_open(mf, atoms, parts):
    """nuclear_spin_densities() for UHF/UKS: the response to O s_z at the
    spin projection of the determinant. The alpha and beta orbitals respond
    to +O/2 and -O/2; unlike in a closed shell their densities do not change
    by opposite amounts, so the charge density responds too and the induced
    potential has its Coulomb term. The matrices returned are those of the
    change of rho_alpha - rho_beta in the normalisation of the closed-shell
    ones (identical for a closed-shell molecule run as UHF).

    For a doublet this is the direct (response) part of the coupling of the
    spin multiplet. The part that goes through the electron spin, the product
    of the two hyperfine couplings over kT, is not in it (GIMIC prints it
    with hyperfine=on)."""
    from pyscf.prop.ssc import rhf as ssc_rhf
    mol = mf.mol
    orbs = []
    for s in (0, 1):
        occ = mf.mo_occ[s] > 0
        e = mf.mo_energy[s]
        orbs.append((mf.mo_coeff[s][:, occ], mf.mo_coeff[s][:, ~occ],
                     1.0 / (e[~occ][:, None] - e[occ][None, :])))
    vresp = mf.gen_response(with_j=True, hermi=1)
    sign = (0.5, -0.5)                      # s_z = sigma_z / 2

    def densities(mo1):
        d = [cv @ m @ co.T for (co, cv, _), m in zip(orbs, mo1)]
        return np.array([x + x.T for x in d])

    def solve(t, what):
        """(e_a - e_i) x + v[x] = -h1 for both spins, by fixed-point
        iterations accelerated with a Krylov solver."""
        h1 = [f * cv.T @ t @ co for f, (co, cv, _) in zip(sign, orbs)]
        sizes = [h.size for h in h1]
        pack = lambda xs: np.concatenate([x.ravel() for x in xs])
        unpack = lambda x: [x[:sizes[0]].reshape(h1[0].shape), x[sizes[0]:].reshape(h1[1].shape)]

        def vind(x):
            v = vresp(densities(unpack(np.asarray(x).ravel())))
            return pack([cv.T @ v[k] @ co * eai for k, (co, cv, eai) in enumerate(orbs)])
        b = pack([-h * eai for h, (_, _, eai) in zip(h1, orbs)])
        x = np.zeros_like(b)
        rhs = b
        for _ in range(8):
            # PySCF's Krylov solver stops near a relative residual of 1e-7
            scale = np.linalg.norm(rhs)
            x = x + scale * np.asarray(lib.krylov(vind, rhs / scale, tol=1e-10, verbose=0,
                                                  max_cycle=200)).ravel()
            rhs = b - x - vind(x)
            res = np.linalg.norm(rhs) / np.linalg.norm(b)
            if res < 1e-11:
                break
        if not res < 1e-8:
            raise RuntimeError('The response to the %s did not converge (relative residual '
                               '%.1e).' % (what, res))
        d = densities(unpack(x))
        return 0.5 * (d[0] - d[1])

    out = []
    for ia in atoms:
        ao = mol.eval_gto('GTOval', mol.atom_coord(ia).reshape(1, 3))[0]
        contact = 8 * np.pi / 3 * np.outer(ao, ao)
        dms = [solve(contact, 'Fermi-contact operator of atom %d' % (ia + 1))]
        if parts == 'full':
            fcsd = ssc_rhf._get_integrals_fcsd(mol, ia)
            for a, b in SD_COMPONENTS:
                t = 0.5 * (fcsd[a, b] + fcsd[b, a])
                if a == b:
                    t = t - contact
                dms.append(solve(t, 'spin-dipole operator of atom %d' % (ia + 1)))
        out.append(dms)
    return np.asarray(out)


def _solve_triplet(sscobj, ssc_rhf, h1, what):
    """First-order orbitals (virtual x occupied) of the triplet response to
    the operator h1 s_z, refined to a relative residual below 1e-11."""
    mo1 = np.zeros_like(h1)
    rhs = h1
    # PySCF's Krylov solver stops at a relative residual of about 1e-7
    # whatever the threshold, and returns zero for a small right-hand side:
    # solve again for what is left, scaled to the size of h1
    scale = 1.0
    for _ in range(8):
        mo1 = mo1 + scale * np.asarray(ssc_rhf.solve_mo1_fc(sscobj, [rhs / scale])).reshape(h1.shape)
        res, rhs = _fc_residual(sscobj, mo1, h1)
        if res < 1e-11:
            break
        scale = np.linalg.norm(rhs) / np.linalg.norm(h1)
    if not res < 1e-8:
        raise RuntimeError('The triplet response to the %s did not converge (relative residual '
                           '%.1e). With Hartree-Fock this usually means a triplet instability; '
                           'use DFT.' % (what, res))
    return mo1


def _fc_residual(sscobj, mo1, h1):
    """Residual of mo1 in the triplet coupled-perturbed equations of
    pyscf.prop.ssc.rhf.solve_mo1_fc, mo1 + vind(mo1) = -h1 / (e_a - e_i):
    its norm relative to the right-hand side, and the operator h1 whose
    response is the correction to mo1."""
    mf = sscobj._scf
    occ = mf.mo_occ > 0
    co, cv = mf.mo_coeff[:, occ], mf.mo_coeff[:, ~occ]
    eai = 1.0 / (mf.mo_energy[~occ][:, None] - mf.mo_energy[occ][None, :])
    vresp = mf.gen_response(singlet=False, hermi=1)
    d = cv @ (2.0 * mo1) @ co.T
    v = cv.T @ vresp(d + d.T) @ co * eai
    r = mo1 + v + h1 * eai
    return np.linalg.norm(r) / np.linalg.norm(h1 * eai), r / eai


def write_gimic_nuclear_spin(mf, atoms, outdir='.', fname='XDENS_NUC_SPIN', parts='fc'):
    """Write the spin densities induced by nuclear magnetic moments for the
    spin part of the spin-spin coupling: a line with the number of nuclei,
    a line with their indices (1-based, the order of MOL), a line with the
    number of responses per nucleus (1: Fermi contact; 7: Fermi contact and
    the spin-dipole components xx, xy, xz, yy, yz, zz), then the density
    matrix and the response matrices of each nucleus, each as in XDENS. MOL must be the one of the same calculation (write_gimic_nuclear
    writes it)."""
    _check_nuclear_reference(mf)
    mol, blocks, f = _to_gimic(mf)
    d1 = nuclear_spin_densities(mf, atoms, parts)
    nresp = d1.shape[1]
    dms = [f(_total_density(mf))] + [f(x) for k in range(len(atoms)) for x in d1[k]]
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    target = outdir / fname
    if target.name in ('MOL', 'XDENS', 'XDENS_NUC'):
        raise ValueError('The spin densities need a separate file')
    header = '%d\n%s\n%d\n' % (len(atoms), ' '.join(str(a + 1) for a in atoms), nresp)
    with tempfile.TemporaryDirectory(dir=outdir) as tmp:
        write_xdens(dms, Path(tmp) / 'spin', header)
        os.replace(Path(tmp) / 'spin', target)


# --- orbital contributions to the current density --------------------------

OCC_BLOCKS = ('symmetric', 'canonical')
DEFAULT_ENERGY_WINDOW = 0.05     # hartree
DEGENERATE = 1.0e-6              # hartree
COUPLED = 1.0e-4                 # mo_e10 above this ties two occupied orbitals


class NearDegeneracyError(ValueError):
    """The canonical orbital contributions were asked for groups that
    separate nearly degenerate orbitals that the field couples."""


def orbital_coefficients(mf, mo10, mo_e10, occ_block='symmetric',
                         energy_window=DEFAULT_ENERGY_WINDOW):
    """First-order coefficients U (3, nmo, nocc) that define the first-order
    orbital of every occupied orbital i, psi_i^(1) = sum_p U_pi psi_p.

    The occupied-virtual rows are fixed by the response equations. The
    occupied-occupied rows are not: any choice with the same antisymmetric
    part gives the same total density.

    'symmetric': U_ji = -S1_ji/2, what PySCF returns and what the
        DensityDecomposition section of GIMIC uses for TURBOMOLE files
        (Nasibullin et al., Chem. Sci. 16, 8040 (2025)).
    'canonical': U_ji = (F1_ji - e_i S1_ji)/(e_i - e_j), the perturbed
        canonical orbitals. In terms of what PySCF returns,
        U_ji = -S1_ji/2 + mo_e10_ji/(e_i - e_j), where
        mo_e10_ji = F1_ji - (e_i + e_j) S1_ji/2. This diverges for
        degenerate orbitals that the field couples, so the second term is
        left out for pairs closer in energy than energy_window (hartree).
        That changes nothing in the density of a group as long as every
        such pair is either not coupled (|mo_e10_ji| below COUPLED) or has both
        orbitals in the same group, where the choice cancels. The export
        (write_orbital_groups) checks this with near_degenerate_splits and
        refuses groups for which it does not hold, so a mixture of the two
        definitions is never written.
    """
    if occ_block not in OCC_BLOCKS:
        raise ValueError('occ_block must be one of %s' % (OCC_BLOCKS,))
    u = np.array(mo10, dtype=float)
    if occ_block == 'symmetric':
        return u
    if energy_window < DEGENERATE:
        raise ValueError('energy_window must be at least %g hartree' % DEGENERATE)
    occ = np.where(mf.mo_occ > 0)[0]
    e = mf.mo_energy[occ]
    de = e[None, :] - e[:, None]                    # de[j, i] = e_i - e_j
    far = abs(de) > energy_window
    u[:, occ, :] += np.where(far, np.asarray(mo_e10) / np.where(far, de, 1.0), 0.0)
    return u


def near_degenerate_splits(mf, mo_e10, groups, energy_window=DEFAULT_ENERGY_WINDOW):
    """Pairs of occupied orbitals for which the canonical coefficients are
    not usable with these groups: closer in energy than energy_window,
    coupled by the field (|mo_e10| above COUPLED), and not together in one
    group. Returns a list of (direction 'x'|'y'|'z', i, j, |e_i - e_j|,
    |mo_e10_ji|) with i < j, 0-based positions among the occupied orbitals.
    groups: {name: [orbitals]}; orbitals in no group count as separated
    from every group."""
    occ = np.where(mf.mo_occ > 0)[0]
    e = mf.mo_energy[occ]
    nocc = len(occ)
    # a pair is together when every group holds both orbitals or neither
    together = np.ones((nocc, nocc), dtype=bool)
    for orbs in groups.values():
        inside = np.zeros(nocc, dtype=bool)
        inside[list(orbs)] = True
        together &= ~(inside[:, None] ^ inside[None, :])
    de = abs(e[None, :] - e[:, None])
    out = []
    for x, b in zip('xyz', abs(np.asarray(mo_e10))):
        bad = (de < energy_window) & (np.maximum(b, b.T) > COUPLED) & ~together
        for i, j in zip(*np.where(np.triu(bad, 1))):
            if any(i in orbs or j in orbs for orbs in groups.values()):
                out.append((x, int(i), int(j), float(de[i, j]), float(max(b[i, j], b[j, i]))))
    return out


def _near_degeneracy_message(splits, groups, energy_window):
    def where(i):
        names = [n for n, orbs in groups.items() if i in orbs]
        return 'group %s' % ', '.join(names) if names else 'in no group'
    pairs = {}
    for x, i, j, de, b in splits:
        p = pairs.setdefault((i, j), [de, '', 0.0])
        p[1] += x
        p[2] = max(p[2], b)
    lines = ['The canonical orbital contributions are not written: these groups separate occupied '
             'orbitals that are closer in energy than %g hartree and coupled by the field. The '
             'canonical first-order orbitals diverge as the energy difference goes to zero, so the '
             'currents of such groups are very large and cancel each other.' % energy_window]
    for (i, j), (de, xs, b) in sorted(pairs.items()):
        lines.append('  orbital %d (%s) and orbital %d (%s): %.4f hartree apart, field along %s, '
                     'coupling %.3f' % (i + 1, where(i), j + 1, where(j), de, ', '.join(xs), b))
    lines.append('Put the orbitals of each pair into the same group, or use --occ-block symmetric. '
                 '--energy-window changes the limit.')
    return '\n'.join(lines)


def open_couplings(mf, mo_e10, orbitals, occ_block='symmetric',
                   energy_window=DEFAULT_ENERGY_WINDOW):
    """The occupied orbitals outside the group (0-based positions among the
    occupied orbitals) that a member is still tied to, for each direction of
    the field: a list of three dicts {outside orbital: largest |mo_e10| with
    a member} for B along x, y and z. The current of a group for a field
    direction is free of the sources of the occupied-occupied block only
    when the dict of that direction is empty: mo_e10 between a member and
    an orbital outside is the source strength that the symmetric
    coefficients leave."""
    occ = np.where(mf.mo_occ > 0)[0]
    e = mf.mo_energy[occ]
    inside = np.zeros(len(occ), dtype=bool)
    inside[list(orbitals)] = True
    out = []
    for b in abs(np.asarray(mo_e10)):                # (nocc, nocc) per direction
        if occ_block == 'canonical':
            b = np.where(abs(e[None, :] - e[:, None]) > energy_window, 0.0, b)
        tied = {}
        for j in np.where(~inside)[0]:
            x = b[j, inside].max() if inside.any() else 0.0
            if x > COUPLED:
                tied[int(j)] = float(x)
        out.append(tied)
    return out


def orbital_densities(mf, u, orbitals):
    """[D, dD/dBx, dD/dBy, dD/dBz] of the listed occupied orbitals (0-based
    positions among the occupied orbitals) in the AO basis of mf.mol, PySCF
    convention, from the coefficients of orbital_coefficients."""
    occ = np.where(mf.mo_occ > 0)[0]
    c = mf.mo_coeff
    co = c[:, occ[list(orbitals)]]
    out = [2.0 * co @ co.T]
    for x in u:
        d = 2.0 * c @ x[:, list(orbitals)] @ co.T
        out.append(d - d.T)
    return out


def parse_orbital_groups(text, mf):
    """'pi=17,20-21;sigma=7-16,18,19' -> {'pi': [16, 19, 20], ...}; numbers
    count the occupied orbitals from 1 in order of energy. 'all' gives one
    group per orbital, with degenerate orbitals kept together (a single
    member of a degenerate set is arbitrary)."""
    occ = np.where(mf.mo_occ > 0)[0]
    nocc = len(occ)
    e = mf.mo_energy[occ]
    groups = {}
    if text.strip().lower() == 'all':
        start = 0
        for i in range(1, nocc + 1):
            if i == nocc or e[i] - e[i - 1] > DEGENERATE:
                name = 'mo_%d' % (start + 1) if i - start == 1 else 'mo_%d-%d' % (start + 1, i)
                groups[name] = list(range(start, i))
                start = i
        return groups
    for part in text.split(';'):
        if not part.strip():
            continue
        if '=' not in part:
            raise ValueError('orbital group %r: expected name=numbers' % part)
        name, rhs = (x.strip() for x in part.split('=', 1))
        if not name or name in groups or any(ch in name for ch in '/\\ '):
            raise ValueError('orbital group name %r is empty, repeated or not a directory name' % name)
        orbs = []
        for tok in rhs.split(','):
            a, _, b = tok.strip().partition('-')
            orbs.extend(range(int(a), int(b or a) + 1))
        if not orbs or min(orbs) < 1 or max(orbs) > nocc or len(set(orbs)) != len(orbs):
            raise ValueError('orbital group %s: the numbers must be distinct and between 1 and %d '
                             '(the occupied orbitals)' % (name, nocc))
        groups[name] = [i - 1 for i in sorted(orbs)]
    if not groups:
        raise ValueError('no orbital groups given')
    return groups


def write_orbital_groups(mf, mo10, mo_e10, groups, outdir='.', occ_block='symmetric',
                         energy_window=DEFAULT_ENERGY_WINDOW, verbose=True):
    """Write MOL and XDENS of every orbital group to outdir/XDENSes/<name>/,
    the layout of GIMIC's DensityDecomposition section, so that calc=scangrid
    and ordinary GIMIC runs work on them. Closed-shell RHF/RKS only.

    occ_block='canonical' raises NearDegeneracyError, before anything is
    written, when the groups separate occupied orbitals that are closer in
    energy than energy_window (hartree) and coupled by the field; see
    near_degenerate_splits."""
    _check_closed_shell(mf, 'orbital contributions')
    if occ_block == 'canonical':
        splits = near_degenerate_splits(mf, mo_e10, groups, energy_window)
        if splits:
            raise NearDegeneracyError(_near_degeneracy_message(splits, groups, energy_window))
    u = orbital_coefficients(mf, mo10, mo_e10, occ_block, energy_window)
    mol, blocks, f = _to_gimic(mf)
    e = mf.mo_energy[mf.mo_occ > 0]
    for name, orbs in groups.items():
        split = [i for i in orbs for j in range(len(e))
                 if j not in orbs and abs(e[i] - e[j]) < DEGENERATE]
        if verbose and split and occ_block == 'symmetric':
            print('Warning: group %s holds only part of a degenerate set (orbitals %s): '
                  'its current is arbitrary' % (name, ', '.join(str(i + 1) for i in sorted(set(split)))))
        tied = open_couplings(mf, mo_e10, orbs, occ_block, energy_window)
        if verbose:
            closed = ', '.join(x for x, t in zip('xyz', tied) if not t)
            if closed:
                print('Group %s is closed for a field along %s: the occupied-occupied block leaves '
                      'no sources in its current' % (name, closed))
            for x, t in zip('xyz', tied):
                if t:
                    worst = sorted(t, key=t.get, reverse=True)[:6]
                    print('Group %s, field along %s: tied to occupied orbitals outside it (%s%s; largest '
                          'coupling %.3f), so its current has sources and its strength depends on the '
                          'integration plane' % (name, x, ', '.join(str(j + 1) for j in sorted(worst)),
                                                 ', ...' if len(t) > 6 else '', max(t.values())))
        d = orbital_densities(mf, u, orbs)
        target = Path(outdir) / 'XDENSes' / name
        target.mkdir(parents=True, exist_ok=True)
        write_mol(mol, blocks, target / 'MOL')
        write_xdens([f(d[0])] + [-2.0 * f(x) for x in d[1:]], target / 'XDENS')



def run(mf, outdir='.', nuclei=None, tau_gauge='dobson', orbitals=None,
        occ_block='symmetric', energy_window=DEFAULT_ENERGY_WINDOW, coupling=None):
    """Export a uniform response and optionally nuclear responses (0-based).
    Use a fresh directory for a uniform-only run after a nuclear export.
    tau_gauge: see solve_giao_response (meta-GGA functionals only).
    orbitals: orbital groups, as a dict {name: [0-based occupied orbitals]}
    or the text of --orbitals; their densities go to outdir/XDENSes/<name>/
    (see write_orbital_groups and orbital_coefficients).
    coupling='fc' or 'full' adds XDENS_NUC_SPIN, the spin densities that the
    moments of the nuclei induce (Fermi-contact part of the spin-spin
    coupling, or Fermi-contact and spin-dipole parts)."""
    _check_reference(mf)
    if coupling and not nuclei:
        raise ValueError('coupling needs the nuclei')
    if orbitals:
        _check_closed_shell(mf, 'orbital contributions')
        if isinstance(orbitals, str):
            orbitals = parse_orbital_groups(orbitals, mf)
    if nuclei:
        _check_nuclear_reference(mf)
        if isinstance(mf, dft.rks.KohnShamDFT) and mf._numint._xc_type(mf.xc) == 'MGGA':
            raise NotImplementedError('the densities of nuclear moments are not available '
                                      'for meta-GGA functionals')
    outdir = Path(outdir)
    if not nuclei:
        _check_uniform_target(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    # Finish both solves and writes before replacing any previous results.
    with tempfile.TemporaryDirectory(dir=outdir) as tmp:
        mo10, mo_e10 = solve_giao_response(mf, tau_gauge, with_energies=True)
        write_gimic(mf, mo10, tmp)
        if orbitals:
            write_orbital_groups(mf, mo10, mo_e10, orbitals, outdir, occ_block, energy_window)
        if nuclei:
            write_gimic_nuclear(mf, nuclei, tmp)
            if coupling:
                write_gimic_nuclear_spin(mf, nuclei, tmp, parts=coupling)
                os.replace(Path(tmp) / 'XDENS_NUC_SPIN', outdir / 'XDENS_NUC_SPIN')
            elif (outdir / 'XDENS_NUC_SPIN').exists():
                # it would belong to the calculation that is being replaced
                os.remove(outdir / 'XDENS_NUC_SPIN')
            os.replace(Path(tmp) / 'XDENS_NUC', outdir / 'XDENS_NUC')
        for name in ('XDENS', 'MOL'):
            os.replace(Path(tmp) / name, outdir / name)


def main():
    p = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    p.add_argument('xyz', help='geometry in Angstrom (xyz file)')
    p.add_argument('--basis', default='def2-tzvp')
    p.add_argument('--xc', default='b3lyp', help='functional (ignored with --hf)')
    p.add_argument('--hf', action='store_true', help='Hartree-Fock instead of DFT')
    p.add_argument('--charge', type=int, default=0)
    p.add_argument('--spin', type=int, default=0,
                   help='number of unpaired electrons, N(alpha) - N(beta); not 0: UHF or UKS')
    p.add_argument('--cart', action='store_true', help='Cartesian basis functions')
    p.add_argument('--nuclei', default='', help='atoms (numbers as in the xyz file, e.g. 1,4 or all) '
                   'for which to write the densities induced by the nuclear magnetic moment')
    p.add_argument('--coupling', default=None, choices=['fc', 'full'],
                   help='with --nuclei: also write XDENS_NUC_SPIN, the spin densities induced by '
                   'the nuclear moments, for the Fermi-contact part (fc: one more response per '
                   'nucleus) or the Fermi-contact and spin-dipole parts (full: seven) of the '
                   'spin-spin coupling')
    p.add_argument('--tau-gauge', default='dobson', choices=TAU_GAUGES,
                   help='meta-GGA functionals: gauge-invariant kinetic energy density, '
                   'tau - |j_p|^2/2n (dobson, default) or tau with the vector potential '
                   'of the field (ms, Maximoff and Scuseria)')
    p.add_argument('--orbitals', default='', help='orbital contributions: groups of occupied orbitals, '
                   'e.g. "pi=17,20-21;sigma=1-16,18,19" (numbered from 1 by energy), or "all" for '
                   'every orbital (degenerate ones together); written to XDENSes/<name>/')
    p.add_argument('--occ-block', default='symmetric', choices=OCC_BLOCKS,
                   help='occupied-occupied part of the first-order orbitals: symmetric (-S1/2, as for '
                   'TURBOMOLE files) or canonical (perturbed canonical orbitals)')
    p.add_argument('--energy-window', type=float, default=DEFAULT_ENERGY_WINDOW,
                   help='canonical: nothing is written when a group is separated from an occupied '
                   'orbital that is closer in energy than this (hartree) to one of its members and '
                   'coupled to it by the field (default %(default)s)')
    p.add_argument('-o', '--outdir', default='.')
    a = p.parse_args()
    mol = gto.M(atom=a.xyz, basis=a.basis, charge=a.charge, spin=a.spin, cart=a.cart, verbose=4)
    if mol.spin != 0 and a.orbitals:
        p.error('--orbitals is for closed-shell molecules only')
    if a.hf:
        mf = scf.UHF(mol) if mol.spin else scf.RHF(mol)
    else:
        mf = dft.UKS(mol) if mol.spin else dft.RKS(mol)
        mf.xc = a.xc
    mf.conv_tol = 1e-10
    mf.kernel()
    if a.nuclei == 'all':
        nuclei = list(range(mol.natm))
    else:
        nuclei = [int(x) - 1 for x in a.nuclei.split(',') if x]
    if a.coupling and not nuclei:
        p.error('--coupling needs --nuclei')
    try:
        run(mf, a.outdir, nuclei, a.tau_gauge, a.orbitals, a.occ_block, a.energy_window, a.coupling)
    except NearDegeneracyError as err:
        sys.exit(str(err))
    if a.orbitals:
        print(f'Wrote the orbital groups to {os.path.join(a.outdir, "XDENSes")} ({a.occ_block})')
    if nuclei:
        print(f'Wrote {os.path.join(a.outdir, "XDENS_NUC")} for {len(nuclei)} nuclei')
    if a.coupling:
        print(f'Wrote {os.path.join(a.outdir, "XDENS_NUC_SPIN")} for {len(nuclei)} nuclei')
    print(f'Wrote {os.path.join(a.outdir, "MOL")} and {os.path.join(a.outdir, "XDENS")}')
    if mol.spin:
        print('Open-shell density (alpha, then beta): set openshell=true in the GIMIC input, '
              'or use gimic-prepare --openshell')
        if a.nuclei:
            print('XDENS_NUC%s: sums and differences of alpha and beta in the closed-shell layout '
                  '(openshell=false; gimic-prepare --nucleus K without --openshell). The couplings '
                  'are the direct part at fixed spin projection%s; the part through the electron '
                  'spin (hyperfine couplings over kT) is printed by gimic-prepare --openshell '
                  '--hyperfine.'
                  % (' and XDENS_NUC_SPIN' if a.coupling else '',
                     '' if mol.spin == 1 else ' of the state with the largest spin projection'))


if __name__ == '__main__':
    main()
