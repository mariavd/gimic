"""Checks of the orbital contributions written by pyscf2gimic.py (--orbitals).

For water in a general orientation (HF, PBE and B3LYP, 6-31G*):

1. The first-order orbital-energy matrix that PySCF returns is the quantity
   the canonical coefficients are built from: it equals
   F1_ji - (e_i + e_j) S1_ji/2 recomputed from the first-order Fock matrix,
   and the canonical occupied-occupied coefficients equal
   (F1_ji - e_i S1_ji)/(e_i - e_j).
2. With either definition the orbital pieces add up to the total density
   matrices of XDENS, also when the groups are read back from the files.
3. A canonical export with an energy window wider than the occupied spectrum
   is identical to the symmetric one.
4. The perturbed matrix of every piece is antisymmetric, and the unperturbed
   ones hold two electrons per orbital.
5. All occupied orbitals together are reported as a closed group, a single
   orbital of water as tied to others (symmetric), and with canonical
   coefficients and a small window every orbital is closed.
6. An open-shell reference is refused.

Run: PYSCF_EXT_PATH=<pyscf-properties> python check_orbitals.py
"""
import os
import sys
import tempfile
import numpy as np
from pyscf import gto, scf, dft, lib
from pyscf.prop import nmr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pyscf2gimic as p2g

mol = gto.M(atom='O 0.1 0.2 -0.1; H 0.3 0.957 0.487; H -0.2 -0.557 0.687', basis='6-31g*', verbose=0)


def read_xdens(path, n):
    return np.loadtxt(path).reshape(4, n, n)


for xc in (None, 'pbe', 'b3lyp'):
    mf = (mol.KS(xc=xc) if xc else mol.HF()).run(conv_tol=1e-12)
    mo10, e10 = p2g.solve_giao_response(mf, with_energies=True)
    occ = mf.mo_occ > 0
    nocc = int(occ.sum())
    e = mf.mo_energy[occ]

    # 1. the bracket, from the first-order Fock matrix with the response
    nmrobj = nmr.RKS(mf) if xc else nmr.RHF(mf)
    with p2g._compat_patches():
        h1 = lib.einsum('xpq,pi,qj->xij', nmrobj.get_fock(mf.make_rdm1()), mf.mo_coeff, mf.mo_coeff[:, occ])
        s1 = lib.einsum('xpq,pi,qj->xij', nmrobj.get_ovlp(mol), mf.mo_coeff, mf.mo_coeff[:, occ])
        f1 = h1 + p2g._gen_vind(mf, mf.mo_coeff, mf.mo_occ)(mo10).reshape(h1.shape)
    bracket = f1[:, occ] - 0.5 * s1[:, occ] * (e[:, None] + e[None, :])
    assert abs(bracket - e10).max() < 1e-7, abs(bracket - e10).max()
    can = p2g.orbital_coefficients(mf, mo10, e10, 'canonical', energy_window=1e-3)
    de = e[None, :] - e[:, None]
    off = ~np.eye(nocc, dtype=bool)
    direct = (f1[:, occ] - s1[:, occ] * e[None, :])[:, off] / de[off]
    assert abs(can[:, occ][:, off] - direct).max() < 1e-6, abs(can[:, occ][:, off] - direct).max()
    assert abs(can[:, ~occ] - mo10[:, ~occ]).max() == 0.0

    with tempfile.TemporaryDirectory() as d:
        singles = {'o%d' % (i + 1): [i] for i in range(nocc)}
        for tag, kw in (('sym', dict(occ_block='symmetric')),
                        ('can', dict(occ_block='canonical', energy_window=1e-3))):
            out = os.path.join(d, tag)
            p2g.run(mf, out, orbitals=dict(singles, everything=list(range(nocc))), **kw)
        # 3. canonical with a limit above the orbital spacing: single
        # orbitals are refused and nothing is written; all orbitals in
        # one group pass and give the total
        try:
            p2g.run(mf, os.path.join(d, 'wide'), orbitals=singles, occ_block='canonical',
                    energy_window=1e3)
        except p2g.NearDegeneracyError as err:
            assert 'orbital 1 (group o1)' in str(err)
        else:
            raise AssertionError('near-degenerate split not refused')
        assert not os.path.exists(os.path.join(d, 'wide', 'XDENS'))
        assert not os.path.exists(os.path.join(d, 'wide', 'XDENSes'))
        p2g.run(mf, os.path.join(d, 'wide'), orbitals={'everything': list(range(nocc))},
                occ_block='canonical', energy_window=1e3)
        n = int(round(np.sqrt(np.loadtxt(os.path.join(d, 'sym', 'XDENS')).size / 4)))
        total = read_xdens(os.path.join(d, 'sym', 'XDENS'), n)
        piece = {t: {g: read_xdens(os.path.join(d, t, 'XDENSes', g, 'XDENS'), n)
                     for g in list(singles) + ['everything']} for t in ('sym', 'can')}
        piece['wide'] = {'everything': read_xdens(os.path.join(d, 'wide', 'XDENSes', 'everything', 'XDENS'), n)}
        assert abs(piece['wide']['everything'] - total).max() < 1e-10
        for t in ('sym', 'can'):
            # 2. additivity
            assert abs(sum(piece[t][g] for g in singles) - total).max() < 1e-10
            assert abs(piece[t]['everything'] - total).max() < 1e-10
            # 4. symmetry
            for g in singles:
                assert abs(piece[t][g][1:] + piece[t][g][1:].transpose(0, 2, 1)).max() < 1e-12
                assert abs(piece[t][g][0] - piece[t][g][0].T).max() < 1e-12
        # the two definitions differ for single orbitals
        assert max(abs(piece['can'][g] - piece['sym'][g]).max() for g in singles) > 1e-3

    # 5. closure report
    assert p2g.open_couplings(mf, e10, range(nocc)) == [{}, {}, {}]
    assert all(p2g.open_couplings(mf, e10, [nocc - 1]))
    assert all(p2g.open_couplings(mf, e10, [i], 'canonical', 1e-3) == [{}, {}, {}] for i in range(nocc))
    # near-degeneracy check: pairs split between groups only
    pair = {'a': [nocc - 2], 'b': [nocc - 1]}
    gap = e[nocc - 1] - e[nocc - 2]
    assert p2g.near_degenerate_splits(mf, e10, pair, 0.5 * gap) == []
    hit = p2g.near_degenerate_splits(mf, e10, pair, 1.2 * gap)
    assert any(h[1:3] == (nocc - 2, nocc - 1) for h in hit)
    same = p2g.near_degenerate_splits(mf, e10, {'ab': [nocc - 2, nocc - 1]}, 1.2 * gap)
    assert not any(h[1:3] == (nocc - 2, nocc - 1) for h in same)
    alone = p2g.near_degenerate_splits(mf, e10, {'b': [nocc - 1]}, 1.2 * gap)
    assert any(h[1:3] == (nocc - 2, nocc - 1) for h in alone)
    print('%-6s orbital pieces: additive, antisymmetric, canonical coefficients confirmed' % (xc or 'hf'))

# groups from text
mf = mol.HF().run()
g = p2g.parse_orbital_groups('core=1;rest=2-5', mf)
assert g == {'core': [0], 'rest': [1, 2, 3, 4]}
assert list(p2g.parse_orbital_groups('all', mf)) == ['mo_%d' % i for i in range(1, 6)]
for bad in ('core=0', 'a=1;a=2', 'x=1,1', 'x=6', 'nonsense'):
    try:
        p2g.parse_orbital_groups(bad, mf)
    except ValueError:
        continue
    raise AssertionError('accepted ' + bad)

# 6. open shell refused
rad = gto.M(atom='N 0 0 0; H 0 0.80 0.60; H 0 -0.80 0.60', basis='sto-3g', spin=1, verbose=0)
uhf = scf.UHF(rad).run()
with tempfile.TemporaryDirectory() as d:
    try:
        p2g.run(uhf, d, orbitals='a=1')
    except NotImplementedError:
        assert not os.path.exists(os.path.join(d, 'XDENS'))
    else:
        raise AssertionError('open shell accepted')
print('all checks passed')
