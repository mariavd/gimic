#!/usr/bin/env python3
"""
Writes the two physical London-orbital cases of test/finite-field. Needs the
pyscf.london module of https://github.com/mariavd/pyscf (the other cases are
written by generate.py with released PySCF). Run in this directory:

    python3 generate_london.py

london-uhf   the water cation, UHF/def2-SVP with London orbitals in the tilted
             field (0.03, -0.02, 0.05) au, gauge origin (1, 2, 3) bohr: a
             self-consistent state, four matrices, d functions
london-rhf   water, RHF/def2-SVP in the same field: one matrix

Before the files are written, the current of the orbitals is compared with
pyscf.london.current (eval_rho_j, eval_spin_j), which shares no code with the
exporter, and the SCF is repeated with the gauge origin at (0, 0, 0): energy
and current must not change. The differences are stored in xdensff.json under
checks.
"""
import json
import os
import sys
import tempfile

import numpy as np
from pyscf import gto

from generate import WATER, xff

FIELD = (0.03, -0.02, 0.05)
GAUGE = (1.0, 2.0, 3.0)


def independent(mf, info):
    """largest difference between the reference current in the files and
    pyscf.london.current, at the reference points (au, not per unit field)"""
    from pyscf.london.current import eval_rho_j, eval_spin_j
    xyz = np.array(info['reference']['points_bohr'])
    two = mf.to_ghf() if info['matrices'] != 'P^0' else mf
    dm = two.make_rdm1()
    n = mf.mol.nao
    dm0 = dm if dm.shape[0] == n else dm[:n, :n] + dm[n:, n:]
    # pyscf.london gives the charge current as [xyz][point]; the files hold the particle current
    orb = -np.asarray(eval_rho_j(mf.mol, dm0, xyz, mf.B, mf.origin)[1]).T
    err = [float(abs(orb - np.array(info['reference']['j_orbital'])).max())]
    if info['matrices'] != 'P^0':
        spin = -np.asarray(eval_spin_j(mf.mol, dm, xyz, mf.B, mf.origin)[1]).T
        err.append(float(abs(spin - np.array(info['reference']['j_spin'])).max()))
    return max(err)


def main():
    for name, charge, spin in (('london-uhf', 1, 1), ('london-rhf', 0, 0)):
        mol = gto.M(atom=WATER, basis='def2-svp', charge=charge, spin=spin, verbose=0)
        mf = xff.london_scf(mol, FIELD, GAUGE, spin=bool(spin))
        other = xff.london_scf(mol, FIELD, (0, 0, 0), spin=bool(spin))
        with tempfile.TemporaryDirectory() as tmp:
            first = xff.export_london(mf, os.path.join(tmp, 'a'))
            second = xff.export_london(other, os.path.join(tmp, 'b'))
        moved = float(abs(np.array(first['reference']['j']) - np.array(second['reference']['j'])).max())
        checks = {'vs_pyscf_london_current_max_error': independent(mf, first),
                  'gauge_origin_moved_energy_change': float(abs(mf.e_tot - other.e_tot)),
                  'gauge_origin_moved_current_change': moved}
        if max(checks.values()) > 1e-9:
            sys.exit('%s: %s' % (name, checks))
        info = xff.export_london(mf, name)
        # appended by hand: the exporter does not know about these checks
        info['checks'].update(checks)
        info['generated_by'] = 'test/finite-field/generate_london.py'
        with open(os.path.join(name, 'xdensff.json'), 'w') as f:
            f.write(json.dumps(info, indent=1, allow_nan=False) + '\n')
        print(name, info['checks'])


if __name__ == '__main__':
    sys.exit(main())
