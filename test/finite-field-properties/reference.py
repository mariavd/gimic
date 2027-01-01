#!/usr/bin/env python3
"""
Writes reference.json for test/finite-field-properties (PySCF 2.15.1; run in
this directory): for the water cation of ../finite-field/h2o-cation (GHF with
the spin Zeeman term, STO-3G, common gauge origin G, field (0.01, 0.02, 0.03)
au), numbers that do not come from a current density on a grid:

  * the field of the electrons at the nuclei, orbital and spin part, as
    expectation values with the analytic integrals of PySCF, for the same
    self-consistent state (its energy is compared with that of the file);
  * the magnetic moment about G as minus the derivative of the
    self-consistent energy with respect to the field (finite differences),
    and its spin part -1/2 <sigma>.

See tools/pyscf2gimic/check_ff_properties.py for the formulas.
"""
import importlib.util
import json
import os
import sys

import numpy as np
from pyscf import gto

HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = os.path.join(HERE, '..', '..', 'tools', 'pyscf2gimic')
sys.path.insert(0, TOOLS)
spec = importlib.util.spec_from_file_location('check', os.path.join(TOOLS, 'check_ff_properties.py'))
check = importlib.util.module_from_spec(spec)
spec.loader.exec_module(check)

WATER = 'O 0 0 0.117; H 0 0.757 -0.469; H 0 -0.757 -0.469'
GAUGE = (0.3, -0.2, 0.5)
FIELD = (0.01, 0.02, 0.03)


def main():
    case = os.path.join(HERE, '..', 'finite-field', 'h2o-cation')
    with open(os.path.join(case, 'xdensff.json')) as f:
        info = json.load(f)
    ion = gto.M(atom=WATER, basis='sto-3g', charge=1, spin=1, verbose=0)
    # the same calculation as in ../finite-field/generate.py
    mf = check.xdensff.field_scf(ion, FIELD, GAUGE, spin=True)
    if abs(mf.e_tot - info['checks']['scf_energy']) > 1e-10:
        sys.exit('the state is not that of the file')
    p = check.matrices(mf)
    s = ion.intor('int1e_ovlp')
    out = {'case': 'h2o-cation', 'field': list(FIELD), 'gauge_origin': list(GAUGE), 'nuclei': []}
    for k in range(ion.natm):
        orb, spn = check.field_at_nucleus(ion, p, np.array(FIELD), np.array(GAUGE), k)
        out['nuclei'].append({'atom': k + 1, 'induced_field_orbital': list(orb), 'induced_field_spin': list(spn)})
    out['moment_about_gauge_origin'] = list(check.energy_derivative(ion, FIELD, GAUGE, True))
    out['moment_spin'] = [-0.5 * float(np.real(np.einsum('mn,nm->', s, p[1 + a]))) for a in range(3)]
    with open(os.path.join(HERE, 'reference.json'), 'w') as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
