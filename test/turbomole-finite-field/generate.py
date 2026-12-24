#!/usr/bin/env python3
"""
Writes the files of test/turbomole-finite-field from finished Turbomole
directories (TURBOMOLE 8.0.1, ridft with $soghf and $magnetic field,
$scfconv 13, $denconv 1d-11). Needs the module pyscf.london of the branch
"london" of https://github.com/mariavd/pyscf.

    python3 generate.py nh2 DIRECTORY 1-9
    python3 generate.py hf-qzvp DIRECTORY 5,7

Kept are control, coord, the orbital basis set and the listed spinors, which
become the occupied ones. reference.json holds the current of these spinors
from pyscf.london, which shares no code with turbo2xdensff.py or GIMIC.

nh2      the NH2 radical, HF/def2-SVP, field (0.03, -0.02, 0.05) au
hf-qzvp  two orbitals of hydrogen fluoride, HF/def2-QZVP (up to g functions),
         field of 0.05 au along (0.2, 0.3, -0.5); not a physical state, it
         tests the order and the signs of the f and g functions
"""
import json
import os
import re
import sys

import numpy as np
from pyscf import gto
from pyscf.london.current import eval_rho_j, eval_spin_j

# (l, order, sign): Turbomole's functions in PySCF's order m = -l ... l (p: x, y, z)
ORDER = {0: ([0], [1]), 1: ([0, 1, 2], [1, 1, 1]), 2: ([2, 3, 1, 0, 4], [1] * 5),
         3: ([3, 4, 2, 1, 5, 6, 0], [1, 1, 1, 1, 1, 1, -1]),
         4: ([4, 5, 3, 2, 6, 7, 1, 0, 8], [1, 1, 1, 1, -1, 1, -1, 1, 1])}
CASES = {'nh2': ('N 0 0 0; H 0.3 1.5 1.2; H 0.1 -1.5 1.2', 'def2-svp', 1, np.array([0.03, -0.02, 0.05])),
         'hf-qzvp': ('F 1 -2 0.5; H 1.5 -1 1.8', 'def2-qzvp', 0,
                     0.05 * np.array([0.2, 0.3, -0.5]) / np.sqrt(0.38))}


def spinors(path, wanted):
    """the header, and the text and the numbers of the wanted spinors"""
    text = open(path).read().rstrip().removesuffix('$end')
    head, *blocks = re.split(r'(?m)^(?=\s+\d+\s+a\s+eigenvalue)', text)
    blocks = [blocks[i - 1] for i in wanted]
    numbers = [[float(line[i:i + 20].replace('D', 'e')) for line in b.split('\n')[1:]
                for i in range(0, len(line), 20)] for b in blocks]
    return head, blocks, np.array(numbers).T


def main():
    case, source, which = sys.argv[1:]
    wanted = [i for x in which.split(',') for i in range(int(x.split('-')[0]), int(x.split('-')[-1]) + 1)]
    atom, basis, spin, field = CASES[case]
    mol = gto.M(atom=atom, unit='B', basis=basis, spin=spin, verbose=0)
    os.makedirs(case)
    c = 0
    for name, factor in (('spinor.r', 1), ('spinor.i', -1j)):
        head, blocks, numbers = spinors(os.path.join(source, name), wanted)
        c = c + factor * numbers
        with open(os.path.join(case, name), 'w') as f:
            f.write(head + ''.join(blocks) + '$end\n')
    for name in ('coord', 'basis', 'control'):
        text = open(os.path.join(source, name)).read()
        if name == 'control':
            text = re.sub(r'(?m)^( a +)\S+( +\( 1 \)\n)(?=\$orbital_max)', r'\g<1>%s\g<2>' % which, text)
        with open(os.path.join(case, name), 'w') as f:
            f.write(text)

    index, sign = [], []
    for ib in range(mol.nbas):
        order, s = ORDER[mol.bas_angular(ib)]
        for _ in range(mol.bas_nctr(ib)):
            index.extend(len(index) + np.array(order))
            sign.extend(s)
    n = mol.nao
    index = np.concatenate([index, n + np.array(index)])
    out = np.empty_like(c)
    out[index] = c * np.tile(sign, 2)[:, None]
    dm = out @ out.conj().T
    rng = np.random.default_rng(5)
    r = mol.atom_coords()
    points = np.round(r[rng.integers(len(r), size=16)] + rng.normal(size=(16, 3)) * 1.2, 4)
    # GIMIC gives the particle current, minus the current of pyscf.london, per unit field
    b = np.linalg.norm(field)
    orbital = -eval_rho_j(mol, dm, points, field, (0, 0, 0))[1].T / b
    spin = -eval_spin_j(mol, dm, points, field, (0, 0, 0))[1].T / b
    with open(os.path.join(case, 'reference.json'), 'w') as f:
        json.dump({'points_bohr': points.tolist(), 'field_au': field.tolist(), 'orbitals': len(wanted),
                   'orbital': orbital.tolist(), 'spin': spin.tolist(), 'total': (orbital + spin).tolist()}, f, indent=1)
        f.write('\n')


if __name__ == '__main__':
    main()
