#!/usr/bin/env python3
"""
Writes the files of test/finite-field (PySCF 2.15.1). Run in this directory:

    python3 generate.py

h2o-rhf      water, RHF/STO-3G in the field (0.01, 0.02, 0.03) au, common
             gauge origin off the atoms; P^0 only
h2o-cation   the cation, GHF with the spin Zeeman term: P^0 and the spin
             matrices
h2o-london   the orbitals of a cation calculation, read as coefficients of
             London orbitals. Not a physical state (PySCF has no London
             integrals at finite field): it tests the evaluation in GIMIC
             against the explicit complex phases of the exporter
weak-010, weak-005
             the same as weak in fields of 0.010 and 0.005 au: the difference
             from linear response must fall with the square of the field
weak         water, GHF in a weak field, and
weak-linear  the coupled linear response of the same molecule with the same
             gauge origin, as an XDENS_2C file
"""
import importlib.util
import os
import sys

import numpy as np
from pyscf import gto, scf

TOOLS = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools', 'pyscf2gimic')


def load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(TOOLS, name + '.py'))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


xff, x2c = load('xdensff'), load('xdens2c')
WATER = 'O 0 0 0.117; H 0 0.757 -0.469; H 0 -0.757 -0.469'
GAUGE = (0.3, -0.2, 0.5)
WEAK = 0.001 * np.array([2.0, -1.0, 2.0]) / 3


def main():
    mol = gto.M(atom=WATER, basis='sto-3g', verbose=0)
    ion = gto.M(atom=WATER, basis='sto-3g', charge=1, spin=1, verbose=0)
    xff.export(xff.field_scf(mol, (0.01, 0.02, 0.03), GAUGE), 'h2o-rhf')
    xff.export(xff.field_scf(ion, (0.01, 0.02, 0.03), GAUGE, spin=True), 'h2o-cation')
    mf = xff.field_scf(ion, (0.05, -0.08, 0.1), (0.2, 0.1, -0.3), spin=True)
    xff.export_orbitals(ion, mf.mo_coeff[:, mf.mo_occ > 0], mf.xdensff_field, 'h2o-london', mf.xdensff_gauge,
                        london=True, info={'producer': 'test: orbitals of a common-origin calculation read as '
                                                       'London coefficients, not a physical state'})
    xff.export(xff.field_scf(mol, WEAK, GAUGE, spin=True), 'weak')
    for name, scale in (('weak-010', 10.0), ('weak-005', 5.0)):
        xff.export(xff.field_scf(mol, scale * WEAK, GAUGE, spin=True), name)
    ref = scf.GHF(mol)
    ref.conv_tol, ref.conv_tol_grad = 1e-12, 1e-9
    ref.kernel()
    d0, d1, checks = x2c.x2c_response(ref, GAUGE)
    x2c._write(ref, 'weak-linear', d0, d1, list(GAUGE), {'producer': 'test/finite-field', 'method': 'GHF'}, checks)


if __name__ == '__main__':
    sys.exit(main())
