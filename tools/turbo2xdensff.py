#!/usr/bin/env python3
"""
turbo2xdensff: GIMIC input for the current density in a finite magnetic field
from a Turbomole calculation (experimental).

ridft of TURBOMOLE computes Hartree-Fock and Kohn-Sham states in a magnetic
field with London orbitals ($soghf and $magnetic field in control) and leaves
the complex orbitals in the files spinor.r and spinor.i. This script reads
them and writes MOL, XDENS_FF and xdensff.json as specified in
doc/finite-field-density-format.md. It needs Python 3 and numpy.

    turbo2xdensff.py TURBOMOLE_DIRECTORY OUTPUT_DIRECTORY

and in gimic.inp

    basis="MOL"
    xdensff="XDENS_FF"

No mpshift run is needed. The current holds all orders in the field and
includes the spin current. GIMIC prints it divided by the field strength.

Read from the Turbomole directory: control, and the files that control names
for $coord, $basis, $spinor_real and $spinor_imag. Nothing there is changed.

Before anything is written, the overlap matrix of the London orbitals is
computed, and the occupied orbitals must be orthonormal in it. A wrong
geometry, basis set, field, or order or sign of the basis functions fails
this check. It cannot see an error of the field if the field is very weak or
if all atoms lie on one line along it.
"""
import argparse
import hashlib
import json
import os
import re
import sys
import tempfile
from pathlib import Path

import numpy as np

AU_TESLA = 2.35051757077e5   # CODATA 2022, hbar/(e a0^2)
# converged runs give 1e-14; a wrong sign of one g function of F gave 1e-7
MAX_ORTHO_ERROR = 1e-10

ELEMENTS = ('h he li be b c n o f ne na mg al si p s cl ar k ca sc ti v cr mn fe co ni cu zn ga ge as se br kr '
            'rb sr y zr nb mo tc ru rh pd ag cd in sn sb te i xe cs ba la ce pr nd pm sm eu gd tb dy ho er tm yb '
            'lu hf ta w re os ir pt au hg tl pb bi po at rn fr ra ac th pa u np pu am cm bk cf es fm md no '
            'lr').split()

# Cartesian components in GIMIC's order for Turbomole MOL files (src/libgimic/reorder.f90)
CARTESIAN = {
    0: [(0, 0, 0)],
    1: [(1, 0, 0), (0, 1, 0), (0, 0, 1)],
    2: [(2, 0, 0), (0, 2, 0), (0, 0, 2), (1, 1, 0), (1, 0, 1), (0, 1, 1)],
    3: [(3, 0, 0), (0, 3, 0), (0, 0, 3), (2, 1, 0), (2, 0, 1), (1, 2, 0),
        (0, 2, 1), (1, 0, 2), (0, 1, 2), (1, 1, 1)],
    4: [(4, 0, 0), (0, 4, 0), (0, 0, 4), (3, 1, 0), (3, 0, 1), (1, 3, 0),
        (0, 3, 1), (1, 0, 3), (0, 1, 3), (2, 2, 0), (2, 0, 2), (0, 2, 2),
        (2, 1, 1), (1, 2, 1), (1, 1, 2)],
}
# Turbomole's order of the real spherical functions as (m, sign): m > 0 goes
# with cos(m phi) and m < 0 with sin(|m| phi), without the factor (-1)^m
SPHERICAL = {
    0: [(0, 1)],
    1: [(1, 1), (-1, 1), (0, 1)],
    2: [(0, 1), (1, 1), (-1, 1), (-2, 1), (2, 1)],
    3: [(0, 1), (1, 1), (-1, 1), (-2, 1), (2, 1), (3, 1), (-3, -1)],
    4: [(0, 1), (1, 1), (-1, 1), (-2, 1), (2, -1), (3, 1), (-3, -1), (-4, 1), (4, 1)],
}


class InputError(Exception):
    pass


# ------------------------------------------------------ Turbomole files

def strip_comment(line):
    return line.split('#', 1)[0].rstrip()


def data_group(path, name):
    """(rest of the keyword line, following lines, file) of a data group, or
    None. A reference file=... is followed."""
    for _ in range(3):
        head, body = None, []
        with open(path, errors='replace') as f:
            for line in f:
                if line.startswith('$'):
                    if head is not None:
                        break
                    if line[1:len(name) + 1] == name and not line[len(name) + 1:len(name) + 2].strip():
                        head = strip_comment(line[len(name) + 1:]).strip()
                elif head is not None:
                    body.append(line.rstrip('\n'))
        if head is None:
            return None
        m = re.search(r'file\s*=\s*(\S+)', head)
        if not m or any(x.strip() for x in body):
            return head, body, path
        new = Path(path).parent / m.group(1)
        if not new.is_file():
            raise InputError('$%s: the file %s does not exist' % (name, new))
        if new.resolve() == Path(path).resolve():
            return head, body, path
        path = new
    raise InputError('$%s: too many file references' % name)


def need(control, name, why):
    g = data_group(control, name)
    if g is None:
        raise InputError('control has no $%s: %s' % (name, why))
    return g


def read_field(control):
    """The field in atomic units and the remaining options of $magnetic field.
    Three numbers are the vector, four a direction and the strength."""
    head, body, _ = need(control, 'magnetic field', 'this is not a calculation in a magnetic field')
    words = ' '.join([head] + [strip_comment(x) for x in body]).lower().split()
    numbers = []
    while words:
        try:
            numbers.append(float(words[0].replace('d', 'e')))
        except ValueError:
            break
        words.pop(0)
    if len(numbers) not in (3, 4) or not np.all(np.isfinite(numbers)):
        raise InputError('$magnetic field must start with "Bx By Bz" or "x y z |B|"')
    b = np.array(numbers[:3])
    if not np.linalg.norm(b) > 0 or (len(numbers) == 4 and numbers[3] == 0):
        raise InputError('$magnetic field: the field is zero')
    if len(numbers) == 4:
        b *= numbers[3] / np.linalg.norm(b)
    if 'tesla' in words:
        b /= AU_TESLA
    return b, words


def read_coord(control):
    """[(symbol, position in bohr)]"""
    head, body, _ = need(control, 'coord', 'no geometry')
    if re.search(r'angs|frac', head):
        raise InputError('$coord: only Cartesian coordinates in bohr are read')
    atoms = []
    for line in body:
        w = strip_comment(line).split()
        if not w:
            continue
        try:
            xyz = [float(x.lower().replace('d', 'e')) for x in w[:3]]
            symbol = w[3].lower()
        except (ValueError, IndexError):
            raise InputError('$coord: cannot read the line %r' % line)
        if symbol not in ELEMENTS:
            raise InputError('$coord: %r is not an element (ghost atoms are not supported)' % symbol)
        atoms.append((symbol, np.array(xyz)))
    if not atoms:
        raise InputError('$coord has no atoms')
    return atoms


def index_list(text):
    """'1-3,5' -> [1, 2, 3, 5]"""
    out = []
    for part in text.replace(' ', '').strip(',').split(','):
        m = re.fullmatch(r'(\d+)(?:-(\d+))?', part)
        if not m:
            raise InputError('cannot read the index list %r' % text)
        first, last = int(m.group(1)), int(m.group(2) or m.group(1))
        if first < 1 or last < first:
            raise InputError('the index list %r has the range %s, which is empty or starts below 1' % (text, part))
        out += range(first, last + 1)
    return out


def assign_basis(control, atoms):
    """The name of the basis set of each atom, from $atoms. Entries are for
    all atoms ("basis =def2-SVP"), or follow the atoms they are for ("c 1-6",
    then "basis =c def2-SVP"); the names in $basis start with the element."""
    _, body, _ = need(control, 'atoms', 'no basis set assignment')
    text = '\n'.join(strip_comment(x) for x in body)
    text = re.sub(r'\\\s*\n', ' ', text)
    names, ecp, which = [None] * len(atoms), False, range(len(atoms))
    for line in text.split('\n'):
        # "c 1-6" starts the entries of these atoms, on the same or on the next lines
        m = re.match(r'\s*([a-z]{1,2})\s+(\d[\d,\s-]*?)(?=\s+[a-z]+\s*=|\s*$)', line, re.I)
        if m:
            which = [i - 1 for i in index_list(m.group(2))]
            if any(i >= len(atoms) or atoms[i][0] != m.group(1).lower() for i in which):
                raise InputError('$atoms does not agree with $coord: %r' % line.strip())
        rest = line[m.end():] if m else line
        for key, value in re.findall(r'(\w+)\s*=\s*(.*?)(?=\s+\w+\s*=|\s*$)', rest):
            if key == 'charge':
                raise InputError('$atoms: changed nuclear charges are not supported')
            if key == 'ecp' and value.split()[-1:] != ['none']:
                ecp = True
            if key != 'basis':
                continue
            w = value.split()
            for i in which:
                symbol = atoms[i][0]
                if len(w) > 1 and w[0].lower() in ELEMENTS:
                    if w[0].lower() == symbol:
                        names[i] = ' '.join([symbol] + w[1:])
                else:
                    names[i] = ' '.join([symbol] + w)
    for i, x in enumerate(names):
        if x is None:
            raise InputError('$atoms gives no basis set for atom %d (%s)' % (i + 1, atoms[i][0]))
    return names, ecp


def read_basis(control):
    """{name: [(l, exponents, coefficients)]}, coefficients of normalised
    primitives, contracted functions normalised, sorted by l"""
    _, body, path = need(control, 'basis', 'no basis set')
    sets, name, shells, i = {}, None, None, 0
    lines = [x for x in (strip_comment(x).strip() for x in body) if x and x != '*']
    while i < len(lines):
        m = re.fullmatch(r'(\d+)\s+([a-z])', lines[i], re.I)
        if not m:
            w = lines[i].split()
            if w[0].lower() not in ELEMENTS or len(w) < 2:
                raise InputError('%s: cannot read the line %r' % (path, lines[i]))
            name = ' '.join([w[0].lower()] + w[1:])
            shells = sets[name] = []
            i += 1
            continue
        n, l = int(m.group(1)), 'spdfghi'.find(m.group(2).lower())
        if l not in SPHERICAL:
            raise InputError('%s: %s functions are not supported (the order of their components in the Turbomole '
                             'files has not been determined)' % (path, m.group(2)))
        try:
            data = np.array([[float(x.lower().replace('d', 'e')) for x in line.split()[:2]]
                             for line in lines[i + 1:i + 1 + n]]).reshape(n, 2)
        except ValueError:
            raise InputError('%s: cannot read a shell of %s' % (path, name))
        a, c = data.T
        if n == 1:
            c = np.ones(1)
        # <a|b> of normalised primitives with the same centre and l
        c = c / np.sqrt(c @ (2 * np.sqrt(np.outer(a, a)) / np.add.outer(a, a)) ** (l + 1.5) @ c)
        shells.append((l, a, c))
        i += 1 + n
    return {k: sorted(v, key=lambda s: s[0]) for k, v in sets.items()}


def read_occupations(control):
    """{number of the spinor (from 1): occupation}"""
    _, body, path = need(control, 'spinor shells', 'no two-component calculation has finished here')
    with open(path, errors='replace') as f:
        if sum(1 for line in f if re.match(r'\$spinor shells(\s|$)', line)) > 1:
            raise InputError('%s has more than one $spinor shells group; only the first would be read' % path)
    occ = {}
    for line in body:
        line = strip_comment(line)
        if not line.strip():
            continue
        m = re.fullmatch(r'\s*(\S+)\s+([\d,\s-]+?)\s*\(\s*([\d.]+)\s*(?:/\s*([\d.]+)\s*)?\)\s*', line)
        if not m:
            raise InputError('$spinor shells: cannot read the line %r' % line)
        if m.group(1) != 'a':
            raise InputError('$spinor shells: irrep %s; only calculations without symmetry (c1) are read' % m.group(1))
        try:
            numerator, denominator = float(m.group(3)), float(m.group(4) or 1)
        except ValueError:
            raise InputError('$spinor shells: cannot read the occupation in the line %r' % line) from None
        if denominator == 0:
            raise InputError('$spinor shells: division by zero in the line %r' % line)
        x = numerator / denominator
        for k in index_list(m.group(2)):
            if k in occ:
                raise InputError('$spinor shells: spinor %d has two occupation numbers; the number of electrons '
                                 'would depend on which one is taken' % k)
            occ[k] = x
    occ = {k: x for k, x in occ.items() if x > 0}
    if not occ or max(occ.values()) > 1:
        raise InputError('$spinor shells: the occupation numbers must be between 0 and 1')
    return occ


def read_spinors(control, part, wanted, n):
    """(2 n, orbitals) coefficients of the spinors with the numbers `wanted`"""
    head, body, path = need(control, part, 'no spinors')
    m = re.search(r'format\((\d+)[de](\d+)\.\d+\)', head)
    if not m:
        raise InputError('%s: no number format in the line $%s' % (path, part))
    width = int(m.group(2))
    out, k = {}, None
    for line in body:
        if line.startswith('#') or not line.strip():
            continue
        m = re.match(r'\s*(\d+)\s+(\S+)\s+eigenvalue\s*=.*nsaos\s*=\s*(\d+)', line)
        if m:
            k = int(m.group(1))
            if m.group(2) != 'a':
                raise InputError('%s: irrep %s; only calculations without symmetry (c1) are read' % (path, m.group(2)))
            if k in out:
                raise InputError('%s: spinor %d appears twice' % (path, k))
            if int(m.group(3)) != 2 * n:
                raise InputError('%s: nsaos=%s for spinor %d, expected 2 x %d basis functions'
                                 % (path, m.group(3), k, n))
            out[k] = []
        elif k in wanted:
            out[k] += [line[i:i + width] for i in range(0, len(line.rstrip()), width)]
    c = []
    for k in wanted:
        try:
            v = [float(x.replace('D', 'e').replace('d', 'e')) for x in out.get(k, [])]
        except ValueError:
            raise InputError('%s: spinor %d has unreadable numbers' % (path, k))
        if len(v) != 2 * n or not np.all(np.isfinite(v)):
            raise InputError('%s: %d numbers for spinor %d, expected 2 x %d basis functions'
                             % (path, len(v), k, n))
        c.append(v)
    return np.array(c).T


def check_run(directory, control, options, ecp, force):
    """What makes the result wrong stops the run. --force, for diagnosis
    only, overrides two of the refusals: effective core potentials and a
    calculation that did not finish. A relativistic Hamiltonian is always
    refused: orthonormal spinors do not make the non-relativistic operator of
    the current the right one."""
    problems, notes = [], []
    symmetry = data_group(control, 'symmetry')
    if symmetry and symmetry[0].split()[:1] != ['c1']:
        raise InputError('$symmetry %s: only c1 is supported' % symmetry[0])
    if data_group(control, 'soghf') is None:
        raise InputError('control has no $soghf: calculations in a field are two-component')
    for name in ('rx2c', 'rbss', 'rdkh', 'dkhorder'):
        if data_group(control, name) is not None:
            raise InputError('$%s: the operator of the current in GIMIC belongs to the non-relativistic '
                             'Hamiltonian; spinors of a relativistic calculation are not converted' % name)
    if ecp:
        problems.append('effective core potentials: ridft of TURBOMOLE 8.0.1 seems to leave them out in a magnetic '
                        'field (the energy of HI changes from -297 to -701 Eh). Compare the energies in a very weak field '
                        'and without field; use --force only if they agree')
    if data_group(control, 'actual step') is not None or (directory / 'dscf_problem').exists():
        problems.append('the last Turbomole step did not finish or did not converge '
                        '($actual step in control, or a file dscf_problem)')
    if problems and not force:
        raise InputError('\n  '.join(problems) + '\n  (--force writes the files anyway, for diagnosis only)')
    if 'spin' in options:
        notes.append('"spin" under $magnetic field scales the spin Zeeman term during the iterations: '
                     'converge again without it')
    dft = data_group(control, 'dft')
    m = dft and re.search(r'gridsize\s+(\S+)', ' '.join(dft[1]))
    if m and m.group(1).startswith('m'):
        notes.append('grid %s: the m grids gave errors in magnetic fields, use a grid without m' % m.group(1))
    return problems + notes


# ------------------------------------------------------- basis functions

def solid_harmonics(l):
    """{m: {(a, b, c): coefficient}}: r^l sqrt(4 pi / (2l + 1)) Y_lm, real"""
    def times(p, q, f=1.0):
        out = {}
        for u, x in p.items():
            for v, y in q.items():
                k = tuple(i + j for i, j in zip(u, v))
                out[k] = out.get(k, 0.0) + f * x * y
        return out

    def add(p, q):
        return {k: p.get(k, 0.0) + q.get(k, 0.0) for k in set(p) | set(q)}
    x, y, z = {(1, 0, 0): 1.0}, {(0, 1, 0): 1.0}, {(0, 0, 1): 1.0}
    r2 = {(2, 0, 0): 1.0, (0, 2, 0): 1.0, (0, 0, 2): 1.0}
    old, now = {}, {0: {(0, 0, 0): 1.0}}
    for k in range(l):
        f = np.sqrt((2 if k == 0 else 1) * (2 * k + 1) / (2 * k + 2))
        sin = now[-k] if k else {}
        new = {k + 1: add(times(x, now[k], f), times(y, sin, -f)), -k - 1: add(times(y, now[k], f), times(x, sin, f))}
        for m in range(-k, k + 1):
            f = 1 / np.sqrt((k + m + 1) * (k - m + 1))
            new[m] = add(times(z, now[m], (2 * k + 1) * f), times(r2, old.get(m, {}), -np.sqrt((k + m) * (k - m)) * f))
        old, now = now, new
    return now


def double_factorial(n):
    return float(np.prod(np.arange(n, 0, -2))) if n > 0 else 1.0


def spherical_to_cartesian(l):
    """chi_sph = sum_cart g_cart T[cart, sph] for one shell, in Turbomole's
    order (columns) and GIMIC's (rows). g_abc = R(r) x^a y^b z^c
    sqrt((2l + 1)!! / 4 pi) with R r^l normalised."""
    poly = solid_harmonics(l)
    return np.array([[s * poly[m].get(t, 0.0) for m, s in SPHERICAL[l]] for t in CARTESIAN[l]]
                    ) / np.sqrt(double_factorial(2 * l - 1))


class Functions:
    """The basis functions of the molecule. blocks: per atom and l the
    exponents, the contraction matrix and the places of the functions in
    GIMIC's Cartesian order and in Turbomole's spherical order."""

    def __init__(self, atoms, shells):
        self.atoms, self.shells = atoms, shells
        lmax = max(s[0] for x in shells for s in x)
        cart = {}
        self.ncart = 0
        # GIMIC: all s functions of the molecule, then all p functions, ...
        for l in range(lmax + 1):
            for ia, x in enumerate(shells):
                for _ in (s for s in x if s[0] == l):
                    cart.setdefault((ia, l), []).append(self.ncart)
                    self.ncart += len(CARTESIAN[l])
        # Turbomole: atom by atom, sorted by l
        self.blocks, self.nsph = [], 0
        for ia, x in enumerate(shells):
            for l in range(lmax + 1):
                own = [s for s in x if s[0] == l]
                if not own:
                    continue
                exps = np.concatenate([s[1] for s in own])
                contr = np.zeros((len(exps), len(own)))
                p = 0
                for i, s in enumerate(own):
                    contr[p:p + len(s[1]), i] = s[2]
                    p += len(s[1])
                n = 2 * l + 1
                sph = self.nsph + np.arange(len(own) * n).reshape(len(own), n)
                self.nsph += sph.size
                self.blocks.append((ia, l, exps, contr, sph, np.add.outer(cart[ia, l], np.arange(len(CARTESIAN[l])))))
        self.t = np.zeros((self.ncart, self.nsph))
        for _, l, _, _, sph, crt in self.blocks:
            for s, c in zip(sph, crt):
                self.t[np.ix_(c, s)] = spherical_to_cartesian(l)

    def london_overlap(self, field):
        """<u_mu|u_nu>, u = chi exp(-i/2 [B x R].r), spherical functions"""
        s = np.zeros((self.nsph, self.nsph), dtype=complex)
        t = {l: spherical_to_cartesian(l) for l in {b[1] for b in self.blocks}}
        for i, (ia, la, ea, ca, pa, _) in enumerate(self.blocks):
            ra = self.atoms[ia][1]
            for ib, lb, eb, cb, pb, _ in self.blocks[:i + 1]:
                rb = self.atoms[ib][1]
                k = 0.5 * np.cross(field, ra - rb)          # exp(+i k.r) in the product
                p = np.add.outer(ea, eb)
                one = [_moments(la, lb, ea, eb, p, ra[x], rb[x], k[x]) for x in range(3)]
                norm = np.outer(_radial_norm(ea, la), _radial_norm(eb, lb)) \
                    * np.sqrt(double_factorial(2 * la + 1) * double_factorial(2 * lb + 1)) / (4 * np.pi)
                block = np.array([[ca.T @ (norm * one[0][u[0]][v[0]] * one[1][u[1]][v[1]] * one[2][u[2]][v[2]]) @ cb
                                   for v in CARTESIAN[lb]] for u in CARTESIAN[la]])
                block = np.einsum('ui,uvab,vj->aibj', t[la], block, t[lb]).reshape(pa.size, pb.size)
                s[np.ix_(pa.ravel(), pb.ravel())] = block
                s[np.ix_(pb.ravel(), pa.ravel())] = block.conj().T
        return s


def _radial_norm(a, l):
    """N with integral (N r^l exp(-a r^2))^2 r^2 dr = 1"""
    return np.sqrt(2 ** (l + 2) * (2 * a) ** (l + 1.5) / (double_factorial(2 * l + 1) * np.sqrt(np.pi)))


def _moments(la, lb, a, b, p, ra, rb, k):
    """[i][j]: integral (x-ra)^i (x-rb)^j exp(-a(x-ra)^2 - b(x-rb)^2 + i k x) dx"""
    centre = (a[:, None] * ra + b * rb) / p
    shifted = centre + 0.5j * k / p
    zero = np.zeros_like(p, dtype=complex)
    s = [[zero] * (lb + 1) for _ in range(la + 1)]
    s[0][0] = np.sqrt(np.pi / p) * np.exp(-np.outer(a, b) / p * (ra - rb) ** 2 + 1j * k * centre - k * k / (4 * p))
    for i in range(la + 1):
        for j in range(lb + 1):
            if i:
                s[i][j] = (shifted - ra) * s[i - 1][j] + ((i - 1) * s[i - 2][j] + j * s[i - 1][j - 1]) / (2 * p) \
                    if i > 1 or j else (shifted - ra) * s[0][0]
            elif j:
                s[0][j] = (shifted - rb) * s[0][j - 1] + ((j - 1) * s[0][j - 2] / (2 * p) if j > 1 else 0)
    return s


# --------------------------------------------------------------- output

def write_mol(path, atoms, shells):
    out = ['INTGRL        1    0    1    0    0    0    0    0    0', 'TURBOMOLE',
           '              Generated by turbo2xdensff', '%d    0            0.10E-08              0    0' % len(atoms),
           '9999.00      3.00']
    for (symbol, r), x in zip(atoms, shells):
        ls = [s[0] for s in x]
        out.append('%.1f    1 %d ' % (ELEMENTS.index(symbol) + 1, max(ls) + 1)
                   + ' '.join(str(ls.count(l)) for l in range(max(ls) + 1)))
        out.append('%2s 1 %18.12f %18.12f %18.12f' % ((symbol.capitalize(),) + tuple(r)))
        for _, a, c in x:
            out.append('     %d  1' % len(a))
            out += ['  %24.16e  %24.16e' % ac for ac in zip(a, c)]
    path.write_text('\n'.join(out) + '\n')


def write_xdensff(path, p, field):
    """P^0, P^x, P^y, P^z: real part, then imaginary part, column by column"""
    with open(path, 'w') as f:
        f.write('GIMIC-XDENSFF 1\n%d\n1\n0 0 0\n%.15g %.15g %.15g\n4\n' % ((p.shape[-1],) + tuple(field)))
        for m in p:
            for part in (m.real, m.imag):
                np.savetxt(f, part.T.reshape(-1), fmt='%22.14E')
                f.write('\n')


def spin_matrices(c, occ):
    """P^0, P^x, P^y, P^z in the basis of c, which holds the up and then the
    down components of the spinors"""
    n = c.shape[0] // 2
    up, down = c[:n], c[n:]
    uu, dd = (up * occ) @ up.conj().T, (down * occ) @ down.conj().T
    ud = (up * occ) @ down.conj().T
    du = ud.conj().T
    return np.array([uu + dd, ud + du, 1j * (ud - du), uu - dd])


def convert(directory, outdir, force=False):
    """Returns the dict that is written to xdensff.json."""
    directory, outdir = Path(directory), Path(outdir)
    control = directory / 'control'
    if not control.is_file():
        raise InputError('there is no file control in %s' % directory)
    for name in ('MOL', 'XDENS_FF', 'xdensff.json', 'XDENS'):
        if (outdir / name).exists():
            raise InputError('%s exists in %s; use a new directory' % (name, outdir))
    field, options = read_field(control)
    atoms = read_coord(control)
    names, ecp = assign_basis(control, atoms)
    notes = check_run(directory, control, options, ecp, force)
    sets = read_basis(control)
    for x in names:
        if not sets.get(x):
            raise InputError('$basis has no basis set "%s"' % x)
    shells = [sets[x] for x in names]
    fun = Functions(atoms, shells)

    occupations = read_occupations(control)
    wanted = sorted(occupations)
    occ = np.array([occupations[k] for k in wanted])
    if np.any(occ != 1):
        notes.append('fractional occupation numbers')
    # Turbomole's spinors are the complex conjugate of those of the
    # Hamiltonian 1/2 (p + A)^2 + B.s with u = chi exp(-i/2 [B x R].r)
    c = read_spinors(control, 'spinor_real', wanted, fun.nsph) \
        - 1j * read_spinors(control, 'spinor_imag', wanted, fun.nsph)

    s = fun.london_overlap(field)
    n = fun.nsph
    gram = c[:n].conj().T @ s @ c[:n] + c[n:].conj().T @ s @ c[n:]
    error = float(abs(gram - np.eye(len(occ))).max())
    if not error <= MAX_ORTHO_ERROR:
        raise InputError('the occupied spinors are not orthonormal in the basis of London orbitals (error %.1e): '
                         'geometry, basis set or field in control are not those of the spinors, or Turbomole '
                         'orders the basis functions in a way that this script does not know' % error)
    p_sph = spin_matrices(c, occ)
    traces = np.einsum('kmn,nm->k', p_sph, s).real
    p = fun.t @ p_sph @ fun.t.T

    b = float(np.linalg.norm(field))
    energy = data_group(control, 'subenergy')
    out = {
        'format': 'GIMIC-XDENSFF', 'version': 1, 'experimental': True, 'producer': 'turbo2xdensff, Turbomole spinors',
        'gauge': 'London', 'gauge_origin_bohr': [0.0, 0.0, 0.0], 'london_phase': 'exp(-i/2 [B x (R - G)].r)',
        'field_au': field.tolist(), 'field_tesla': (field * AU_TESLA).tolist(),
        'field_strength_au': b, 'field_strength_tesla': b * AU_TESLA,
        'matrices': 'P^0, P^x, P^y, P^z', 'spin_axes': 'x, y, z of the coordinates in MOL',
        'basis': sorted(set(names)), 'nbas_cart': fun.ncart, 'nbas_spherical': fun.nsph,
        'geometry_bohr': [[x.capitalize()] + r.tolist() for x, r in atoms],
        'notes': notes,
        'checks': {'orthonormality_max_error': error, 'electrons': float(traces[0]),
                   'occupation_sum': float(occ.sum()), 'spin_expectation_2S': traces[1:].tolist()},
    }
    if energy and energy[1]:
        out['checks']['scf_energy'] = float(energy[1][0].split()[0])
    outdir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=outdir) as tmp:
        tmp = Path(tmp)
        write_mol(tmp / 'MOL', atoms, shells)
        write_xdensff(tmp / 'XDENS_FF', p, field)
        out['files'] = {x: {'sha256': hashlib.sha256((tmp / x).read_bytes()).hexdigest()} for x in ('MOL', 'XDENS_FF')}
        (tmp / 'xdensff.json').write_text(json.dumps(out, indent=1, allow_nan=False) + '\n')
        for x in ('MOL', 'XDENS_FF', 'xdensff.json'):
            os.replace(tmp / x, outdir / x)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('directory', help='directory of the finished ridft calculation')
    ap.add_argument('outdir', help='directory for MOL, XDENS_FF and xdensff.json')
    ap.add_argument('--force', action='store_true',
                    help='for diagnosis only: write the files also for effective core potentials and '
                         'calculations that did not converge (relativistic Hamiltonians are always refused)')
    a = ap.parse_args()
    try:
        out = convert(a.directory, a.outdir, a.force)
    except (InputError, OSError) as e:
        sys.exit('turbo2xdensff: %s' % e)
    c = out['checks']
    for x in out['notes']:
        print('WARNING: %s' % x)
    print('EXPERIMENTAL finite-field export, London orbitals')
    print('B = (%.8g, %.8g, %.8g) au, |B| = %.6g au = %.6g T'
          % (tuple(out['field_au']) + (out['field_strength_au'], out['field_strength_tesla'])))
    print('%d spherical, %d Cartesian basis functions' % (out['nbas_spherical'], out['nbas_cart']))
    print('electrons, tr(P0 S): %.8f; orthonormality of the occupied spinors: %.1e'
          % (c['electrons'], c['orthonormality_max_error']))
    print('2<S> = (%.6f, %.6f, %.6f)' % tuple(c['spin_expectation_2S']))


if __name__ == '__main__':
    main()
