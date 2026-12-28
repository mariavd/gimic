#!/usr/bin/env python3
"""nics2vti: the magnetically induced field B_ind on a grid, from Turbomole.

GIMIC computes the current density; the magnetic field that this current
induces is what mpshift computes at "NICS points" (the shielding tensor at a
point without a nucleus). This tool writes a regular grid of such points for
mpshift and turns the result into a file for ParaView.

    nics2vti.py grid --margin 6 --spacing 1.0            # box around the molecule (coord)
    nics2vti.py grid --origin -8 -8 -6 --spacing 1.0 --counts 17 17 13
    nics2vti.py grid ... --control control               # put the $nics block into control
    (run dscf or ridft, then mpshift)
    nics2vti.py vti                                      # reads nics_* and nicstensor_*
    nics2vti.py vti --field 1 0 1 --angstrom -o b_ind.vti

"grid" writes the points (bohr; x runs fastest, then y, then z) to the file
nics.grid as a $nics block, or into a control file (--control; the old file
is kept as control.before-nics). mpshift needs nothing but this block on top
of a well converged SCF ($scfconv 8 or tighter, tight $denconv).

"vti" reads the coordinates of the points from nics_dft (nics_rhf, ...) and
the full tensors from nicstensor_dft (...) in the directory --dir, and writes
b_ind.vti (VTK ImageData; lengths in bohr like the files of GIMIC, or in
Angstrom with --angstrom) with the point arrays

    Bind_x, Bind_y, Bind_z   induced field (vector) for a unit external field
                             along x, y and z, in ppm of the external field
    Bind                     the same for the direction given with --field
    Bind_along_x, _y, _z     component of Bind_x along x, etc. (= minus the
                             diagonal shielding elements, the "NICS_zz")
    NICS                     a third of their sum, the isotropic NICS value

together with the molecule as mol-bohr.cml (mol.cml with --angstrom) when a
coord file is there. Points that do not form a regular box are written as
b_ind.vtp (points) instead.

Conventions (Turbomole 8.0.1, checked with div B_ind = 0): the files hold
minus the shielding tensor in ppm; in nicstensor_* the row is the component
of the induced field and the column the direction of the external field. So
B_ind for an external field along the unit vector b is the tensor of the
file times b, in ppm of |B_ext|. A negative NICS value (induced field
against the external one) means shielding.
"""
import argparse
import glob
import os
import shutil
import sys

BOHR = 0.529177210903


def read_coord(path):
    """atoms (symbol, x, y, z in bohr) of a Turbomole coord file"""
    atoms = []
    inside = False
    with open(path) as f:
        for line in f:
            if line.startswith('$coord'):
                inside = True
                continue
            if line.startswith('$'):
                if inside:
                    break
                continue
            w = line.split()
            if inside and len(w) >= 4:
                atoms.append((w[3].capitalize(), float(w[0]), float(w[1]), float(w[2])))
    if not atoms:
        sys.exit('no atoms found in %s' % path)
    return atoms


RADII = {'H': 0.31, 'B': 0.84, 'C': 0.76, 'N': 0.71, 'O': 0.66, 'F': 0.57, 'Si': 1.11, 'P': 1.07,
         'S': 1.05, 'Cl': 1.02, 'Br': 1.20, 'I': 1.39}


def write_cml(atoms, fname, scale):
    """the molecule for the CML reader of ParaView; bonds from covalent radii"""
    with open(fname, 'w') as f:
        f.write('<?xml version="1.0"?>\n<molecule xmlns="http://www.xml-cml.org/schema">\n <atomArray>\n')
        for i, (sym, x, y, z) in enumerate(atoms, 1):
            f.write('  <atom id="a%d" elementType="%s" x3="%.6f" y3="%.6f" z3="%.6f"/>\n'
                    % (i, sym, x * scale, y * scale, z * scale))
        f.write(' </atomArray>\n <bondArray>\n')
        for i in range(len(atoms)):
            for j in range(i + 1, len(atoms)):
                d = sum((atoms[i][k] - atoms[j][k]) ** 2 for k in (1, 2, 3)) ** 0.5 * BOHR
                if d <= 1.25 * (RADII.get(atoms[i][0], 1.5) + RADII.get(atoms[j][0], 1.5)):
                    f.write('  <bond atomRefs2="a%d a%d" order="1"/>\n' % (i + 1, j + 1))
        f.write(' </bondArray>\n</molecule>\n')

# ------------------------------------------------------------------ grid

def main_grid(a):
    spacing = a.spacing if len(a.spacing) == 3 else [a.spacing[0]] * 3
    if len(a.spacing) not in (1, 3) or min(spacing) <= 0:
        sys.exit('--spacing: one positive number or three')
    if a.origin is not None or a.counts is not None:
        if a.origin is None or a.counts is None:
            sys.exit('give --origin together with --counts (or neither: the box comes from coord and --margin)')
        origin, counts = a.origin, a.counts
    else:
        atoms = read_coord(a.coord)
        margin = a.margin if len(a.margin) == 3 else [a.margin[0]] * 3
        origin, counts = [], []
        for k in range(3):
            lo = min(at[k + 1] for at in atoms) - margin[k]
            hi = max(at[k + 1] for at in atoms) + margin[k]
            n = int(round((hi - lo) / spacing[k])) + 1
            # centred on the box, so that the grid has the symmetry of the box
            origin.append(0.5 * (lo + hi) - 0.5 * (n - 1) * spacing[k])
            counts.append(n)
    if min(counts) < 1:
        sys.exit('--counts: positive numbers')
    lines = ['$nics\n']
    for k in range(counts[2]):
        for j in range(counts[1]):
            for i in range(counts[0]):
                lines.append('%20.12f %20.12f %20.12f\n' % (origin[0] + i * spacing[0], origin[1] + j * spacing[1],
                                                           origin[2] + k * spacing[2]))
    npts = counts[0] * counts[1] * counts[2]
    print('%d x %d x %d = %d points, origin %.4f %.4f %.4f bohr, spacing %.4f %.4f %.4f bohr'
          % (counts[0], counts[1], counts[2], npts, origin[0], origin[1], origin[2],
             spacing[0], spacing[1], spacing[2]))
    if a.control:
        with open(a.control) as f:
            old = f.readlines()
        new, skip = [], False
        for line in old:
            if line.startswith('$nics'):
                skip = True          # an earlier block, also the "$nics dft file=" line of mpshift
                continue
            if line.startswith('$'):
                skip = False
            if skip:
                continue
            if line.startswith('$end'):
                new += lines
            new.append(line)
        if not any(l.startswith('$end') for l in old):
            sys.exit('%s has no $end line' % a.control)
        shutil.copy(a.control, a.control + '.before-nics')
        with open(a.control, 'w') as f:
            f.writelines(new)
        print('$nics block written into %s (the old file is %s.before-nics)' % (a.control, a.control))
    else:
        with open(a.output, 'w') as f:
            f.writelines(lines)
        print('$nics block written to %s: put it into control before $end' % a.output)
    print('then run mpshift; the time grows with the number of points')

# ------------------------------------------------------------------ vti

def find(dirname, stem, given):
    if given:
        return given
    hits = sorted(p for p in glob.glob(os.path.join(dirname, stem + '_*')) if not p.endswith('~'))
    if not hits:
        sys.exit('no %s_* file (%s_dft, %s_rhf, ...) in %s' % (stem, stem, stem, dirname))
    if len(hits) > 1:
        sys.exit('several %s_* files in %s: choose one with --%s' % (stem, dirname, stem))
    return hits[0]


def read_points(path):
    pts = []
    with open(path) as f:
        for line in f:
            if line.startswith(('$', '#')) or not line.strip():
                continue
            w = line.split()
            pts.append((float(w[0]), float(w[1]), float(w[2])))
    return pts


def read_tensors(path):
    """the tensors of nicstensor_*: three rows of three numbers per point"""
    tens, rows = [], []
    with open(path) as f:
        for line in f:
            w = line.split()
            if len(w) == 3:
                try:
                    rows.append([float(x) for x in w])
                except ValueError:
                    continue
                if len(rows) == 3:
                    tens.append(rows)
                    rows = []
            elif w:
                if rows:
                    sys.exit('%s: a tensor with %d rows' % (path, len(rows)))
    return tens


def axis(values, tol=1e-6):
    """sorted distinct values and their spacing, or None if unevenly spaced"""
    u = []
    for v in sorted(values):
        if not u or v - u[-1] > tol:
            u.append(v)
    if len(u) == 1:
        return u, 1.0
    h = (u[-1] - u[0]) / (len(u) - 1)
    if any(abs(u[i] - (u[0] + i * h)) > 1e-5 * max(1.0, abs(h)) + tol for i in range(len(u))):
        return None, None
    return u, h


def main_vti(a):
    fpts = find(a.dir, 'nics', a.nics)
    ften = find(a.dir, 'nicstensor', a.nicstensor)
    pts = read_points(fpts)
    tens = read_tensors(ften)
    if len(pts) != len(tens):
        sys.exit('%s has %d points, %s has %d tensors' % (fpts, len(pts), ften, len(tens)))
    if not pts:
        sys.exit('no points in %s' % fpts)
    scale = BOHR if a.angstrom else 1.0
    b = None
    if a.field:
        norm = sum(x * x for x in a.field) ** 0.5
        if norm == 0:
            sys.exit('--field: not the zero vector')
        b = [x / norm for x in a.field]

    # the arrays; t[i][j]: component i of the induced field for a field along j
    arrays = []      # name, number of components, values per point
    for j, c in enumerate('xyz'):
        arrays.append(('Bind_' + c, 3, [[t[i][j] for i in range(3)] for t in tens]))
    if b:
        arrays.append(('Bind', 3, [[sum(t[i][j] * b[j] for j in range(3)) for i in range(3)] for t in tens]))
    for j, c in enumerate('xyz'):
        arrays.append(('Bind_along_' + c, 1, [[t[j][j]] for t in tens]))
    arrays.append(('NICS', 1, [[(t[0][0] + t[1][1] + t[2][2]) / 3.0] for t in tens]))

    # a regular box?
    ax = [axis([p[k] for p in pts]) for k in range(3)]
    regular = all(u is not None for u, h in ax)
    if regular:
        n = [len(u) for u, h in ax]
        regular = n[0] * n[1] * n[2] == len(pts)
    order = None
    if regular:
        order = [None] * len(pts)
        for m, p in enumerate(pts):
            idx = [int(round((p[k] - ax[k][0][0]) / ax[k][1])) if n[k] > 1 else 0 for k in range(3)]
            q = idx[0] + n[0] * (idx[1] + n[1] * idx[2])
            if order[q] is not None:
                regular = False
                break
            order[q] = m

    out = a.output
    if regular:
        out = out or 'b_ind.vti'
        with open(out, 'w') as f:
            f.write('<?xml version="1.0"?>\n<VTKFile type="ImageData" version="0.1" byte_order="LittleEndian">\n')
            f.write('<ImageData WholeExtent="0 %d 0 %d 0 %d" Origin="%.8f %.8f %.8f" Spacing="%.8f %.8f %.8f">\n'
                    % (n[0] - 1, n[1] - 1, n[2] - 1, ax[0][0][0] * scale, ax[1][0][0] * scale, ax[2][0][0] * scale,
                       ax[0][1] * scale, ax[1][1] * scale, ax[2][1] * scale))
            f.write('<Piece Extent="0 %d 0 %d 0 %d">\n' % (n[0] - 1, n[1] - 1, n[2] - 1))
            f.write('<PointData Scalars="NICS" Vectors="%s">\n' % ('Bind' if b else 'Bind_z'))
            for name, ncomp, values in arrays:
                f.write('<DataArray type="Float32" Name="%s" NumberOfComponents="%d" format="ascii">\n' % (name, ncomp))
                for q in range(len(pts)):
                    f.write(' '.join('%.8e' % x for x in values[order[q]]) + '\n')
                f.write('</DataArray>\n')
            f.write('</PointData>\n</Piece>\n</ImageData>\n</VTKFile>\n')
        print('%d x %d x %d points, spacing %s %s' % (n[0], n[1], n[2], ' '.join(
            '%.4f' % (ax[k][1] * scale) for k in range(3) if n[k] > 1), 'Angstrom' if a.angstrom else 'bohr'))
    else:
        out = out or 'b_ind.vtp'
        if out.endswith('.vti'):
            sys.exit('the points do not form a regular box: choose an output name ending in .vtp')
        npts = len(pts)
        with open(out, 'w') as f:
            f.write('<?xml version="1.0"?>\n<VTKFile type="PolyData" version="0.1" byte_order="LittleEndian">\n<PolyData>\n')
            f.write('<Piece NumberOfPoints="%d" NumberOfVerts="%d" NumberOfLines="0" NumberOfStrips="0" '
                    'NumberOfPolys="0">\n' % (npts, npts))
            f.write('<PointData Scalars="NICS" Vectors="%s">\n' % ('Bind' if b else 'Bind_z'))
            for name, ncomp, values in arrays:
                f.write('<DataArray type="Float32" Name="%s" NumberOfComponents="%d" format="ascii">\n' % (name, ncomp))
                for v in values:
                    f.write(' '.join('%.8e' % x for x in v) + '\n')
                f.write('</DataArray>\n')
            f.write('</PointData>\n<Points>\n<DataArray type="Float32" NumberOfComponents="3" format="ascii">\n')
            for p in pts:
                f.write('%.8f %.8f %.8f\n' % (p[0] * scale, p[1] * scale, p[2] * scale))
            f.write('</DataArray>\n</Points>\n<Verts>\n<DataArray type="Int32" Name="connectivity" format="ascii">\n')
            f.write('\n'.join(str(i) for i in range(npts)) + '\n</DataArray>\n')
            f.write('<DataArray type="Int32" Name="offsets" format="ascii">\n')
            f.write('\n'.join(str(i + 1) for i in range(npts)) + '\n</DataArray>\n</Verts>\n</Piece>\n</PolyData>\n</VTKFile>\n')
        print('%d points that do not form a regular box: written as points' % npts)
    print('written %s from %s and %s' % (out, fpts, ften))
    print('arrays: ' + ', '.join(name for name, ncomp, values in arrays) + ' (ppm of the external field)')
    coord = a.coord if a.coord else os.path.join(a.dir, 'coord')
    if os.path.exists(coord):
        cml = os.path.join(os.path.dirname(out) or '.', 'mol.cml' if a.angstrom else 'mol-bohr.cml')
        write_cml(read_coord(coord), cml, scale)
        print('written %s' % cml)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='command')
    g = sub.add_parser('grid', help='write a regular grid of NICS points for mpshift')
    g.add_argument('--spacing', nargs='+', type=float, default=[1.0], metavar='H',
                   help='distance between the points in bohr, one value or three [1.0]')
    g.add_argument('--margin', nargs='+', type=float, default=[6.0], metavar='M',
                   help='the box reaches this far beyond the outermost nuclei, one value or three [6 bohr]')
    g.add_argument('--origin', nargs=3, type=float, metavar='X', help='corner of the box (bohr), with --counts')
    g.add_argument('--counts', nargs=3, type=int, metavar='N', help='number of points along x, y and z')
    g.add_argument('--coord', default='coord', help='Turbomole coord file [coord]')
    g.add_argument('--control', metavar='FILE', help='put the block into this control file')
    g.add_argument('-o', '--output', default='nics.grid', help='file for the block without --control [nics.grid]')
    v = sub.add_parser('vti', help='turn the NICS tensors of mpshift into a file for ParaView')
    v.add_argument('--dir', default='.', help='directory of the mpshift run [.]')
    v.add_argument('--nics', metavar='FILE', help='file with the points [nics_dft, nics_rhf, ...]')
    v.add_argument('--nicstensor', metavar='FILE', help='file with the tensors [nicstensor_dft, ...]')
    v.add_argument('--coord', metavar='FILE', help='Turbomole coord file [coord in --dir]')
    v.add_argument('--field', nargs=3, type=float, metavar='B',
                   help='also write the induced field for an external field along this direction (array Bind)')
    v.add_argument('--angstrom', action='store_true', help='lengths in Angstrom instead of bohr')
    v.add_argument('-o', '--output', help='output file [b_ind.vti, or b_ind.vtp for scattered points]')
    a = ap.parse_args()
    if a.command == 'grid':
        main_grid(a)
    elif a.command == 'vti':
        main_vti(a)
    else:
        ap.print_help()


if __name__ == '__main__':
    main()
