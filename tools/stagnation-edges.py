#!/usr/bin/env python3
"""stagnation-edges: strengths of single edges of the stagnation graph.

calc=stagnation gives the current strength of a vortex as the flux of the
current density through a surface that ends on its stagnation line. By the
Ampere-Maxwell law that flux is the integral of the induced magnetic field
around the edge of the surface, divided by mu0. The integral along one part
of a stagnation line is therefore the share of that part: the weight of an
edge of the stagnation graph (Berger and Dimitrova, Phys. Chem. Chem. Phys.
2022, 24, 23089). GIMIC does not compute the induced field at a point;
Turbomole's mpshift does, as the shielding tensor at "NICS points". This
tool carries the points of the lines to mpshift and the tensors back.

    (run gimic with calc=stagnation: stagnation.vtp, stagnation.txt)
    stagnation-edges.py points --control control    # $nics block into control
    (run mpshift in the directory of control)
    stagnation-edges.py integrate --dir TURBOMOLE_DIR

"points" writes the points of the true stagnation lines (all traced lines
with --all, chosen ones with --lines) as a $nics block to stagnation.nics,
or into a control file (the old file is kept as control.before-nics). GIMIC
and Turbomole must use the same coordinates (bohr, as in coord).

"integrate" reads the coordinates of the points from nics_dft (nics_rhf,
...) and the tensors from nicstensor_dft (...), finds the points of the
lines among them, and integrates the induced field along every edge. An
edge is a stretch of one line with one type (diatropic, paratropic,
saddle); the short stretches where the line runs across the field and has
no type are shared between their neighbours. The result is printed and
written to stagnation_edges.txt, one row per edge:

    line, edge, type, number of points, length (bohr), first and last point,
    weight (nA/T)

The weight is minus the integral of B_ind along the edge, taken in the
sense of the external field, divided by mu0 and by the external field. It
is positive where the induced field opposes the external one along the
line (a diatropic vortex) and negative where it adds to it. For a closed
line the row "loop" gives the integral once around, which is the current
that passes through the loop (compare with the strength in stagnation.txt:
the two differ by what the basis set loses, since the flux of a current
density that is not divergence-free depends on the surface). An edge of an
open line that leaves the region is cut there: its weight lacks the part
outside (row marked "cut").

Conventions (Turbomole 8.0.1): the files hold minus the shielding tensor in
ppm; in nicstensor_* the row is the component of the induced field and the
column the direction of the external field. 1 ppm x bohr / mu0 = 0.042111
nA/T.
"""
import argparse
import glob
import os
import re
import shutil
import sys

# 1e-6 * a0 / mu0 in nA/T: weight of 1 ppm of the external field over 1 bohr
PPM_BOHR = 1.0e-6 * 0.529177210903e-10 / 1.25663706212e-6 * 1.0e9
KINDS = {0: 'paratropic', 1: 'diatropic', 2: 'saddle', 3: 'undefined'}

# ------------------------------------------------------------------ input

def vtk_array(text, name, conv=float):
    m = re.search(r'Name="%s"[^>]*>(.*?)</DataArray>' % name, text, re.S)
    if not m:
        sys.exit('stagnation.vtp has no array %s: written by an older GIMIC?' % name)
    return [conv(x) for x in m.group(1).split()]


def read_graph(dirname):
    """lines of stagnation.vtp: number, points, kinds, true?, closed?; and the field"""
    fvtp = os.path.join(dirname, 'stagnation.vtp')
    ftxt = os.path.join(dirname, 'stagnation.txt')
    for f in (fvtp, ftxt):
        if not os.path.exists(f):
            sys.exit('%s not found: run gimic with calc=stagnation first, or give its directory with --graph' % f)
    text = open(fvtp).read()
    m = re.search(r'<Points>\s*<DataArray[^>]*>(.*?)</DataArray>', text, re.S)
    xyz = [float(x) for x in m.group(1).split()]
    pts = [tuple(xyz[i:i + 3]) for i in range(0, len(xyz), 3)]
    kind = vtk_array(text, 'kind', int)
    number = vtk_array(text, 'line', int)
    true = vtk_array(text, 'true_stagnation_line', int)
    conn = vtk_array(text, 'connectivity', int)
    offs = vtk_array(text, 'offsets', int)
    field, closed, cut = None, {}, {}
    for row in open(ftxt):
        w = row.split()
        if len(w) == 4 and w[0] == 'field':
            field = [float(x) for x in w[1:]]
        elif len(w) > 4 and w[0] == 'line':
            ends = row.split(None, 4)[4]
            closed[int(w[1])] = ends.startswith('closed')
            cut[int(w[1])] = ['left region' in e for e in ends.split('/')[:2]]
    if field is None:
        sys.exit('%s has no field row' % ftxt)
    lines, start = [], 0
    for o in offs:
        idx = conn[start:o]
        start = o
        n = number[idx[0]]
        lines.append({'number': n, 'points': [pts[i] for i in idx], 'kinds': [kind[i] for i in idx],
                      'true': bool(true[idx[0]]), 'closed': closed.get(n, False), 'cut': cut.get(n, [False, False])})
    return lines, field


def chosen(lines, a):
    if a.lines:
        known = set(l['number'] for l in lines)
        missing = [n for n in a.lines if n not in known]
        if missing:
            sys.exit('--lines: no line %s in stagnation.vtp' % ', '.join(str(n) for n in missing))
        return [l for l in lines if l['number'] in a.lines]
    if a.all:
        return lines
    return [l for l in lines if l['true']]


def key(p):
    return tuple(int(round(x * 1.0e6)) for x in p)


def cell(p):
    return tuple(int(round(x * 1.0e4)) for x in p)


def lookup(bind, p, tol=2.0e-5):
    """the tensor at the point of the file nearest to p, within tol (the files are rounded)"""
    c = cell(p)
    best, tens = tol * tol, None
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            for k in (-1, 0, 1):
                for q, t in bind.get((c[0] + i, c[1] + j, c[2] + k), ()):
                    d = sum((q[m] - p[m]) ** 2 for m in range(3))
                    if d <= best:
                        best, tens = d, t
    return tens

# ------------------------------------------------------------------ points

def main_points(a):
    lines, field = read_graph(a.graph)
    sel = chosen(lines, a)
    if not sel:
        sys.exit('no true stagnation line in stagnation.vtp: choose lines with --lines or take --all')
    block, seen = ['$nics\n'], set()
    for l in sel:
        for p in l['points']:
            if key(p) not in seen:
                seen.add(key(p))
                block.append('%20.12f %20.12f %20.12f\n' % p)
    print('%d lines, %d points' % (len(sel), len(seen)))
    if a.control:
        with open(a.control) as f:
            old = f.readlines()
        if not any(row.startswith('$end') for row in old):
            sys.exit('%s has no $end line' % a.control)
        new, skip = [], False
        for row in old:
            if row.startswith('$nics'):
                skip = True          # an earlier block, also the "$nics dft file=" line of mpshift
                continue
            if row.startswith('$'):
                skip = False
            if skip:
                continue
            if row.startswith('$end'):
                new += block
            new.append(row)
        shutil.copy(a.control, a.control + '.before-nics')
        with open(a.control, 'w') as f:
            f.writelines(new)
        print('$nics block written into %s (the old file is %s.before-nics)' % (a.control, a.control))
    else:
        with open(a.output, 'w') as f:
            f.writelines(block)
        print('$nics block written to %s: put it into control before $end' % a.output)
    print('then run mpshift, and stagnation-edges.py integrate')

# ------------------------------------------------------------------ integrate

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
        for row in f:
            if row.startswith(('$', '#')) or not row.strip():
                continue
            w = row.split()
            pts.append((float(w[0]), float(w[1]), float(w[2])))
    return pts


def read_tensors(path):
    """the tensors of nicstensor_*: three rows of three numbers per point"""
    tens, rows = [], []
    with open(path) as f:
        for row in f:
            w = row.split()
            if len(w) == 3:
                try:
                    rows.append([float(x) for x in w])
                except ValueError:
                    continue
                if len(rows) == 3:
                    tens.append(rows)
                    rows = []
            elif w and rows:
                sys.exit('%s: a tensor with %d rows' % (path, len(rows)))
    return tens


def edge_types(kinds, closed):
    """the type of every point, with the untyped stretches shared between their neighbours"""
    n = len(kinds)
    typ = list(kinds)
    if all(k == 3 for k in kinds):
        return typ
    runs, i = [], 0
    while i < n:
        j = i
        while j < n and kinds[j] == kinds[i]:
            j += 1
        runs.append((i, j))
        i = j
    for m, (i, j) in enumerate(runs):
        if kinds[i] != 3:
            continue
        before = kinds[i - 1] if i > 0 else (kinds[-1] if closed and kinds[-1] != 3 else None)
        after = kinds[j] if j < n else (kinds[0] if closed and kinds[0] != 3 else None)
        if before is None:
            before = after
        if after is None:
            after = before
        if before is None:        # closed line: the run wraps round, typed by the other end of the wrap
            before = after = next(k for k in kinds if k != 3)
        half = i + (j - i + 1) // 2
        for q in range(i, j):
            typ[q] = before if q < half else after
    return typ


def integrate_line(l, bind, b):
    """edges of one line: dicts with type, points, length, weight; None if a point has no tensor"""
    p, n = l['points'], len(l['points'])
    f = []
    for q in p:
        t = lookup(bind, q)
        if t is None:
            return None
        f.append([sum(t[i][j] * b[j] for j in range(3)) for i in range(3)])
    typ = edge_types(l['kinds'], l['closed'])
    nseg = n if l['closed'] else n - 1
    # the pieces: each segment is cut at its midpoint, each half goes with its own point
    edges, cur = [], None
    for s in range(nseg):
        i, j = s, (s + 1) % n
        d = [p[j][k] - p[i][k] for k in range(3)]
        dist = sum(x * x for x in d) ** 0.5
        halves = [(i, sum((0.75 * f[i][k] + 0.25 * f[j][k]) * 0.5 * d[k] for k in range(3))),
                  (j, sum((0.25 * f[i][k] + 0.75 * f[j][k]) * 0.5 * d[k] for k in range(3)))]
        for q, val in halves:
            if cur is None or typ[q] != cur['kind']:
                cur = {'kind': typ[q], 'first': q, 'last': q, 'length': 0.0, 'integral': 0.0, 'along': 0.0}
                edges.append(cur)
            cur['last'] = q
            cur['length'] += 0.5 * dist
            cur['integral'] += val
            cur['along'] += 0.5 * sum(d[k] * b[k] for k in range(3))
    if l['closed'] and len(edges) > 1 and edges[0]['kind'] == edges[-1]['kind']:
        last = edges.pop()
        first = edges[0]
        first['first'] = last['first']
        for k in ('length', 'integral', 'along'):
            first[k] += last[k]
    for e in edges:
        # in the sense of the field; an edge across the field keeps the sense of the line
        sense = -1.0 if e['along'] < 0 else 1.0
        e['weight'] = -sense * e['integral'] * PPM_BOHR
        e['npoints'] = (e['last'] - e['first']) % n + 1
    return edges


def main_integrate(a):
    lines, field = read_graph(a.graph)
    if a.field:
        field = a.field
    norm = sum(x * x for x in field) ** 0.5
    if norm == 0:
        sys.exit('--field: not the zero vector')
    b = [x / norm for x in field]
    fpts = find(a.dir, 'nics', a.nics)
    ften = find(a.dir, 'nicstensor', a.nicstensor)
    pts, tens = read_points(fpts), read_tensors(ften)
    if len(pts) != len(tens):
        sys.exit('%s has %d points, %s has %d tensors' % (fpts, len(pts), ften, len(tens)))
    bind = {}
    for q, t in zip(pts, tens):
        bind.setdefault(cell(q), []).append((q, t))
    out = ['# Weights of the edges of the stagnation graph (nA/T): minus the integral of the induced magnetic\n',
           '# field along the edge in the sense of the external field, over mu0 (stagnation-edges.py).\n',
           '# Induced field from %s and %s, external field along %.6f %.6f %.6f.\n' % (fpts, ften, b[0], b[1], b[2]),
           '# "loop": once around a closed line = the current through the loop. "cut": the line leaves the region.\n',
           '#    line edge  type        points  length   first point (bohr)            last point (bohr)'
           '               weight\n']
    done, skipped = 0, []
    for l in chosen(lines, a):
        edges = integrate_line(l, bind, b)
        if edges is None:
            skipped.append(l['number'])
            continue
        done += 1
        p = l['points']
        for m, e in enumerate(edges, 1):
            end = not l['closed'] and ((l['cut'][0] and e['first'] == 0) or (l['cut'][-1] and e['last'] == len(p) - 1))
            out.append('edge %4d %4d  %-10s %6d %8.3f  %9.4f %9.4f %9.4f  %9.4f %9.4f %9.4f  %10.4f%s\n'
                       % ((l['number'], m, KINDS[e['kind']], e['npoints'], e['length']) + p[e['first']] + p[e['last']]
                          + (e['weight'], '  cut' if end else '')))
        if l['closed']:
            total = -sum(e['integral'] for e in edges) * PPM_BOHR
            out.append('loop %4d       %-10s %6d %8.3f  %s  %10.4f\n'
                       % (l['number'], '', len(p), sum(e['length'] for e in edges), ' ' * 60, abs(total)))
    if not done:
        sys.exit('no line of stagnation.vtp has all its points in %s: were the points written with '
                 '"stagnation-edges.py points" from this stagnation.vtp, in the same coordinates?' % fpts)
    if skipped:
        out.append('# lines without induced field at all their points, left out: %s\n' % ' '.join(str(n) for n in skipped))
    sys.stdout.writelines(out)
    with open(a.output, 'w') as f:
        f.writelines(out)
    print('written %s' % a.output)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='command')
    for name, text in (('points', 'write the points of the stagnation lines as NICS points for mpshift'),
                       ('integrate', 'integrate the induced field of mpshift along the edges')):
        s = sub.add_parser(name, help=text)
        s.add_argument('--graph', default='.', metavar='DIR', help='directory with stagnation.vtp and stagnation.txt [.]')
        s.add_argument('--lines', nargs='+', type=int, metavar='N', help='only these lines (numbers of stagnation.txt)')
        s.add_argument('--all', action='store_true', help='all traced lines, not only the true stagnation lines')
        if name == 'points':
            s.add_argument('--control', metavar='FILE', help='put the block into this control file')
            s.add_argument('-o', '--output', default='stagnation.nics', help='file for the block without --control [stagnation.nics]')
        else:
            s.add_argument('--dir', default='.', help='directory of the mpshift run [.]')
            s.add_argument('--nics', metavar='FILE', help='file with the points [nics_dft, nics_rhf, ...]')
            s.add_argument('--nicstensor', metavar='FILE', help='file with the tensors [nicstensor_dft, ...]')
            s.add_argument('--field', nargs=3, type=float, metavar='B',
                           help='direction of the external field [the field of stagnation.txt]')
            s.add_argument('-o', '--output', default='stagnation_edges.txt', help='output file [stagnation_edges.txt]')
    a = ap.parse_args()
    if a.command == 'points':
        main_points(a)
    elif a.command == 'integrate':
        main_integrate(a)
    else:
        ap.print_help()


if __name__ == '__main__':
    main()
