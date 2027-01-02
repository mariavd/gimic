#!/usr/bin/env python3
"""
Table of the properties of finite-field currents at several field strengths.

GIMIC computes, for the density of a calculation in one magnetic field
(xdensff with Essential.prop=on, or gimic-prepare --mode shielding with an
XDENS_FF file), the field of the current at the nuclei and its magnetic
moment, and writes them to ff_properties.json. This script collects those
files from several runs of the same molecule in fields of the same direction
and prints them against the field strength:

    finite-field-table.py B0.01 B0.02 B0.05 [--csv table.csv] [--part orbital]

Each argument is a ff_properties.json, a run directory with one, or the
directory in which gimic-prepare made its run directory "shielding".

The quantities are secants: -B_ind.B/B^2 (the shielding along the field) and
m.B/B^2 (the magnetizability along the field). For a closed shell away from
level crossings both are even functions of the field strength, and with
three or more fields the script fits a + c B^2 to each: a is the value at
zero field, which linear response gives, and c the first correction. With
--fit 4 a term d B^4 is added (four or more fields).

The spin part of an open shell is not proportional to the field: its field
at a nucleus is printed in tesla and its moment in Bohr magnetons, and
nothing is fitted to it.
"""
import argparse
import json
import os
import sys

AU2TESLA = 2.35051757077e5


def find(path):
    for name in (path, os.path.join(path, 'ff_properties.json'), os.path.join(path, 'shielding', 'ff_properties.json')):
        if os.path.isfile(name):
            return name
    sys.exit('%s: no ff_properties.json' % path)


def solve(a, y):
    """least squares by the normal equations and Gauss elimination (small,
    well-scaled systems: the columns are divided by their largest element)"""
    n = len(a[0])
    scale = [max(abs(row[j]) for row in a) or 1.0 for j in range(n)]
    a = [[row[j] / scale[j] for j in range(n)] for row in a]
    m = [[sum(r[i] * r[j] for r in a) for j in range(n)] + [sum(r[i] * v for r, v in zip(a, y))] for i in range(n)]
    for i in range(n):
        piv = max(range(i, n), key=lambda k: abs(m[k][i]))
        m[i], m[piv] = m[piv], m[i]
        for k in range(i + 1, n):
            f = m[k][i] / m[i][i]
            m[k] = [p - f * q for p, q in zip(m[k], m[i])]
    x = [0.0] * n
    for i in reversed(range(n)):
        x[i] = (m[i][n] - sum(m[i][j] * x[j] for j in range(i + 1, n))) / m[i][i]
    return [v / s for v, s in zip(x, scale)]


def fit(b, y, order):
    """coefficients of a + c B^2 (+ d B^4) and the largest residual"""
    powers = list(range(0, order + 1, 2))
    coef = solve([[x ** k for k in powers] for x in b], y)
    resid = max(abs(sum(c * x ** k for c, k in zip(coef, powers)) - v) for x, v in zip(b, y))
    return coef, resid


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('runs', nargs='+', help='ff_properties.json files or their directories')
    ap.add_argument('--part', choices=('total', 'orbital'), default=None,
                    help='which part of the current the fitted columns are for [orbital when the files have spin '
                         'matrices, else total]')
    ap.add_argument('--fit', type=int, choices=(2, 4), default=2, help='highest power of B in the fit [2]')
    ap.add_argument('--csv', metavar='FILE', help='also write the table as a CSV file')
    args = ap.parse_args()

    runs = []
    for path in args.runs:
        name = find(path)
        with open(name) as f:
            runs.append((name, json.load(f)))
    runs.sort(key=lambda r: r[1]['field_strength'])
    first = runs[0][1]
    unit = [x / first['field_strength'] for x in first['field']]
    atoms = [(n['atom'], n['element']) for n in first['nuclei']]
    spin = first['spin_matrices']
    for name, r in runs[1:]:
        u = [x / r['field_strength'] for x in r['field']]
        if max(abs(p - q) for p, q in zip(u, unit)) > 1e-6:
            sys.exit('%s: the field has another direction than in %s; a series is for one direction' % (name, runs[0][0]))
        if [(n['atom'], n['element']) for n in r['nuclei']] != atoms or r['spin_matrices'] != spin:
            sys.exit('%s: other nuclei or another kind of density than in %s' % (name, runs[0][0]))
    for (n1, r1), (n2, r2) in zip(runs, runs[1:]):
        if r2['field_strength'] - r1['field_strength'] < 1e-12 * r2['field_strength']:
            sys.exit('%s and %s are for the same field' % (n1, n2))
    part = args.part or ('orbital' if spin else 'total')
    have_moment = all('moment_total' in r for _, r in runs)
    b = [r['field_strength'] for _, r in runs]

    columns = [('B / a.u.', b), ('B / T', [x * AU2TESLA for x in b])]
    fitted = []
    for i, (k, el) in enumerate(atoms):
        y = [r['nuclei'][i]['shielding_along_field_ppm_' + part] for _, r in runs]
        columns.append(('sigma %s%d %s / ppm' % (el, k, part), y))
        fitted.append(('shielding along the field at %s%d, %s (ppm)' % (el, k, part), y))
        if spin:
            columns.append(('B_spin %s%d / T' % (el, k),
                            [sum(x * u for x, u in zip(r['nuclei'][i]['induced_field_spin'], unit)) * AU2TESLA
                             for _, r in runs]))
    if have_moment:
        y = [r['moment_along_field_' + part] / r['field_strength'] for _, r in runs]
        columns.append(('m/B %s / a.u.' % part, y))
        fitted.append(('moment along the field / B, %s (a.u.)' % part, y))
        if spin:
            columns.append(('m spin / mu_B', [2 * r['moment_along_field_spin'] for _, r in runs]))

    print('Field along (%.6f, %.6f, %.6f); %d field strengths' % (tuple(unit) + (len(runs),)))
    if spin:
        print('With spin matrices: sigma and m/B are for the %s current; B_spin is the field of the spin current at the '
              'nucleus\nalong the applied field, m spin the moment of the spin along it.' % part)
    width = [max(len(h), 14) + 2 for h, _ in columns]
    print(''.join(h.rjust(w) for (h, _), w in zip(columns, width)))
    for j in range(len(runs)):
        print(''.join(('%.8g' % col[j]).rjust(w) for (_, col), w in zip(columns, width)))

    need = args.fit // 2 + 2
    if len(runs) >= need:
        terms = ' + c B^2' + (' + d B^4' if args.fit == 4 else '')
        print('\nFit of a%s (B in a.u.) to the %d fields; it holds for a closed shell away from level crossings' %
              (terms, len(runs)))
        print('%-52s %16s %16s%s %12s' % ('', 'a (zero field)', 'c', '%16s' % 'd' if args.fit == 4 else '',
                                         'residual'))
        for label, y in fitted:
            coef, resid = fit(b, y, args.fit)
            print('%-52s %16.6f %16.6f%s %12.1e' % (label, coef[0], coef[1],
                                                   '%16.6f' % coef[2] if args.fit == 4 else '', resid))
    else:
        print('\nNo fit: a%s needs %d or more field strengths' % (' + c B^2' + (' + d B^4' if args.fit == 4 else ''),
                                                                   need))
    if args.csv:
        with open(args.csv, 'w') as f:
            f.write(','.join('"%s"' % h for h, _ in columns) + '\n')
            for j in range(len(runs)):
                f.write(','.join(repr(col[j]) for _, col in columns) + '\n')
        print('written %s' % args.csv)


if __name__ == '__main__':
    main()
