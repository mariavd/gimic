#!/usr/bin/env python3
"""streamfunction-plot: draw the field-integrated current density.

    (run gimic with calc=streamfunction: streamfunction.txt)
    streamfunction-plot.py [streamfunction.txt ...] [--step 1.0] [-o map.png]

Draws the flow lines of the current density integrated along the magnetic
field. They are contour lines of the stream function: the same current, --step,
flows between any two neighbouring lines, so that a current strength is read
by counting lines. Several files are drawn side by side with one step.

The field points towards the reader. Blue: the line circulates in the
diatropic sense (clockwise), red: paratropic (anticlockwise); darker where
the integrated current is stronger. The arrows show the direction of the
charge current. The colour of a point is that of the innermost flow line
around it; lines weaker than the error of the stream function (the largest
difference between two paths, printed by GIMIC) do not count for the colour.
Dots: nuclei.

The figure states the error of the stream function (the largest difference
between two paths). Without --step the lines are not closer than this error.
GIMIC writes no map at all if the error is too large for one.

The levels are the odd multiples of half the step, so that no line lies at
zero, where the stream function far from the molecule is only numerical noise.

Needs numpy, scipy and matplotlib.
"""
import argparse
import os
import sys

try:
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from PIL import Image, ImageDraw
    from scipy.interpolate import RectBivariateSpline
except ImportError as e:
    sys.exit('streamfunction-plot.py needs numpy, scipy and matplotlib (with pillow): %s' % e)

BLUE, RED = plt.get_cmap('Blues'), plt.get_cmap('Reds')


class Map:
    """a streamfunction.txt"""

    def __init__(self, fname):
        self.atoms, self.unit, self.noise, n = [], 'nA/T', 0.0, None
        with open(fname) as f:
            for line in f:
                if not line.startswith('#'):
                    continue
                w = line[1:].split()
                if w[:1] == ['points']:
                    n = int(w[1]), int(w[2])
                elif w[:1] == ['unit']:
                    self.unit = w[1]
                elif w[:1] in (['path_difference'], ['border']):
                    self.noise = max(self.noise, float(w[1]))
                elif w[:1] == ['atom']:
                    self.atoms.append((w[1], float(w[2]), float(w[3])))
        if n is None:
            sys.exit('%s: not written by calc=streamfunction' % fname)
        d = np.loadtxt(fname)
        if d.shape != (n[0] * n[1], 5):
            sys.exit('%s: incomplete file' % fname)
        d = d.reshape(n[1], n[0], 5)
        self.x, self.y = d[0, :, 0], d[:, 0, 1]
        self.psi, self.k = d[:, :, 2], np.hypot(d[:, :, 3], d[:, :, 4])

    def refine(self, spacing):
        """splines on a finer grid, for smooth lines"""
        x, y = (np.linspace(q[0], q[-1], max(len(q), int(round((q[-1] - q[0]) / spacing)) + 1)) for q in (self.x, self.y))
        self.psi, self.k = (RectBivariateSpline(self.y, self.x, f)(y, x) for f in (self.psi, self.k))
        self.k = np.maximum(self.k, 0.0)
        self.x, self.y = x, y


def flow_lines(ax, m, levels):
    """the contour lines at these levels as arrays of points, closed ones and
    lines that leave the map"""
    cs = ax.contour(m.x, m.y, m.psi, levels=levels, linewidths=0)
    lines = [seg for segs in cs.allsegs for seg in segs if len(seg) > 2]
    if hasattr(cs, 'remove'):
        cs.remove()
    closed = [q for q in lines if np.allclose(q[0], q[-1])]
    return closed, [q for q in lines if not np.allclose(q[0], q[-1])]


def area(q):
    x, y = q[:, 0], q[:, 1]
    return 0.5 * np.sum(x[:-1] * y[1:] - x[1:] * y[:-1])


def clockwise(m, q):
    """q in the direction of the charge current: psi is higher on its right,
    since the current runs clockwise around a maximum. Contours come from
    matplotlib with one fixed orientation, which is checked, not assumed."""
    i = int(np.argmax(np.hypot(*np.diff(q, axis=0).T)))
    a, b = q[i], q[i + 1]
    t = (b - a) / np.hypot(*(b - a))
    h = 0.5 * min(m.x[1] - m.x[0], m.y[1] - m.y[0])
    right = np.array([t[1], -t[0]]) * h
    c = 0.5 * (a + b)
    return q if value(m, c + right) >= value(m, c - right) else q[::-1]


def value(m, p):
    """bilinear interpolation of psi"""
    i = min(max(int((p[0] - m.x[0]) / (m.x[1] - m.x[0])), 0), len(m.x) - 2)
    j = min(max(int((p[1] - m.y[0]) / (m.y[1] - m.y[0])), 0), len(m.y) - 2)
    u, v = (p[0] - m.x[i]) / (m.x[i + 1] - m.x[i]), (p[1] - m.y[j]) / (m.y[j + 1] - m.y[j])
    f = m.psi
    return (1 - v) * ((1 - u) * f[j, i] + u * f[j, i + 1]) + v * ((1 - u) * f[j + 1, i] + u * f[j + 1, i + 1])


def senses(ax, m, n=150):
    """1 where the innermost flow line around a point is diatropic, -1 where
    it is paratropic. Far outside, where the lines are weaker than the noise,
    the sign of the stream function."""
    # levels at quantiles as well, so that weak regions get their lines
    lev = np.concatenate([np.quantile(m.psi, np.linspace(0, 1, n + 2)[1:-1]),
                          np.linspace(m.psi.min(), m.psi.max(), n + 2)[1:-1]])
    lev = np.unique(lev[np.abs(lev) > min(m.noise, 0.1 * np.abs(m.psi).max())])
    image = Image.fromarray(np.where(m.psi < 0, 1, 2).astype(np.uint8))
    if len(lev):
        # large ones first, the smaller ones inside overwrite them
        pen = ImageDraw.Draw(image)
        origin, step = np.array([m.x[0], m.y[0]]), np.array([m.x[1] - m.x[0], m.y[1] - m.y[0]])
        for q in sorted(flow_lines(ax, m, lev)[0], key=lambda q: -abs(area(q))):
            pen.polygon([tuple(v) for v in (q - origin) / step], fill=2 if area(clockwise(m, q)) < 0 else 1)
    return np.where(np.asarray(image) == 2, 1, -1)


def draw(ax, m, step, kmax):
    s = senses(ax, m)
    shade = np.clip(m.k / kmax, 0, 1) ** 0.5
    rgb = np.ones(m.psi.shape + (3,))
    for sign, cmap in ((1, BLUE), (-1, RED)):
        # from white; not up to the darkest colours, which hide the lines
        c = cmap(0.1 + 0.7 * shade[s == sign])[:, :3]
        fade = np.minimum(shade[s == sign] / 0.15, 1)[:, None]
        rgb[s == sign] = 1 - fade * (1 - c)
    dx, dy = 0.5 * (m.x[1] - m.x[0]), 0.5 * (m.y[1] - m.y[0])
    ax.imshow(rgb, origin='lower', extent=(m.x[0] - dx, m.x[-1] + dx, m.y[0] - dy, m.y[-1] + dy), interpolation='bilinear')

    lo, hi = np.floor(m.psi.min() / step - 0.5), np.ceil(m.psi.max() / step + 0.5)
    levels = (np.arange(lo, hi + 1) + 0.5) * step
    levels = levels[(levels > m.psi.min()) & (levels < m.psi.max())]
    count = 0
    if len(levels):
        closed, still_open = flow_lines(ax, m, levels)
        count = len(closed)
        size = max(m.x[-1] - m.x[0], m.y[-1] - m.y[0])
        for number, q in enumerate(closed + still_open):
            q = clockwise(m, q)
            ax.plot(q[:, 0], q[:, 1], color='#1a1a1a', lw=0.9, solid_joinstyle='round')
            # one arrowhead; its place moves on from line to line
            length = np.concatenate([[0], np.cumsum(np.hypot(*np.diff(q, axis=0).T))])
            if length[-1] < 0.03 * size:
                continue
            at = (0.13 + 0.381966 * number) % 1.0 * length[-1]
            half = min(0.008 * size, 0.1 * length[-1])
            a, b = (np.array([np.interp(t % length[-1], length, q[:, c]) for c in (0, 1)]) for t in (at - half, at + half))
            ax.annotate('', xy=b, xytext=a, arrowprops=dict(arrowstyle='-|>', color='#1a1a1a', lw=0, mutation_scale=9,
                                                          shrinkA=0, shrinkB=0))
    ax.plot([a[1] for a in m.atoms], [a[2] for a in m.atoms], 'o', ms=4, mfc='white', mec='#1a1a1a', mew=0.8)
    ax.set_xlim(m.x[0], m.x[-1])
    ax.set_ylim(m.y[0], m.y[-1])
    ax.set_aspect('equal')
    ax.set_xlabel('x / bohr')
    return count


def nice_step(span, noise):
    """1, 2 or 5 times a power of ten, for about 12 lines, not below the noise"""
    x = max(span / 12.0, noise)
    p = 10.0 ** np.floor(np.log10(x))
    steps = [f * p for f in (1, 2, 5, 10) if f * p >= noise]
    return float(min(steps, key=lambda s: abs(np.log(s / x))))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('files', nargs='*', default=['streamfunction.txt'], metavar='FILE')
    ap.add_argument('--step', type=float, help='current between neighbouring lines, in nA/T [about 12 lines, not below the error]')
    ap.add_argument('--titles', nargs='+', help='one title per file')
    ap.add_argument('--kmax', type=float, help='integrated current (nA/T per bohr) at the darkest colour [99 %% quantile]')
    ap.add_argument('-o', '--output', default='streamfunction.png', help='.png, .pdf or .svg [streamfunction.png]')
    a = ap.parse_args()
    if a.step is not None and a.step <= 0 or a.kmax is not None and a.kmax <= 0:
        sys.exit('--step and --kmax must be positive')
    if a.titles and len(a.titles) != len(a.files):
        sys.exit('--titles: one for each file')
    for f in a.files:
        if not os.path.isfile(f):
            sys.exit('no file %s (run gimic with calc=streamfunction)' % f)
    maps = [Map(f) for f in a.files]
    span = max(np.ptp(m.psi) for m in maps)
    if not span > 0:
        sys.exit('the stream function is constant: no current')
    noise = max(m.noise for m in maps)
    step = a.step or nice_step(span, noise)
    if span / step > 500:
        sys.exit('--step %g gives %d lines, take a larger one' % (step, span / step))
    kmax = a.kmax or max(np.quantile(m.k, 0.99) for m in maps)
    fig, axes = plt.subplots(1, len(maps), figsize=(5.6 * len(maps), 5.9), squeeze=False, layout='constrained')
    for i, (ax, m) in enumerate(zip(axes[0], maps)):
        m.refine(0.05)
        n = draw(ax, m, step, kmax)
        if a.titles:
            ax.set_title(a.titles[i])
        print('%s: %d closed lines, %g %s between neighbouring lines' % (a.files[i], n, step, m.unit))
    axes[0][0].set_ylabel('y / bohr')
    fig.supxlabel('%g %s between neighbouring lines; field towards the reader; blue diatropic, red paratropic\n'
                  'error of the stream function up to %.2g %s' % (step, maps[0].unit, noise, maps[0].unit),
                  fontsize=9, color='#b00000' if noise > 0.1 * span else 'black')
    fig.savefig(a.output, dpi=200)
    print('written %s' % a.output)


if __name__ == '__main__':
    main()
