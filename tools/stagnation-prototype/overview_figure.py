"""Overview picture of the lines where the current is parallel to B, from the lines.npz files of stagnation_prototype.py.

    python overview_figure.py OUTDIR FIGURE.png      (OUTDIR holds benzene/, thiophene/, thiazole/, LiH/)
"""
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

MOLS = ['benzene', 'thiophene', 'thiazole', 'LiH']
STYLE = {0: dict(color='#D55E00', ls='-', lw=1.6, label='paratropic vortex line'),
         1: dict(color='#0072B2', ls='-', lw=1.6, label='diatropic vortex line'),
         2: dict(color='#6B6B6B', ls=(0, (2.2, 1.4)), lw=1.1, label='saddle line'),
         3: dict(color='#111111', ls=(0, (0.8, 1.2)), lw=1.3, label='line across B (type undefined)')}


def draw(ax, d, a, b, lim, atoms=True):
    E, c = d['E'], d['centre']
    n = len([k for k in d.files if k.startswith('r_')])
    for i in range(n):
        P = (d['r_%d' % i] - c) @ E.T; kind = d['kind_%d' % i]
        cut = np.concatenate([[0], np.nonzero(np.diff(kind))[0] + 1, [len(kind)]])
        for s, e in zip(cut[:-1], cut[1:]):
            st = {k: v for k, v in STYLE[int(kind[s])].items() if k != 'label'}
            ax.plot(P[s:min(e + 1, len(P)), a], P[s:min(e + 1, len(P)), b], solid_capstyle='round', **st)
    Z = (d['zeros'] - c) @ E.T
    if len(Z):
        ax.plot(Z[:, a], Z[:, b], 'o', ms=2.6, mfc='k', mec='w', mew=0.3, zorder=5)
    X = (d['atoms'] - c) @ E.T
    for s, x in zip(d['symbols'], X if atoms else []):
        ax.text(x[a], x[b], str(s), ha='center', va='center', fontsize=9, color='k', zorder=6,
                bbox=dict(boxstyle='circle,pad=0.12', fc='w', ec='#6B6B6B', lw=0.5, alpha=0.85))
    ax.set_xlim(-lim, lim); ax.set_aspect('equal')


def figure(outdir):
    plt.rcParams.update({'font.size': 11, 'axes.titlesize': 11, 'axes.labelsize': 11, 'xtick.labelsize': 9, 'ytick.labelsize': 9,
                         'legend.fontsize': 10, 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False})
    fig, axs = plt.subplots(2, 4, figsize=(12.5, 6.6), layout='constrained', gridspec_kw=dict(height_ratios=[2, 1]))
    for k, m in enumerate(MOLS):
        d = np.load(Path(outdir) / m / 'lines.npz', allow_pickle=True)
        lim = max(np.abs((d['atoms'] - d['centre']) @ d['E'].T).max() + 2.0, 4.0)
        draw(axs[0, k], d, 0, 1, lim); axs[0, k].set_ylim(-lim, lim)
        draw(axs[1, k], d, 0, 2, lim, atoms=False); axs[1, k].set_ylim(-3, 3)
        axs[0, k].set_title(m if m == 'LiH' else m.capitalize())
        axs[1, k].set_xlabel('x (bohr)')
    axs[0, 0].set_ylabel('y (bohr)\nseen along B'); axs[1, 0].set_ylabel('height along B (bohr)\nseen from the side,\ncut at 3 bohr')
    h = [Line2D([], [], **STYLE[k]) for k in (1, 0, 2)] + [Line2D([], [], ls='', marker='o', ms=4, mfc='k', mec='w',
                                                              label='true stagnation point (J = 0)')]
    fig.legend(handles=h, loc='outside lower center', ncols=4)
    import glob
    level = open(sorted(glob.glob(str(sys.argv[1]) + '/*/stagnation.txt'))[0]).readline().split(',')[1].strip()
    fig.suptitle('Lines on which the current is parallel to B, ' + level, x=0.01, ha='left')
    return fig


if __name__ == '__main__':
    figure(sys.argv[1]).savefig(sys.argv[2], dpi=200)
