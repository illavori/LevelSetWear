# ======================================================================
# LevelSetWear, figure 22 of the article (Newton iterations, fretting)
#
# Written by Iñigo Llavori
#
# I. Llavori, Wear simulation on a fixed mesh with level sets
# and immersed frictional contact,
# submitted for publication. Mondragon Unibertsitatea.
# https://github.com/illavori/LevelSetWear       BSD 3-Clause
# ======================================================================
# Newton iterations per increment in each wear block against the fraction
# of the test, (a) gross slip fretting of McColl et al. (2004) and (b)
# partial slip fretting of Mohd Tobi et al. (2009). Level set model, median
# (line) and range (band) of all the runs of Tables 6 and 7. Mesh-motion
# model, median (crosses) and range (grey band) of the runs with elements of
# 20 to 5 um in (a) and of the runs of Table 7 in (b). Each run is
# interpolated on 100 points of the fraction of the test.
# Reads runs_level_set.csv and runs_mesh_motion.csv of this folder
# (level_set.csv and mesh_motion.csv are the gross slip runs of the article,
# written by example 05).
#   python plot.py      -> iterations.pdf / iterations.png
import os

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
META = lambda e: ({'Author': 'Iñigo Llavori', 'Creator': 'Iñigo Llavori'}
                  if e == 'pdf' else {'Author': 'Iñigo Llavori'})


def runs(name):
    """{test: {run: (fraction, iterations)}} of a CSV file of this folder"""
    out = {}
    with open(os.path.join(HERE, name), encoding='utf-8') as f:
        rows = [l.strip().split(',') for l in f if not l.startswith('#')][1:]
    for t, r, x, y in rows:
        a = out.setdefault(t, {}).setdefault(r, ([], []))
        a[0].append(float(x))
        a[1].append(float(y))
    return out


plt.rcParams.update({'font.family': 'serif', 'font.serif': ['Times New Roman'],
                     'mathtext.fontset': 'stix', 'font.size': 10,
                     'axes.labelsize': 10, 'xtick.labelsize': 9,
                     'ytick.labelsize': 9, 'legend.fontsize': 8})
DARK, MID, GREY = '#003d3d', '#00a0a5', '0.45'
LS, MM = runs('runs_level_set.csv'), runs('runs_mesh_motion.csv')
W1 = 252/72.27
fig, axs = plt.subplots(2, 1, figsize=(W1, 1.3*W1), sharex=True)
fig.subplots_adjust(left=0.15, right=0.97, bottom=0.1, top=0.98, hspace=0.12)
xg = np.linspace(0.01, 1, 100)
for k, (ax, test) in enumerate(zip(axs, ('gross_slip', 'partial_slip'))):
    Y = np.array([np.interp(xg, *r) for r in LS[test].values()])
    ax.fill_between(xg, Y.min(0), Y.max(0), color=MID, alpha=0.25, lw=0)
    ax.plot(xg, np.median(Y, 0), color=DARK, lw=1.2)
    M = np.array([np.interp(xg, *r) for r in MM[test].values()])
    ax.fill_between(xg, M.min(0), M.max(0), color=GREY, alpha=0.2, lw=0)
    ax.plot(xg, np.median(M, 0), 'x', color=GREY, ms=2.5, mew=0.6)
    ax.text(0.03, 0.94, '(%s) %s' % ('ab'[k], test.replace('_', ' ')), transform=ax.transAxes,
            va='top')
    ax.set_ylim(0, 5.5)
    ax.set_ylabel('iterations per increment')
axs[0].legend([plt.Line2D([], [], color=DARK, lw=1.2),
               plt.Rectangle((0, 0), 1, 1, color=MID, alpha=0.25, lw=0),
               plt.Line2D([], [], color=GREY, ls='none', marker='x', ms=2.5, mew=0.6),
               plt.Rectangle((0, 0), 1, 1, color=GREY, alpha=0.2, lw=0)],
              ['level set, median', 'level set, range', 'mesh motion, median',
               'mesh motion, range'],
              frameon=False, loc='lower right', ncol=2)
axs[1].set_xlim(0, 1)
axs[1].set_xlabel(r'fraction of the test $N/N_\mathrm{end}$')
for e in ('pdf', 'png'):
    fig.savefig(os.path.join(HERE, 'iterations.' + e), dpi=300, metadata=META(e))
