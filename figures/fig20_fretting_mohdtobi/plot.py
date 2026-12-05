# ======================================================================
# LevelSetWear, figure 20 of the article (fretting with cyclic plasticity,
# Mohd Tobi et al. 2009)
#
# Written by Iñigo Llavori
#
# I. Llavori, Wear simulation on a fixed mesh with level sets
# and immersed frictional contact,
# submitted for publication. Mondragon Unibertsitatea.
# https://github.com/illavori/LevelSetWear       BSD 3-Clause
# ======================================================================
# Partial slip fretting test of Mohd Tobi et al. (2009), Ti-6Al-4V, 1000 N,
# elastic-plastic material. Level set model (lines) and mesh-motion model on
# the same mesh (crosses).
#   (a) worn surface of the flat after 60 000 and 300 000 cycles, wear alone,
#       with the profile measured after 300 000 cycles (grey), digitised from
#       Mohd Tobi, Ding, Bandak, Leen and Shipway, Wear 267 (2009) 270-282,
#       Fig. 7a
#   (b) contact pressure at the end of the cycle
#   (c) worn area of the flat against the number of cycles
# Reads the CSV files of this folder.
#   python plot.py      -> tob.pdf / tob.png
import os

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
META = lambda e: ({'Author': 'Iñigo Llavori', 'Creator': 'Iñigo Llavori'}
                  if e == 'pdf' else {'Author': 'Iñigo Llavori'})


def load(name):
    """Columns of a CSV file of this folder, {header: array}."""
    with open(os.path.join(HERE, name), encoding='utf-8') as f:
        lines = [l.strip().split(',') for l in f if not l.startswith('#')]
    return {c: np.array([float(r[i]) for r in lines[1:]]) for i, c in enumerate(lines[0])}


plt.rcParams.update({'font.family': 'serif', 'font.serif': ['Times New Roman'],
                     'mathtext.fontset': 'stix', 'font.size': 10,
                     'axes.labelsize': 10, 'axes.titlesize': 10,
                     'xtick.labelsize': 9, 'ytick.labelsize': 9, 'legend.fontsize': 8})
NS, SHADES = (60000, 300000), ['#00a0a5', '#003d3d']                  # light to dark with N
NP, PSHADES = (3000, 60000, 150000, 300000), ['0.6', '#00a0a5', '#006d70', '#003d3d']
XT = ([-0.3, -0.2, -0.1, 0, 0.1, 0.2, 0.3], ['$-0.3$', '$-0.2$', '$-0.1$', '0', '0.1', '0.2', '0.3'])
cyc = lambda n: '%s cycles' % format(n, ',').replace(',', ' ')

W1 = 252/72.27
fig = plt.figure(figsize=(W1, 1.85*W1))
gs = fig.add_gridspec(3, 1, left=0.15, right=0.97, bottom=0.075, top=0.99,
                      hspace=0.36, height_ratios=(1, 0.85, 0.85))
ax, ap, ac = (fig.add_subplot(gs[i]) for i in range(3))
# (a) worn surface
me, ls, um = load('measured_mohdtobi2009.csv'), load('surface_level_set.csv'), load('surface_mesh_motion.csv')
ax.plot(me['x_mm'], me['y_um'], color='0.6', lw=0.8)
hs = []
for n, col in zip(NS, SHADES):
    m = ls['cycles'] == n
    hs += ax.plot(ls['x_mm'][m], ls['y_um'][m], color=col, lw=1.3)
    # crosses joined by a thin dotted line, so that the walls of the stick
    # zone show (one node every 10 um)
    m = um['cycles'] == n
    ax.plot(um['x_mm'][m], um['y_um'][m], 'x:', color=col, ms=3, mew=0.7, lw=0.6)
ax.text(0.03, 0.95, '(a)', transform=ax.transAxes, va='top')
ax.set_ylabel(r'worn surface of the flat [$\mu$m]')
st1 = [ax.plot([], [], color='0.6', lw=0.8)[0], ax.plot([], [], color='k', lw=1.3)[0],
       ax.plot([], [], 'kx:', ms=3, mew=0.7, lw=0.6)[0]]
l1 = ax.legend(st1, ['measured', 'level set', 'mesh motion'], frameon=False, ncol=3,
               loc='lower center', handlelength=1.8, borderaxespad=0.2, columnspacing=1.2,
               bbox_to_anchor=(0.5, 0.09))
ax.add_artist(l1)
ax.legend(hs, [cyc(n) for n in NS], frameon=False, ncol=2, loc='lower center',
          handlelength=1.8, borderaxespad=0.2, columnspacing=1.2)
ax.set_xlim(-0.3, 0.3)
ax.set_xticks(XT[0])
ax.set_xticklabels(XT[1])
ax.set_ylim(-4.0, 2.0)
ax.set_yticks([-2, -1, 0, 1, 2])
ax.set_yticklabels(['$-2$', '$-1$', '0', '1', '2'])
ax.set_xlabel('$x$ [mm]')
# (b) contact pressure at the end of the cycle
pl, pu = load('pressure_level_set.csv'), load('pressure_mesh_motion.csv')
hp = []
for n, col in zip(NP, PSHADES):
    m = pl['cycles'] == n
    hp += ap.plot(pl['x_mm'][m], pl['p_MPa'][m], color=col, lw=1.1)
    m = pu['cycles'] == n
    ap.plot(pu['x_mm'][m], pu['p_MPa'][m], 'x', color=col, ms=2.5, mew=0.6)
ap.legend(hp, [cyc(n) for n in NP], frameon=False, loc='upper right', handlelength=1.8,
          borderaxespad=0.2)
ap.text(0.03, 0.95, '(b)', transform=ap.transAxes, va='top')
ap.set_xlim(-0.3, 0.3)
ap.set_xticks(XT[0])
ap.set_xticklabels(XT[1])
ap.set_ylim(0, 2000)
ap.set_xlabel('$x$ [mm]')
ap.set_ylabel('contact pressure [MPa]')
# (c) worn area against the cycles
al, au = load('area_level_set.csv'), load('area_mesh_motion.csv')
col = SHADES[1]
ac.plot(al['cycles']/1000, al['area_1e-3mm2'], color=col, lw=1.3)
ac.plot(au['cycles'][::2]/1000, au['area_1e-3mm2'][::2], 'x', color=col, ms=3, mew=0.7)
h = [ac.plot([], [], color=col, lw=1.3)[0], ac.plot([], [], 'x', color=col, ms=3, mew=0.7)[0]]
ac.legend(h, ['level set', 'mesh motion'], frameon=False, loc='upper left', bbox_to_anchor=(0.07, 1.0))
ac.text(0.03, 0.95, '(c)', transform=ac.transAxes, va='top')
ac.set_xlim(0, 310)
ac.set_ylim(0, 0.5)
ac.set_yticks([0, 0.1, 0.2, 0.3, 0.4, 0.5])
ac.set_yticklabels(['0', '0.1', '0.2', '0.3', '0.4', '0.5'])
ac.set_xlabel(r'cycles [$\times 10^3$]')
ac.set_ylabel(r'worn area [$10^{-3}$ mm$^2$]')
for e in ('pdf', 'png'):
    fig.savefig(os.path.join(HERE, 'tob.' + e), dpi=300, metadata=META(e))
