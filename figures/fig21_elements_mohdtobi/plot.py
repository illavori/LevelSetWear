# ======================================================================
# LevelSetWear, figure 21 of the article (plastic strain element by
# element, Mohd Tobi et al. 2009)
#
# Written by Iñigo Llavori
#
# I. Llavori, Wear simulation on a fixed mesh with level sets
# and immersed frictional contact,
# submitted for publication. Mondragon Unibertsitatea.
# https://github.com/illavori/LevelSetWear       BSD 3-Clause
# ======================================================================
# Equivalent plastic strain of the flat after 300 000 cycles of the partial
# slip fretting test of Mohd Tobi et al. (2009), element by element.
#   (a) level set model on its fixed mesh, with the worn surface (black)
#   (b) mesh-motion model on its moved mesh, in material coordinates, that
#       is without the elastic displacement
#   (c) mesh-motion model minus level set model in the same element, in %
#       of the largest value of the level set model
# The vertical scale is enlarged. Reads the CSV files of this folder.
#   python plot.py      -> tobElements.pdf / tobElements.png
import os

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap

HERE = os.path.dirname(os.path.abspath(__file__))
META = lambda e: ({'Author': 'Iñigo Llavori', 'Creator': 'Iñigo Llavori'}
                  if e == 'pdf' else {'Author': 'Iñigo Llavori'})
DM = 20.0                        # range of the differences [%], beyond it saturated


def load(name):
    """Columns of a CSV file of this folder, {header: array}."""
    with open(os.path.join(HERE, name), encoding='utf-8') as f:
        lines = [l for l in f if not l.startswith('#')]
    d = np.loadtxt(lines[1:], delimiter=',', ndmin=2)
    return {c: d[:, i] for i, c in enumerate(lines[0].strip().split(','))}


el, surf = load('elements.csv'), load('surface_level_set.csv')
poly = lambda m: np.stack([np.c_[el['%s_x%d' % (m, k)], el['%s_y%d' % (m, k)]]
                           for k in range(1, 5)], axis=1)
PL, PU = poly('ls'), poly('mm')
d = 100*(el['mm_peeq'] - el['ls_peeq'])/np.abs(el['ls_peeq']).max()
xc = PL[:, :, 0].mean(1)
print('mesh motion - level set: max %.0f %%, rms over |x| < 0.1 mm %.1f %%'
      % (np.abs(d).max(), np.sqrt(np.mean(d[np.abs(xc) < 0.1]**2))))
teal_div = LinearSegmentedColormap.from_list(
    'MUdiv', [(0.0, '#4d4d4d'), (0.25, '#bdbdbd'), (0.5, '#ffffff'),
              (0.67, '#7fd0d2'), (0.83, '#00a0a5'), (1.0, '#005a5d')])

plt.rcParams.update({'font.family': 'serif', 'font.serif': ['Times New Roman'],
                     'mathtext.fontset': 'stix', 'font.size': 9})
W1 = 252/72.27                   # one column of the article [in]
fig, ax = plt.subplots(3, 1, figsize=(W1, 3.3), sharex=True, sharey=True,
                       gridspec_kw=dict(left=0.19, right=0.80, bottom=0.115,
                                        top=0.975, hspace=0.20))
for i, (v, P, t) in enumerate(((el['ls_peeq'], PL, 'level set'),
                               (el['mm_peeq'], PU, 'mesh motion'),
                               (d, PL, 'mesh motion $-$ level set'))):
    a = ax[i]
    if i < 2:
        pc = PolyCollection(P, array=v, cmap='jet', edgecolors='0.35', linewidths=0.15)
        pc.set_clim(0, 1.6)
        a.add_collection(pc)
    else:
        pd = PolyCollection(P, array=np.clip(v, -DM, DM), cmap=teal_div,
                            edgecolors='0.6', linewidths=0.15)
        pd.set_clim(-DM, DM)
        a.add_collection(pd)
    if i != 1:
        a.plot(surf['x_mm'], surf['y_mm'], color='k', lw=1.2)
    a.text(-0.297, -0.0385, '(%s) %s' % ('abc'[i], t), fontsize=7.5,
           bbox=dict(facecolor='white', edgecolor='none', pad=0.8))
    a.set_ylabel('$y$ [mm]')
ax[2].set_xlabel('$x$ [mm]')
p0, p1, p2 = (a.get_position() for a in ax)
fig.colorbar(pc, cax=fig.add_axes([p0.x1 + 0.025, p1.y0, 0.032, p0.y1 - p1.y0])
             ).set_label(r'$\bar\varepsilon^{\,\mathrm{p}}$ [-]')
fig.colorbar(pd, cax=fig.add_axes([p0.x1 + 0.025, p2.y0, 0.032, p2.height]),
             extend='both', ticks=[-DM, 0, DM]).set_label('difference [%]')
ax[0].set_xlim(-0.3, 0.3)
ax[0].set_ylim(-0.04, 0.002)
for e in ('pdf', 'png'):
    fig.savefig(os.path.join(HERE, 'tobElements.' + e), dpi=300, metadata=META(e))
