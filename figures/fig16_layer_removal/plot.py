# ======================================================================
# LevelSetWear, figure 16 of the article (material removal with plastic
# history)
#
# Written by Iñigo Llavori
#
# I. Llavori, Wear simulation on a fixed mesh with level sets
# and immersed frictional contact,
# submitted for publication. Mondragon Unibertsitatea.
# https://github.com/illavori/LevelSetWear       BSD 3-Clause
# ======================================================================
# Material removal after a plastic contact (Section 4.5, example 07). After
# the axial cycle of the last of the 15 layers:
#   columns  equivalent plastic strain | stress sigma_xx
#   rows     reference (CPE4, rows removed with *MODEL CHANGE)
#            level set (4 x 4 points) minus the reference
#            mesh motion (100 increments per layer) minus the reference
#            with large displacements
# Differences in % of the largest absolute value of the reference in the
# window, root mean square over the zone where the model or its reference
# has yielded. The difference of a model is computed at its own element
# centroids, with its reference interpolated there linearly inside the
# triangles of the reference centroids whose sides are all shorter than
# 1.5 le and taken from the nearest centroid elsewhere, and only then drawn
# on a regular grid (as in postRemoval.py of example 07).
# Reads fields.csv of this folder.
#   python plot.py      -> contactRemovalAxial.pdf / contactRemovalAxial.png
import os

import numpy as np
from scipy.interpolate import LinearNDInterpolator, NearestNDInterpolator
from scipy.spatial import Delaunay
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

HERE = os.path.dirname(os.path.abspath(__file__))
META = lambda e: ({'Author': 'Iñigo Llavori', 'Creator': 'Iñigo Llavori'}
                  if e == 'pdf' else {'Author': 'Iñigo Llavori'})
H, LE, XW, DEPTH = 0.15, 0.01, 0.6, 0.25   # removed depth, element size, window [mm]
PZ = 1e-4                                 # plastic zone, equivalent plastic strain above PZ
DM = 10.0                                 # range of the differences [%], beyond it saturated


def load(name):
    """Columns of a CSV file of this folder, {header: array}."""
    with open(os.path.join(HERE, name), encoding='utf-8') as f:
        lines = [l for l in f if not l.startswith('#')]
    d = np.genfromtxt(lines[1:], delimiter=',')
    return {c: d[:, i] for i, c in enumerate(lines[0].strip().split(','))}


def robust(xs, zs, v, x, z):
    """v given at the points (xs, zs) at the points (x, z): linear inside the
    triangles whose sides are all shorter than 1.5 le, the nearest point
    elsewhere"""
    tri = Delaunay(np.c_[xs, zs])
    p = tri.points[tri.simplices]
    side = np.max([np.hypot(*(p[:, i] - p[:, (i + 1) % 3]).T) for i in range(3)], axis=0)
    q = np.c_[np.ravel(x), np.ravel(z)]
    s = tri.find_simplex(q)
    lin = LinearNDInterpolator(tri, v)(q)
    near = NearestNDInterpolator(np.c_[xs, zs], v)(q)
    return np.where((s < 0) | (side[np.maximum(s, 0)] > 1.5*LE), near, lin).reshape(np.shape(x))


d = load('fields.csv')
# x, depth, peeq, sxx of the models 0 reference, 1 level set, 2 reference
# with NLGEOM, 3 mesh motion
R, L, RN, U = ([d[k][d['model'] == i] for k in ('x_mm', 'depth_mm', 'peeq', 'sxx_MPa')]
               for i in range(4))
xg, zg = np.meshgrid(np.linspace(-XW, XW, 241), np.linspace(H + 0.5*LE, H + DEPTH, 101))
win = lambda M: (np.abs(M[0]) <= XW) & (M[1] <= H + DEPTH)
teal_div = LinearSegmentedColormap.from_list(
    'MUdiv', [(0.0, '#4d4d4d'), (0.25, '#bdbdbd'), (0.5, '#ffffff'),
              (0.67, '#7fd0d2'), (0.83, '#00a0a5'), (1.0, '#005a5d')])

plt.rcParams.update({'font.family': 'serif', 'font.serif': ['Times New Roman'],
                     'mathtext.fontset': 'stix', 'font.size': 9, 'axes.labelsize': 9,
                     'xtick.labelsize': 8, 'ytick.labelsize': 8})
W = 516/72.27
fig, ax = plt.subplots(3, 2, figsize=(W, 0.36*W), sharex=True, sharey=True,
                       gridspec_kw=dict(left=0.07, right=0.90, bottom=0.13, top=0.98,
                                        wspace=0.30, hspace=0.08))
cols = ((2, 100.0, r'$\bar\varepsilon^{\,\mathrm{p}}$ [%]', np.linspace(0, 0.8, 17),
         r'$\Delta\bar\varepsilon^{\,\mathrm{p}}/\bar\varepsilon^{\,\mathrm{p}}_{\max}$ [%]'),
        (3, 1.0, r'$\sigma_{xx}$ [MPa]', np.linspace(-150, 50, 21),
         r'$\Delta\sigma_{xx}/|\sigma_{xx}|_{\max}$ [%]'))
dlev = np.r_[np.linspace(-DM, -DM/20, 10), np.linspace(DM/20, DM, 10)]
for jc, (c, f, lab, lev, dlab) in enumerate(cols):
    nr = 100/np.abs(R[c][win(R)]).max()
    rows = [(f*robust(R[0], R[1], R[c], xg, zg), 'reference', None)]
    for M, RM, t in ((L, R, 'level set $-$ reference'), (U, RN, 'mesh motion $-$ reference')):
        # difference at the centroids of the model, then on the grid
        dm = nr*(M[c] - robust(RM[0], RM[1], RM[c], M[0], M[1]))
        w = win(M)
        zp = w & ((M[2] > PZ) | (robust(RM[0], RM[1], RM[2], M[0], M[1]) > PZ))
        i = np.argmax(np.where(w, np.abs(dm), -1))
        rows.append((robust(M[0], M[1], dm, xg, zg), t,
                     (abs(dm[i]), M[0][i], M[1][i], np.sqrt(np.mean(dm[zp]**2)))))
    for ir, (v, t, sm) in enumerate(rows):
        a = ax[ir, jc]
        if ir == 0:
            cf = a.contourf(xg, zg, np.clip(v, lev[0], lev[-1]), levels=lev, cmap='jet')
        else:
            cd = a.contourf(xg, zg, np.clip(v, -DM, DM), levels=dlev, cmap=teal_div, extend='both')
            vm, xm, zm, vr = sm
            print('%-26s %-34s max |diff| %.3g %%, rms %.3g %%' % (t, lab, vm, vr))
            # the largest difference is local and beyond the range of the
            # colours, so its value is written on the panel
            lab_ = 'max %s%%, rms %s%%' % (('%.2f' if vm < 1 else '%.0f') % vm,
                                          ('%.3f' if vr < 0.1 else '%.1f') % vr)
            box = dict(facecolor='white', edgecolor='none', pad=0.8)
            if ir == 2:
                # a line from the label to the position of the largest difference
                a.annotate(lab_, xy=(xm, zm), xytext=(-XW + 0.02, H + 0.45*DEPTH),
                           fontsize=7, ha='left', va='center', bbox=box,
                           arrowprops=dict(arrowstyle='-', color='k', lw=0.6,
                                           relpos=(1.0, 0.5), shrinkA=0, shrinkB=1))
            else:
                a.text(-XW + 0.02, H + 0.45*DEPTH, lab_, fontsize=7, ha='left',
                       va='center', bbox=box)
        a.text(-XW + 0.02, H + DEPTH - 0.01, '(%s) %s' % ('abcdef'[2*ir + jc], t), fontsize=7,
               va='bottom', bbox=dict(facecolor='white', edgecolor='none', pad=0.8))
        # the surface after the removal
        a.axhline(H, color=(126/255, 7/255, 42/255), lw=1.2)
        a.set_aspect('equal')
        if jc == 0:
            a.set_ylabel('depth [mm]')
        if ir == 2:
            a.set_xlabel('$x$ [mm]')
    ax[0, jc].set_ylim(H + DEPTH, H - 0.005)
    p0, p1, p2 = (ax[i, jc].get_position() for i in range(3))
    c1 = fig.add_axes([p0.x1 + 0.008, p0.y0, 0.010, p0.height])
    fig.colorbar(cf, cax=c1, ticks=lev[::4 if jc == 0 else 5]).set_label(lab)
    c2 = fig.add_axes([p0.x1 + 0.008, p2.y0, 0.010, p1.y1 - p2.y0])
    fig.colorbar(cd, cax=c2, ticks=[-DM, -DM/2, 0, DM/2, DM]).set_label(dlab)
for e in ('pdf', 'png'):
    fig.savefig(os.path.join(HERE, 'contactRemovalAxial.' + e), dpi=300, metadata=META(e))
