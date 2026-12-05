# ======================================================================
# LevelSetWear, figure 11 of the article (surface stresses, Mindlin)
#
# Written by Iñigo Llavori
#
# I. Llavori, Wear simulation on a fixed mesh with level sets
# and immersed frictional contact,
# submitted for publication. Mondragon Unibertsitatea.
# https://github.com/illavori/LevelSetWear       BSD 3-Clause
# ======================================================================
# Surface stresses over a fretting half cycle of a cylinder on a flat,
# (a) loading to Q* (Mindlin-Cattaneo) and (b) unloading to Q = 0
# (Mindlin-Deresiewicz), analytical solution against standard Abaqus
# contact and the level set model on the same mesh, with the error of each
# model against the analytical solution, node by node, below each case.
# Reads the CSV files of this folder.
#   python plot.py      -> surfaceMD.pdf / surfaceMD.png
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
        lines = [l for l in f if not l.startswith('#')]
    d = np.loadtxt(lines[1:], delimiter=',', ndmin=2)
    return {c: d[:, i] for i, c in enumerate(lines[0].strip().split(','))}


plt.rcParams.update({'font.family': 'serif', 'font.serif': ['Times New Roman'],
                     'mathtext.fontset': 'stix', 'font.size': 10,
                     'axes.labelsize': 10, 'axes.titlesize': 10,
                     'xtick.labelsize': 9, 'ytick.labelsize': 9, 'legend.fontsize': 8})
an = load('analytical.csv')
zb = load('zone_boundaries.csv')
c, cp = zb['c_over_a'][0], zb['cprime_over_a'][0]
cs, cu = load('contact_standard.csv'), load('contact_level_set.csv')
ss, su = load('sxx_standard.csv'), load('sxx_level_set.csv')
xs = an['x_over_a']

# three shades of teal, dark to light (grey is kept for measured data)
cols = {'sxx': '#004b4e', 'p': '#1a8a8c', 'q': '#6cc3c4'}
mk = dict(ms=3, mew=0.6)

# one column, loading above unloading, each with the error of the two
# models against the analytical solution below it, shared x axis
WC = 252/72.27
fig = plt.figure(figsize=(WC, 1.66*WC))
gs = fig.add_gridspec(5, 1, height_ratios=[3, 1.1, 0.28, 3, 1.1], hspace=0.12,
                      left=0.17, right=0.97, bottom=0.075, top=0.965)
axs = [fig.add_subplot(gs[0])]
for k in (1, 3, 4):
    axs.append(fig.add_subplot(gs[k], sharex=axs[0]))
for axx in axs[:3]:
    axx.tick_params(labelbottom=False)
cases = ((1, 'loading', '(a)'), (2, 'unloading', '(b)'))
# stick zone boundary c (loading) and counter-slip boundary c' (unloading)
marks = ([(-c, '$-c$'), (c, '$c$')],
         [(-cp, "$-c'$"), (-c, '$-c$'), (c, '$c$'), (cp, "$c'$")])
for k, ((case, st, title), mks) in enumerate(zip(cases, marks)):
    ax, ad = axs[2*k], axs[2*k + 1]
    # Cartesian axes
    for axx in (ax, ad):
        axx.axhline(0, color='0.25', lw=0.5, zorder=0)
        axx.axvline(0, color='0.25', lw=0.5, zorder=0)
        for xv, lab in mks:
            axx.axvline(xv, color='0.6', lw=0.5, ls=':', zorder=0)
    for xv, lab in mks:
        ax.text(xv, 1.01, lab, ha='center', va='bottom', fontsize=8, color='0.3',
                transform=ax.get_xaxis_transform())
    san, qan, pan = an['sxx_over_p0_' + st], an['q_over_p0_' + st], an['p_over_p0']
    ax.plot(xs, san, color=cols['sxx'], lw=1.0, label=r'$\sigma_{xx}$')
    ax.plot(xs, pan, color=cols['p'], lw=1.0, label=r'$|\sigma_{yy}|=p$')
    ax.plot(xs, qan, color=cols['q'], lw=1.0, label=r'$\sigma_{xy}=q$')
    # standard contact as crosses and level set as open circles, as the
    # mesh-motion and the level set models in the other figures
    ma, ms_ = cs['case'] == case, ss['case'] == case
    mu_, mus = cu['case'] == case, su['case'] == case
    for x, v, an_, col, sty in (
            (cs['x_over_a'][ma], cs['p_over_p0'][ma], pan, 'p', 'x'),
            (cs['x_over_a'][ma], cs['q_over_p0'][ma], qan, 'q', 'x'),
            (ss['x_over_a'][ms_], ss['sxx_over_p0'][ms_], san, 'sxx', 'x'),
            (cu['x_over_a'][mu_], cu['p_over_p0'][mu_], pan, 'p', 'o'),
            (cu['x_over_a'][mu_], cu['q_over_p0'][mu_], qan, 'q', 'o'),
            (su['x_over_a'][mus], su['sxx_over_p0'][mus], san, 'sxx', 'o')):
        st_ = (dict(color=cols[col]) if sty == 'x' else dict(mfc='none', mec=cols[col]))
        ax.plot(x, v, sty, **st_, **mk)
        # error against the analytical solution at the same x, node by node
        m = np.abs(x) <= 1.5
        ad.plot(x[m], 100*(v[m] - np.interp(x[m], xs, an_)), sty, **st_, **mk)
    # panel label inside the top right corner, load case in the caption
    ax.text(0.98, 0.95, title, transform=ax.transAxes, ha='right', va='top',
            fontsize=7.5, bbox=dict(facecolor='white', edgecolor='none', pad=0.6))
    ax.set_xlim(-1.5, 1.5)
    ax.set_ylim(-1.55, 1.08)   # free band at the bottom for the legend
    ax.set_yticks([-1, -0.5, 0, 0.5, 1])
    ax.set_ylabel(r'$\sigma_{ij}/p_0$')
    ad.set_ylim(-25, 25)
    ad.set_yticks([-20, 0, 20])
    ad.set_ylabel('error/$p_0$ [%]', fontsize=8)
axs[3].set_xticks([-1, -0.5, 0, 0.5, 1])
axs[3].set_xlabel('$x/a$')
# legends inside the panels, in the free band below the curves:
# the stress components in (a), the models in (b)
LEG = dict(loc='lower center', frameon=True, facecolor='white', edgecolor='none',
           framealpha=1, fancybox=False, ncol=3, handlelength=1.4,
           handletextpad=0.4, columnspacing=1.2, fontsize=7.5, borderaxespad=0.3)
h, l = axs[0].get_legend_handles_labels()
axs[0].legend(h, l, **LEG)
axs[2].legend([plt.Line2D([], [], color='k', lw=1.0),
               plt.Line2D([], [], ls='none', marker='x', color='k', **mk),
               plt.Line2D([], [], ls='none', marker='o', mfc='none', mec='k', **mk)],
              ['analytical', 'standard', 'level set'], **LEG)
fig.align_ylabels(axs)
for e in ('pdf', 'png'):
    fig.savefig(os.path.join(HERE, 'surfaceMD.' + e), dpi=300, metadata=META(e))
