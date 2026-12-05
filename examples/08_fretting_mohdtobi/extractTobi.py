# ======================================================================
# LevelSetWear, data of Fig. 20 from the Mohd Tobi runs (example 08)
#
# Written by Inigo Llavori
#
# I. Llavori, Wear simulation on a fixed mesh with level sets
# and immersed frictional contact,
# submitted for publication. Mondragon Unibertsitatea.
# https://github.com/illavori/LevelSetWear       BSD 3-Clause
# ======================================================================
# Partial slip fretting test of Mohd Tobi et al. (2009), Ti-6Al-4V, 1000 N,
# 300 000 cycles in 100 wear blocks of 3000 cycles, elastic and
# elastic-plastic material (von Mises, linear kinematic hardening).
# Worn surface of the flat after 60 000 and 300 000 cycles, wear alone
# (without the elastic and plastic displacement of the surface):
#   level set     elastic/ and plastic/, wearProfile.txt of the job (the
#                 level set surface at the end of every step) against the
#                 unworn surface of step 1
#   mesh motion   mesh_motion/elastic/ and mesh_motion/plastic/, the Archard
#                 depth of every surface node summed over the ContactOut files
#                 of the wear blocks, at the mean position of the node
# and the largest wear depth of each.
#   python extractTobi.py [reference] [--figures]
#     reference   read the shipped results (reference/ folders) instead of
#                 the runs
#     --figures   overwrite surface_level_set.csv and surface_mesh_motion.csv
#                 (panel a, elastic-plastic) in
#                 ../../figures/fig20_fretting_mohdtobi, then python plot.py
#                 there redraws the figure. Without it the CSV files are
#                 written to this folder with the prefix fig20_. The data of
#                 panels (b) and (c), pressure and worn area, are shipped in
#                 that folder.
import glob
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, '..', '..', 'figures', 'fig20_fretting_mohdtobi')
CYCLES = (60000, 300000)
DN, STEP0 = 3000, 3              # cycles per wear block, step of the first block
CASES = (('elastic', 'TOBLS_E', 'TOB_E'), ('plastic', 'TOBLS_P', 'TOB_P'))
CITE = ['# LevelSetWear, data of Fig. 20 of',
        '# I. Llavori, Wear simulation on a fixed mesh with level sets',
        '# and immersed frictional contact,',
        '# submitted for publication. Mondragon Unibertsitatea.',
        '# https://github.com/illavori/LevelSetWear       BSD 3-Clause']
TEST = ['# partial slip fretting test of Mohd Tobi et al. (2009), Ti-6Al-4V, 1000 N, worn surface of the flat',
        '# (wear alone, without the elastic and plastic displacement, negative down)',
        '# material: elastic, plastic (von Mises, linear kinematic hardening)']


# ---------------------------------------------------------------- level set
def flatProfiles(path):
    """{step: (x, y) of body 1, the flat} of wearProfile.txt, in mm"""
    out, cur, body = {}, None, None
    for l in open(path):
        v = l.split()
        if not v:
            continue
        if v[0] == 'STEP':
            cur, body = int(v[1]), None
            out[cur] = []
        elif v[0] == 'BODY':
            body = int(v[1])
        elif body == 1:
            out[cur].append([float(v[0]), float(v[1])])
    return {k: np.array(p) for k, p in out.items()}


def lsWear(folder, n):
    """x [mm] and worn surface [um] of the flat after n cycles"""
    P = flatProfiles(os.path.join(folder, 'wearProfile.txt'))
    xy, ref = P[STEP0 + n//DN], P[1]
    return xy[:, 0], -1000*np.abs(np.interp(xy[:, 0], ref[:, 0], ref[:, 1]) - xy[:, 1])


# ---------------------------------------------------------------- mesh motion
def jobWear(folder, pos):
    """Archard depth of every node of the flat in one wear block, and the
    sum of its positions (ContactOut_slave.txt of UMESHMOTION)"""
    f = os.path.join(folder, 'ContactOut_slave.txt')
    w, last = {}, {}
    if not os.path.exists(f):
        return w
    off = int(open(os.path.join(folder, 'cylinderNodes.txt')).read().split()[0])
    for l in open(f):
        v = l.split()
        if len(v) < 9:
            continue
        k = int(v[0]) - off
        if last.get(k) == l:             # repeated lines of an abandoned increment
            continue
        last[k] = l
        w[k] = w.get(k, 0.0) + float(v[6])
        q = pos.setdefault(k, [0.0, 0])
        q[0] += float(v[7])
        q[1] += 1
    return w


def umWear(folder, case, n):
    """x [mm] and worn surface [um] of the flat after n cycles, from the runs
    of main.py (Simulation/ and Results/ folders)"""
    sim = os.path.join(folder, 'Simulation', case)
    ini = np.loadtxt(os.path.join(folder, 'Results', case, 'initialFlatSurface.txt'), delimiter=',')
    ini = ini[np.argsort(ini[:, 1])]
    tot, pos = {}, {}
    for d in glob.glob(os.path.join(sim, 'frettingCycle_*')):
        j = int(re.search(r'_(\d+)$', d).group(1))
        if 0 < j <= n:
            for k, v in jobWear(d, pos).items():
                tot[k] = tot.get(k, 0.0) + v
    nodes = sorted(pos, key=lambda k: pos[k][0]/pos[k][1])
    x = np.array([pos[k][0]/pos[k][1] for k in nodes])
    y = np.interp(x, ini[:, 1], ini[:, 2]) - np.array([tot.get(k, 0.0) for k in nodes])
    return x, 1000*y


def umReference(folder, case, n):
    u = np.loadtxt(os.path.join(folder, 'reference', '%s_wearOnly_flat_%d.txt' % (case, n)))
    u = u[np.argsort(u[:, 0])]
    return u[:, 0], 1000*u[:, 1]


def write(path, head, rows):
    """panel (a) of Fig. 20, elastic-plastic material only (the elastic runs
    are printed but are not in the figure of the article)"""
    with open(path, 'w', newline='\n') as f:
        f.write('\n'.join(CITE + TEST + head) + '\ncycles,x_mm,y_um\n')
        for mat, n, x, y in rows:
            if mat == 'plastic':
                f.write('%d,%.9g,%.9g\n' % (n, x, y))
    print('written %s' % path)


def main(argv):
    ref = 'reference' in argv
    out = FIG if '--figures' in argv else HERE
    LS, UM = [], []
    for mat, ls, um in CASES:
        lsf = os.path.join(HERE, mat, 'reference' if ref else '')
        umf = os.path.join(HERE, 'mesh_motion', mat)
        for n in CYCLES:
            x, y = lsWear(lsf, n)
            LS += [(mat, n, a, b) for a, b in zip(x, y)]
            xu, yu = umReference(umf, um, n) if ref else umWear(umf, um, n)
            UM += [(mat, n, a, b) for a, b in zip(xu, yu)]
            print('%-8s %6d cycles  largest wear of the flat: level set %.2f um, mesh motion %.2f um'
                  % (mat, n, -y.min(), -yu.min()))
    pre = '' if out == FIG else 'fig20_'
    write(os.path.join(out, pre + 'surface_level_set.csv'),
          ['# level set model (UEL v6, dual mortar contact)'], LS)
    write(os.path.join(out, pre + 'surface_mesh_motion.csv'),
          ['# mesh-motion model (UMESHMOTION) on the same mesh'], UM)


if __name__ == '__main__':
    main(sys.argv[1:])
