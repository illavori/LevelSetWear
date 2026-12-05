# ======================================================================
# LevelSetWear, data of Fig. 16 from the material removal runs (example 07)
#
# Written by Inigo Llavori
#
# I. Llavori, Wear simulation on a fixed mesh with level sets
# and immersed frictional contact,
# submitted for publication. Mondragon Unibertsitatea.
# https://github.com/illavori/LevelSetWear       BSD 3-Clause
# ======================================================================
# Material removal after a plastic contact (Section 4.5). A Ti-6Al-4V block,
# 2 x 1 mm, elements of 10 um, is loaded by a Hertzian pressure with sliding
# friction and unloaded, which leaves a plastic zone and residual stresses.
# Fifteen layers of 10 um are then removed from the top, one row of
# elements each, and after each layer the block gets one axial load cycle
# without contact. Four models on the same mesh:
#   standard/         CPE4, rows removed with *MODEL CHANGE (reference)
#   standard_nlgeom/  the same with large displacements, the reference of the
#                     mesh-motion model, which needs them
#   level_set/        UEL, 4 x 4 fixed points, surface lowered by remove.txt
#   mesh_motion/      CPE4 + UMESHMOTION, the top nodes moved down, Abaqus
#                     smooths the mesh and advects the state, 100 increments
#                     per layer
# run.bat in each folder runs the job and odbContact.py (Abaqus Python),
# which writes <job>.json with the last frame of the steps UNLOAD and AX0k.
# This script takes the element averages after the axial cycle of every
# layer at the element centroids of each model and prints, layer by layer,
# the differences of Fig. 16. The difference of a model is computed at its
# own centroids, with its reference interpolated there linearly inside the
# triangles of the reference centroids whose sides are all shorter than
# 1.5 le, and taken from the nearest reference centroid elsewhere (with
# large displacements the top row of centroids is slightly wavy, and the
# triangles along it are long slivers). The centroid fields of the last
# layer go to figures/fig16_layer_removal/fields.csv.
#   python postRemoval.py [--data DIR] [--out DIR]
#     --data  folder with the four .json files (default: the four folders)
#     --out   folder of fields.csv (default: ../../figures/fig16_layer_removal)
import json
import os
import sys

import numpy as np
from scipy.interpolate import LinearNDInterpolator, NearestNDInterpolator
from scipy.spatial import Delaunay

HERE = os.path.dirname(os.path.abspath(__file__))
HD, LE, NSTAGE = 1.0, 0.01, 15           # depth of the block, element size [mm], layers
XW, DEPTH = 0.6, 0.25                    # window below the surface [mm]
PZ = 1e-4                                # plastic zone, equivalent plastic strain above PZ
JOBS = (('standard', 'cr10_ref_ax', 'reference'), ('level_set', 'cr10_ls4_ax', 'level_set'),
        ('standard_nlgeom', 'cr10_refnl_ax', 'reference_nlgeom'),
        ('mesh_motion', 'cr10_umesh100_ax', 'mesh_motion'))
CITE = ['# LevelSetWear, data of Fig. 16 of',
        '# I. Llavori, Wear simulation on a fixed mesh with level sets',
        '# and immersed frictional contact,',
        '# submitted for publication. Mondragon Unibertsitatea.',
        '# https://github.com/illavori/LevelSetWear       BSD 3-Clause']


def centroids(frames, k):
    """element averages after the axial cycle of layer k at the element
    centroids of the material left, in the window and a margin of 0.05 mm:
    x [mm], depth [mm], peeq [-], sxx [MPa]"""
    h = LE*k
    P = np.array([d for d in frames if d['step'] == 'AX0%d' % k][-1]['pts'])
    P = P[(HD - P[:, 3]) > h + 1e-6]
    _, inv = np.unique(P[:, 0], return_inverse=True)
    n = np.bincount(inv)
    avg = lambda c: np.bincount(inv, P[:, c])/n
    x, z = avg(2), HD - avg(3)
    w = (np.abs(x) <= XW + 0.05) & (z <= h + DEPTH + 0.05)
    return x[w], z[w], avg(7)[w], avg(4)[w]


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


def differences(R, M, RM, h):
    """largest |difference| in the window and its root mean square over the
    zone where the model or its reference RM has yielded, of the model M
    against RM, in % of the largest |value| of the reference R, for peeq and
    sxx"""
    w = (np.abs(M[0]) <= XW) & (M[1] <= h + DEPTH)
    wr = (np.abs(R[0]) <= XW) & (R[1] <= h + DEPTH)
    zp = w & ((M[2] > PZ) | (robust(RM[0], RM[1], RM[2], M[0], M[1]) > PZ))
    out = []
    for c in (2, 3):
        d = 100/np.abs(R[c][wr]).max()*(M[c] - robust(RM[0], RM[1], RM[c], M[0], M[1]))
        out += [np.abs(d[w]).max(), np.sqrt(np.mean(d[zp]**2))]
    return out


def main(argv):
    out = os.path.join(HERE, '..', '..', 'figures', 'fig16_layer_removal')
    data = argv[argv.index('--data') + 1] if '--data' in argv else None
    if '--out' in argv:
        out = argv[argv.index('--out') + 1]
    J = {}
    for sub, job, tag in JOBS:
        p = os.path.join(data, job + '.json') if data else os.path.join(HERE, sub, job + '.json')
        J[tag] = json.load(open(p))
    print('differences in % of the largest |reference|, max in the window, rms over the plastic zone')
    print('layer  h [mm] | peeq LS max   rms  | peeq MM max  rms | sxx LS max   rms  | sxx MM max  rms')
    for k in range(1, NSTAGE + 1):
        R, L, RN, U = (centroids(J[t], k) for _, _, t in JOBS)
        dl, du = differences(R, L, R, LE*k), differences(R, U, RN, LE*k)
        print('%3d    %5.2f  | %7.3f %7.4f | %6.2f %5.2f | %7.3f %7.4f | %6.2f %5.2f'
              % (k, LE*k, dl[0], dl[1], du[0], du[1], dl[2], dl[3], du[2], du[3]))
    os.makedirs(out, exist_ok=True)
    head = CITE + [
        '# Material removal after a plastic contact (Section 4.5), after the axial cycle',
        '# of layer %d of %d, h = %.2f mm removed. Element averages of each model at its'
        % (NSTAGE, NSTAGE, LE*NSTAGE),
        '# element centroids (current position), |x| <= %.2f mm, depth <= h + %.2f mm.'
        % (XW + 0.05, DEPTH + 0.05),
        '# model: 0 reference (CPE4, rows removed with *MODEL CHANGE), 1 level_set (UEL,',
        '# 4 x 4 points), 2 reference_nlgeom (the reference with NLGEOM), 3 mesh_motion',
        '# (UMESHMOTION, 100 increments per layer, compared with reference_nlgeom).',
        '# peeq = equivalent plastic strain [-], sxx_MPa = sigma_xx [MPa].']
    with open(os.path.join(out, 'fields.csv'), 'w', newline='\n') as f:
        f.write('\n'.join(head) + '\nmodel,x_mm,depth_mm,peeq,sxx_MPa\n')
        for i, (_, _, t) in enumerate(JOBS):
            for r in zip(*centroids(J[t], NSTAGE)):
                f.write('%d,' % i + ','.join('%.8g' % v for v in r) + '\n')
    print('written %s' % os.path.join(out, 'fields.csv'))


if __name__ == '__main__':
    main(sys.argv[1:])
