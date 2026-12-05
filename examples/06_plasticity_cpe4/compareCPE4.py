# ======================================================================
# LevelSetWear, comparison of the plasticity of U1 with CPE4 (example 06)
#
# Written by Inigo Llavori
#
# I. Llavori, Wear simulation on a fixed mesh with level sets
# and immersed frictional contact,
# submitted for publication. Mondragon Unibertsitatea.
# https://github.com/illavori/LevelSetWear       BSD 3-Clause
# ======================================================================
# Von Mises plasticity with linear kinematic hardening at the fixed points
# of U1 against the CPE4 element of Abaqus with the same material
# (*PLASTIC, HARDENING=KINEMATIC), Section 3.5 of the article.
#   point    one element under a homogeneous, non-proportional cyclic strain
#            path. U1 with 4 x 4 fixed points. Stresses and equivalent
#            plastic strain at every increment.
#   aligned  block 2 x 1 mm, 20 x 10 elements, cyclic bending through the
#            right edge. U1 with 2 x 2 fixed points and the surface on the
#            top row of nodes (top row empty) against CPE4 without that row,
#            so both have the same points. Nodal displacements, reactions of
#            the right edge and element plastic strain at every increment.
# Run point\run.bat and aligned\run.bat first, then, from this folder,
#   python compareCPE4.py [abaqus command, default abq2020]
# It extracts every frame of the four odb files with odbDump.py (Abaqus
# Python, <job>.json next to the odb) and prints the largest differences,
# to compare with reference/compareCPE4.txt.
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ABQ = sys.argv[1] if len(sys.argv) > 1 else 'abq2020'
SY = 840.0                         # yield stress of the inputs [MPa]
NX, NY = 20, 10                    # elements of the aligned block


def frames(case, job):
    """Frames of the odb (U, RF, element averages) via odbDump.py."""
    w = os.path.join(HERE, case)
    subprocess.run('%s python ..\\odbDump.py %s' % (ABQ, job), cwd=w, shell=True,
                   capture_output=True)
    fr = json.load(open(os.path.join(w, job + '.json')))
    for d in fr:
        for k in ('U', 'RF', 'E'):
            d[k] = {int(n): v for n, v in d[k].items()}
    return fr


def iterations(case, job):
    """Newton iterations of the job, from its .sta file."""
    s = open(os.path.join(HERE, case, job + '.sta')).read()
    return sum(int(m.group(1)) for m in re.finditer(r'^\s*\d+\s+\d+\s+\d+\s+\d+\s+(\d+)\s', s, re.M))


def point():
    # element 1 of the CPE4 model, ghost element 2 of the U1 model
    U = [d['E'][2] for d in frames('point', 'point_uel')]
    C = [d['E'][1] for d in frames('point', 'point_cpe4')]
    assert len(U) == len(C), (len(U), len(C))
    es = max(abs(u[i] - c[i]) for u, c in zip(U, C) for i in range(4))/SY
    ep = max(abs(u[5] - c[4]) for u, c in zip(U, C))/max(c[4] for c in C)
    print('point:   %d increments, equivalent plastic strain at the end %.4g, '
          'Newton iterations U1 %d, CPE4 %d' % (len(C), C[-1][4], iterations('point', 'point_uel'),
                                                iterations('point', 'point_cpe4')))
    return [('point    stresses  / SY', es), ('point    PEEQ      / max', ep)]


def aligned():
    BU, BC = frames('aligned', 'aligned_uel'), frames('aligned', 'aligned_cpe4')
    assert len(BU) == len(BC), (len(BU), len(BC))
    nodes = list(BC[0]['U'])                        # the CPE4 model has no empty row
    right = [j*(NX + 1) + NX + 1 for j in range(NY)]
    nel, off = NX*(NY - 1), NX*NY                   # CPE4 elements, ghost label offset
    eu = er = ep = umax = rmax = pmax = 0.0
    for bu, bc in zip(BU, BC):
        for n in nodes:
            for k in (0, 1):
                eu = max(eu, abs(bu['U'][n][k] - bc['U'][n][k]))
                umax = max(umax, abs(bc['U'][n][k]))
        for n in right:
            er = max(er, abs(bu['RF'][n][0] - bc['RF'][n][0]))
            rmax = max(rmax, abs(bc['RF'][n][0]))
        for e in range(1, nel + 1):
            ep = max(ep, abs(bu['E'][e + off][5] - bc['E'][e][4]))
            pmax = max(pmax, bc['E'][e][4])
    print('aligned: %d increments, largest equivalent plastic strain %.4g, '
          'Newton iterations U1 %d, CPE4 %d' % (len(BC), pmax, iterations('aligned', 'aligned_uel'),
                                                iterations('aligned', 'aligned_cpe4')))
    return [('aligned  displacements / max', eu/umax), ('aligned  reactions     / max', er/rmax),
            ('aligned  PEEQ          / max', ep/pmax)]


if __name__ == '__main__':
    rows = point() + aligned()
    print('\nlargest difference U1 - CPE4 over all increments')
    for name, err in rows:
        print('  %-30s %9.2e' % (name, err))
