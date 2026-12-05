# Abaqus Python (abaqus python odbContact.py job [steps]): writes job.json with,
# for the last frame of every step, the values at every integration point
# of the output window (WIN, or GWIN for the ghost mesh of the UEL):
#   [element, point, x, y, sxx, syy, sxy, peeq]
# with x, y the current coordinates. UEL ghost mesh: SDV1, SDV2, SDV4 are
# the element averages of sxx, syy, sxy and SDV6 of the equivalent plastic
# strain. CPE4: S11, S22, S12 and PEEQ. Full precision.
import json
import sys
from odbAccess import openOdb

job = sys.argv[1]
# optional: only the steps whose name starts with one of these (comma list)
keep = sys.argv[2].split(',') if len(sys.argv) > 2 else None
odb = openOdb(job + '.odb', readOnly=True)
frames = []
for stepName in odb.steps.keys():
    if keep and not any(stepName.startswith(k) for k in keep):
        continue
    fr = odb.steps[stepName].frames[-1]
    fo = fr.fieldOutputs
    ghost = 'SDV1' in fo.keys()
    C = fo['COORD'].values
    if ghost:
        cols = [fo[k].values for k in ('SDV1', 'SDV2', 'SDV4', 'SDV6')]
        get = [lambda v: float(v.data)]*4
    else:
        S = fo['S'].values
        cols = [S, S, S, fo['PEEQ'].values]
        get = [lambda v: float(v.data[0]), lambda v: float(v.data[1]),
               lambda v: float(v.data[3]), lambda v: float(v.data)]
    d = {'step': stepName, 'inc': fr.incrementNumber, 'pts': []}
    for k, c in enumerate(C):
        vals = [g(col[k]) for g, col in zip(get, cols)]
        d['pts'].append([c.elementLabel, c.integrationPoint,
                         float(c.data[0]), float(c.data[1])] + vals)
    frames.append(d)
odb.close()
json.dump(frames, open(job + '.json', 'w'))
