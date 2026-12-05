# Abaqus Python (abaqus python odbDump.py job): writes job.json with, for
# every frame, the nodal U and RF and the element averages of S11 S22 S33
# S12 PEEQ (CPE4) or SDV1..SDV6 (ghost mesh of the UEL), full precision.
import json
import sys
from odbAccess import openOdb

job = sys.argv[1]
odb = openOdb(job + '.odb', readOnly=True)
frames = []
for stepName in odb.steps.keys():
    for fr in odb.steps[stepName].frames:
        if fr.frameId == 0:
            continue
        d = {'U': {}, 'RF': {}, 'E': {}}
        for v in fr.fieldOutputs['U'].values:
            d['U'][v.nodeLabel] = [float(v.data[0]), float(v.data[1])]
        for v in fr.fieldOutputs['RF'].values:
            d['RF'][v.nodeLabel] = [float(v.data[0]), float(v.data[1])]
        keys = ['SDV%d' % k for k in range(1, 7)]
        if 'SDV1' not in fr.fieldOutputs.keys():
            keys = ['S', 'PEEQ']
        acc = {}
        for k in keys:
            for v in fr.fieldOutputs[k].values:
                if k == 'S':
                    vals = [float(v.data[i]) for i in (0, 1, 2, 3)]
                else:
                    vals = [float(v.data)]
                a = acc.setdefault(v.elementLabel, {}).setdefault(k, [])
                a.append(vals)
        for e, kv in acc.items():
            row = []
            for k in keys:
                pts = kv[k]
                n = len(pts)
                row += [sum(p[i] for p in pts)/n for i in range(len(pts[0]))]
            d['E'][e] = row
        frames.append(d)
odb.close()
json.dump(frames, open(job + '.json', 'w'))
