# -*- coding: utf-8 -*-
"""Varredura de α para os zeros de P6(τ0; α) em F (grade do vídeo D + Newton). Saída: varre_alfa_P6.json."""
import json, math, sys
import numpy as np
from videos13 import VideoD
v = VideoD()
res = []
for al in np.arange(0.0, 3.0001, 0.005):
    F = v.P6(v.E2, v.E4, v.E6, v.T, al)
    zs = v.zeros(F, al)
    dentro = [z for z in zs if v.em_F(z)]
    res.append({'alfa': round(float(al), 4), 'nF': len(dentro), 'zeros_F': [[z.real, z.imag] for z in dentro]})
trans = [(a['alfa'], b['alfa'], a['nF'], b['nF']) for a, b in zip(res[:-1], res[1:]) if a['nF'] != b['nF']]
print('transições de #zeros em F:', trans)
for a, b, na, nb in trans:
    r = next(x for x in res if x['alfa'] == b)
    print('  em α ≈ %.3f..%.3f: %d -> %d; zero(s) em F logo depois: %s' % (a, b, na, nb, [(round(x, 4), round(y, 4)) for x, y in r['zeros_F']]))
for al in (0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0):
    r = min(res, key=lambda x: abs(x['alfa'] - al))
    print('  α = %.1f: %d zero(s) em F %s' % (al, r['nF'], [(round(x, 4), round(y, 4)) for x, y in r['zeros_F']]))
json.dump(res, open('varre_alfa_P6.json', 'w'))
