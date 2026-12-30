"""Frozen two-state predictions. No leaderboard or reference inputs."""
import csv
import json
from pathlib import Path
import sys

import numpy as np

GRID = {
    'chain': ('Hubbard/chain_24_O_10_', [7.75,8.,8.25]),
    'P': ('Hubbard/rectangular-4x8_32_P_14_', [7.75,8.,8.25]),
    'PO': ('Hubbard/rectangular-4x8_32_PO_14_', [7.75,8.,8.25]),
    'square': ('J1J2/square_64_P_', [.4,.435,.45,.48,.5,.52,.55,.565,.6]),
}
for k in [1,2,3,4,6]:
    GRID[f'ring{k}'] = ('J1J2/chain_100_P_', [k/10])


def prepare(data):
    s, l, r = [np.array(data[name]) for name in ('S','L','R')]
    assert data['asym'] < 1.e-8 and data['replay'] < 1.e-9 and data['linear'] < 1.e-9
    assert np.max(abs(s.diagonal()-1)) < 1.e-8
    assert abs(s[0,1]) <= 1.+1.e-9
    scale = np.array([1., np.copysign(1., s[0,1])])/np.sqrt(s.diagonal())
    def norm(a):
        return np.outer(scale,scale)*((a+a.T)/2)
    return norm(s), norm(l), norm(r)


def predict(d, u):
    s, L, R = prepare(d)
    a,b = d['left'],d['right']
    x = (u-a)/(b-a)
    assert 0.<x<1.
    # Slope = double occupancy per site or next-nearest spin correlation per site.
    B = (R-L)/(b-a)
    dl,dr = B.diagonal()
    diff = R[1,1]-L[0,0]
    gl = diff-(b-a)*dr
    gr = (b-a)*dl-diff
    assert abs(gl-(L[1,1]-L[0,0])) < 1.e-12
    assert abs(gr-(R[0,0]-R[1,1])) < 1.e-12
    fallback = min(gl,gr)<=0
    w = x if fallback else (x*gr)/((1-x)*gl+x*gr)
    assert 0<=w<=1
    # The weight is now fixed. Off-diagonal Hamiltonian elements enter only here.
    def energy(y):
        v = np.array([1.-y,y])
        den = v @ s @ v
        assert .5-1.e-9 <= den <= 1.+1.e-9
        return (v @ ((1-x)*L+x*R) @ v)/den
    return dict(left=a, right=b, signed_overlap=d['S'][0][1], corr_left=dl, corr_right=dr,
                penalty_left=gl, penalty_right=gr, fraction=x, weight=w, fallback=int(fallback),
                nearest=energy(float(x>.5+1.e-12)), plain=energy(x), adaptive=energy(w),
                left_energy=energy(0.), right_energy=energy(1.))


def table(names):
    for name in names:
        d = json.loads(Path('raw',name+'.json').read_text())
        prefix,points = GRID[d['job']]
        for t in points:
            yield dict(instance=prefix+f'{t:g}', run=name, D=d['D'], coupling=t, **predict(d,t))


def write(path,rows):
    with open(path, 'w', newline='') as f:
        out = csv.DictWriter(f, fieldnames=rows[0],lineterminator='\n')
        out.writeheader()
        out.writerows(rows)


if __name__=='__main__':
    if len(sys.argv)>1:
        write(sys.argv[1],list(table(sys.argv[2:])))
    else:
        write('predictions.csv',list(table(GRID)))
