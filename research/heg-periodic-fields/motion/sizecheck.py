"""Compact same-density comparison. Run after the eight complete R0/R1 star pools."""
import argparse
import json
from pathlib import Path
from math import hypot, log, isclose

ROOT = Path('motion/data')
TRIPLE = 'starMinusTilted.triplet'
POWER = 'star.power'


def read(name):
    return json.loads((ROOT/(name+'.json')).read_text())


def panel(n, r):
    tag = f'{n}r{r}R0R1'
    g, s = read('gap'+tag), read('starpool'+tag)
    assert (s['n'],s['rs'],s['stages']) == (n,r,['R0','R1'])
    assert s['draws'] == g['resources']['draws'] == 8*12*8192
    assert set(g['jobs']) == set(s['jobs'])
    assert not s['missingChainIDs']
    def arm(x):
        return {k: dict(value=x['estimate'][k], maxBlockSE=x['maxBlockSE'][k])
                for k in (POWER,TRIPLE)}
    def one(z,b):
        return dict(G=arm(b['G']), C=arm(b['boundedC']),
                    free={k:b['free'][k] for k in (POWER,TRIPLE)},
                    ordinary=z['E']['gap']['value'], bounded=z['bounded']['gap']['value'],
                    block=z['bounded']['gap']['maxBlockSE'])
    a = one(g['all'],s['equal'])
    for t in ('10','11'):
        a[t]=one(g['twists'][t],s['twists'][t])
    for p in 'GC':
        for k in (POWER,TRIPLE):
            val,se=a[p][k]['value']
            b,c=[a[t][p][k]['value'] for t in ('10','11')]
            assert isclose(val,.5*(b[0]+c[0]),abs_tol=1.e-12)
            assert isclose(se,.5*hypot(b[1],c[1]),abs_tol=1.e-12)
    a.update(warnings=s['warnings'],energyFlags=g['flags'],draws=s['draws'],
             starSeconds=s['seconds'],starPeakKiB=s['peakKiB'])
    return a


def compare(a,b):
    x,s=a['value']
    y,t=b['value']
    assert x>0 and y>0
    return dict(ratio=[y/x, hypot(t/x,y*s/x**2)],
                exponent=[log(x/y,2),hypot(t/y,s/x)/log(2)],
                constantResidual=[y-x,hypot(s,t)],
                quarterResidual=[y-x/4,hypot(s/4,t)])


def analyze():
    out={}
    for r in (30,31,32,33):
        a,b=[panel(n,r) for n in (64,128)]
        scaling={p:{k:compare(a[p][k],b[p][k]) for k in (POWER,TRIPLE)} for p in 'GC'}
        out[r]={'64':a,'128':b,'scaling':scaling}
        print(r,*(f"{u[p][TRIPLE]['value'][0]:.7f}" for p in 'GC' for u in (a,b)),
              *(p+': %.4f ± %.4f'%tuple(scaling[p][TRIPLE]['exponent']) for p in 'GC'))
    return dict(definition='p = log2(A64/A128), independent chain SE, paired star minus tilt within each cell. Bounded crystal.',
                caveat='Descriptive two-size exponent. No thermodynamic inference.',cells=out)


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=ROOT/'sizecheck.json')
    args=p.parse_args()
    d=analyze()
    with args.out.open('x') as f:
        json.dump(d,f,allow_nan=False,indent=1)
        f.write('\n')
