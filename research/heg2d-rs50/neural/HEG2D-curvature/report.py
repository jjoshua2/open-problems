# SPDX-License-Identifier: Apache-2.0
"""Replay archived probes and apply pilot-only fits to separate runs."""
import sys,json
from adapt import step,response,direction
from compare_four import C2,C3,C4,detail_models
from fit_terms import *

def diff(row,a,b):
    return contrast(stats(row,a),stats(row,b)).tolist()
def coeff(a):
    return {k:v.tolist() for k,v in a.items()}
def archive(folder):
    return {p.stem:unpack(np.load(p)['z']) for p in sorted(Path(folder).glob('*.npz'))}
def report():
    folds_out={}
    first,second,alt=map(archive,['series','detail','duration'])
    assert (len(first),len(second),len(alt))==(11,10,4)
    law=ref+direction
    pilots=[first['21_P_21_0_75'],first['37_P_37_0_40']]
    simple=fit(pilots,ref,[P,Q,C])
    flexible=fit(pilots,ref,[P,Q,A,C,*R])
    print('Joint P,Q,C',simple[[0,1,6]])
    for train,tests,spin in folds:
        rows=[first[k] for k in train]
        later=[second[k] for k in train]
        scale=step(rows)
        arms=models(rows,spin)
        variants=detail_models(later)
        x=dict(train=train,tests=tests,mix=scale,derivatives=[list(response(r)) for r in rows],
               coefficients=coeff(arms),detail_coefficients=coeff(variants),runs={})
        folds_out[train[0]]=x
        for k in tests:
            one,two=first[k],second[k]
            fixed=dict(noQ=P,noTriples=P+A,noPairs=P+T,rounded=law,joint=simple,
                       flexible=flexible,adaptive=ref+scale*direction)
            results={l:diff(one,a,ref) for l,a in {**fixed,**arms}.items()}
            results.update(pair_cost=diff(one,arms['pair'],arms['both']),
                           fit_curvature=diff(one,arms['curved'],arms['both']))
            if spin:
                results.update(spin_effect=diff(one,arms['spin'],arms['both']),
                               signed_pair_cost=diff(one,arms['spindiag'],arms['spin']))
            d={l:diff(two,a,ref) for l,a in variants.items()}
            d.update(rounded=diff(two,law,ref),adaptive=diff(two,ref+scale*direction,ref),
                     joint=diff(two,simple,ref),flexible=diff(two,flexible,ref),
                     four_effect=diff(two,variants['four'],variants['three']),
                     simple_four_effect=diff(two,variants['simple4'],variants['simple3']),
                     drop_C4=diff(two,law-6*C4,law),drop_C3=diff(two,law-6*C3,law),
                     drop_C2=diff(two,law-6*C2,law),C4_alone=diff(two,ref+3*C4,ref))
            comparisons=dict(first=results,detail=d,ref_overlap=[stats(z,ref)[3] for z in (one,two)])
            if k in alt:comparisons['alternate_duration']=diff(alt[k],law,ref)
            x['runs'][k]=comparisons
            print(k,'mix %.3f'%scale,*['%+.3f(%.3f)'%tuple(v[:2]) for v in
                [results['pair_cost'],d['four_effect'],d['rounded'],d['adaptive'],d['joint'],d['flexible']]])
        x['sensitivity']={}
        for penalty in [.003,.03]:
            a=models(rows,spin,penalty)
            b=detail_models(later,penalty)
            x['sensitivity'][str(penalty)]={k:dict(pair_cost=diff(first[k],a['pair'],a['both']),
                      four_effect=diff(second[k],b['four'],b['three'])) for k in tests}
    return dict(joint=simple.tolist(),flexible=flexible.tolist(),folds=folds_out)
def check(a,b):
    if isinstance(a,dict):
        assert a.keys()==b.keys()
        for k,v in a.items():check(v,b[k])
    elif isinstance(a,list) and isinstance(a[0],str):assert a==b
    else:np.testing.assert_allclose(a,b,atol=1.e-5,rtol=1.e-6)
if __name__=='__main__':
    d=report()
    path=Path('results.json')
    if '--write' in sys.argv:path.write_text(json.dumps(d,indent=2,allow_nan=False)+'\n')
    else:check(d,json.loads(path.read_text()))
