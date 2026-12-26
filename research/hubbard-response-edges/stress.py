"""Retrospective uncertainty checks. Resample whole chains, never independent draws."""
import numpy as np
from itertools import combinations
from joint import kernel,STATES,local,data
from analyze import save

def stress(ly,seed):
    x,y,r,m=data(ly,seed)
    k={tag:kernel(x,y,r,m,ly,v) for tag,v in dict(STATES,three={0:1,1:2**.5,2:1}).items()}
    n=x.shape[1]
    assert n==20
    rng=np.random.default_rng(seed+22000)
    # One set of bootstrap replicates per dataset, shared by every contrast.
    counts=rng.multinomial(n,np.full(n,1/n),size=20000)
    pairs=np.array(list(combinations(range(n),2)))
    keep=np.ones((len(pairs),n),int)
    keep[np.arange(len(pairs))[:,None],pairs]=0
    weights=np.concatenate([np.ones((1,n)),keep,counts])
    def energy(tag,a,absolute=False):
        mat=local(k[tag],ly,a).sum(0)
        e,w,ab,edge=(weights@mat).T
        if absolute:e=e+ab-edge
        return e/w
    rows=[]
    def record(label,g):
        estimate=g[0];q=g[1:191];t=g[191:]
        lo,hi=np.quantile(t,[.025,.975])
        rows.append(dict(ly=ly,seed=seed,comparison=label,gain=estimate,drop_two_min=q.min(),
                         drop_two_max=q.max(),bootstrap_p025=lo,bootstrap_p975=hi))
        print(ly,seed,label,*(round(v*1.e6,1) for v in [estimate,q.min(),q.max(),lo,hi]))
    base=energy('eight' if ly==16 else 'one',0.)
    if ly==32:
        record('two',base-energy('two',0.))
        record('three',base-energy('three',0.))
        record('three_over_two',energy('two',0.)-energy('three',0.))
    for term in ['eight','even' if ly==16 else 'two']:
        small=energy(term,.06)
        record(term+'_06',base-small)
        record(term+'_06_abs',base-energy(term,.06,True))
        record(term+'_12_over_06',small-energy(term,.12))
    return rows

if __name__=='__main__':
    save('stress.csv',[r for l,s in [(16,933),(16,1619),(32,933),(32,1613)] for r in stress(l,s)])
