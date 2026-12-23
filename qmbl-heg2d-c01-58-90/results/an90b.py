import json,glob,numpy as np,sys
d={}
for p in glob.glob('res/e90/e90.w*.jsonl'):
    for l in open(p):
        r=json.loads(l); d[(r['b'],r['c'])]=r
R=list(d.values())
tags=['frozen','frozen_half','stack','stack_half','stack_nocrowd']
def sel(name):
    if name=='all': return R
    if name.startswith('b'): b=int(name[1:]); return [r for r in R if r['b']>=b]
    if name.startswith('lp'): t=float(name[2:]); return [r for r in R if r['lp0']>t]
def rew(S,t):
    E0=np.array([r['E0'] for r in S]); E1=np.array([r['E_'+t] for r in S]); F=np.array([r['F_'+t] for r in S])
    lw=2*(F-F.mean()); w=np.exp(lw-lw.max()); w/=w.sum()
    return E0,E1,w
def jk_blocks(S, fn):
    blk=np.array([r['b'] for r in S]); ub=np.unique(blk); est=[]
    for b in ub:
        k=blk!=b; est.append(fn([s for s,kk in zip(S,k) if kk]))
    est=np.array(est); return np.sqrt((len(ub)-1)/len(ub)*np.sum((est-est.mean())**2))
def gain(S,t):
    E0,E1,w=rew(S,t); return w@E1-E0.mean()
def diff(S,a,b):
    # reweighted energy of a minus reweighted energy of b, same samples
    _,Ea,wa=rew(S,a); _,Eb,wb=rew(S,b); return wa@Ea-wb@Eb
for name in ['all','b9','b18','lp-20','lp-10']:
    S=sel(name); E0=np.array([r['E0'] for r in S]); blk=np.array([r['b'] for r in S])
    ub=np.unique(blk); ms=[E0[blk==b].mean() for b in ub]
    print('== set',name,'n',len(S),'blocks',len(ub),'chains',len(set(r['c'] for r in S)),'base %.2f +- %.2f (block SE)'%(E0.mean(), np.std(ms,ddof=1)/np.sqrt(len(ms))))
    for t in tags:
        _,E1,w=rew(S,t)
        print('  %-13s reweighted %.2f gain %8.2f +- %6.2f ess %.2f'%(t, w@E1, gain(S,t), jk_blocks(S, lambda s: gain(s,t)), 1/np.sum(w**2)/len(w)))
    for a,b in [('stack','frozen_half'),('stack_half','frozen_half'),('stack_nocrowd','stack'),('frozen','frozen_half'),('stack','stack_half')]:
        print('     %s - %s: %8.2f +- %6.2f'%(a,b,diff(S,a,b), jk_blocks(S, lambda s: diff(s,a,b))))
