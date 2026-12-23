import json, numpy as np, sys
def load(p):
    d={}
    for l in open(p):
        try: r=json.loads(l)
        except: continue
        d[(r['b'],r['c'])]=r
    return list(d.values())
def bstats(v, blk):
    ub=np.unique(blk); ms=np.array([v[blk==b].mean() for b in ub]); return v.mean(), ms.std(ddof=1)/np.sqrt(len(ms)), len(ub)
def rhat(v, R, b):
    # R chains x b blocks
    m=v.mean(1); W=v.var(1,ddof=1).mean(); B=b*m.var(ddof=1); return np.sqrt(((b-1)/b*W+B/b)/W)
bmin=int(sys.argv[1])
B=load('res/e58_basewalk.jsonl')
B=[r for r in B if r['b']>=bmin]
blk=np.array([r['b'] for r in B]); E0=np.array([r['E0'] for r in B])
m,e,nb=bstats(E0,blk); print('BASE walk bmin',bmin,'n',len(B),'blocks',nb,'E0 %.2f +- %.2f'%(m,e))
d=np.array([r['T0']-r['Tg0'] for r in B]); print('   kin Tlap-Tgrad %.1f +- %.1f'%bstats(d,blk)[:2])
for t in ['frozen','frozen_half','stack','stack_half','stack_nocrowd']:
    E1=np.array([r['E_'+t] for r in B]); F=np.array([r['F_'+t] for r in B])
    lw=2*(F-F.mean()); w=np.exp(lw-lw.max()); w/=w.sum(); mm=w@E1
    ub=np.unique(blk); est=[]
    for b in ub:
        k=blk!=b; ww=w[k]/w[k].sum(); est.append(ww@E1[k]-E0[k].mean())
    est=np.array(est); err=np.sqrt((len(ub)-1)/len(ub)*np.sum((est-est.mean())**2))
    dk=np.array([r['T0']+r['dT_'+t]-r['Tg_'+t] for r in B])
    print('  %-13s E %.2f gain %7.2f +- %5.2f ess %.2f  kin %.1f+-%.1f'%(t,mm,mm-E0.mean(),err,1/np.sum(w**2)/len(w),*bstats(dk,blk)[:2]))
for t in ['stack_half','frozen_half']:
    R=load(f'res/e58_{t}walk.jsonl'); R=[r for r in R if r['b']>=bmin]
    if len(R)<64: continue
    blk=np.array([r['b'] for r in R]); E1=np.array([r['E_'+t] for r in R])
    m,e,nb=bstats(E1,blk)
    # full chains
    chains=sorted(set(r['c'] for r in R)); blocks=sorted(set(blk))
    full=[b for b in blocks if sum(1 for r in R if r['b']==b)==32]
    M=np.array([[ [r['E_'+t] for r in R if r['b']==b and r['c']==c][0] for b in full] for c in chains]) if full else None
    dk=np.array([r['T0']+r['dT_'+t]-r['Tg_'+t] for r in R])
    print(f'{t} DIRECT walk n={len(R)} blocks={nb} fullblocks={len(full)} E {m:.2f} +- {e:.2f}  kin %.1f +- %.1f'%bstats(dk,blk)[:2], 'Rhat %.4f'%rhat(M,32,len(full)) if M is not None and len(full)>2 else '')
    E0=np.array([r['E0'] for r in R]); F=np.array([r['F_'+t] for r in R])
    lw=-2*(F-F.mean()); w=np.exp(lw-lw.max()); w/=w.sum()
    print(f'   reverse-reweighted base {w@E0:.2f} ess {1/np.sum(w**2)/len(w):.2f}')
