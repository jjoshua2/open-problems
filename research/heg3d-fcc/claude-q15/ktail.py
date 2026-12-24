# kinetic check with the node tail of |grad log psi|^2 summed from its power law, P(K>t) ~ t^(-3/2): mean(K; K<tc) + 3 tc P(K>tc)
import numpy as np,sys,glob
def an(Kl,Kg,lab,n):   # arrays (steps, chains) in uHa/e
    med=np.median(Kg)
    for q in (.99,.997,.999):
        off=np.quantile(Kg,.5); tc=np.quantile(Kg,q)-off; k=Kg-off; m=k<tc; g=np.where(m,k,0)+3*tc*(~m); d=(Kl-off-g).mean(0); t=k[~m]; hill=1/np.mean(np.log(t/tc)); print(f'{lab} cut q={q} tail index {hill:.2f} Klap-Kgrad corrected {d.mean():.2f} +- {d.std()/len(d)**.5:.2f}',end=' | ')
    d=(Kl-Kg).mean(0); print(f'raw {d.mean():.2f} +- {d.std()/len(d)**.5:.2f}',flush=True)
for f in sys.argv[1:]:
    if f.endswith('.npz'): z=np.load(f); n=z['x'].shape[1]//3; u=1e6/n; an(np.concatenate(z['s_tl'],1).T*u,np.concatenate(z['s_tg'],1).T*u,f.split('/')[-1][:14],n)
    else: q=[np.load(p) for p in sorted(glob.glob(f+'/b*.npz'))]; an(np.concatenate([z['Kl'] for z in q]),np.concatenate([z['Kg'] for z in q]),f.split('/')[-1],0)
