"""Chain dispersion, split checks and influence on the direct unfiltered energy."""
from direct_stats import REF,REF_SE,parts,ingredients
from analyze import save
import numpy as np

def diagnostics(ly):
    d=parts(ly)
    e,*_=ingredients(ly,d)
    split=np.concatenate(np.split(e,2,axis=0),axis=1)
    # Conventional split R-hat, not rank-normalized. A check, not proof of mixing.
    n=len(split)
    within=split.var(0,ddof=1).mean()
    rhat=np.sqrt((n-1)/n+split.mean(0).var(ddof=1)/within)
    omit=[]
    for j in range(e.shape[1]):
        v=np.delete(e.mean(0),j)
        omit.append((REF[ly]-v.mean())/np.hypot(REF_SE[ly],v.std(ddof=1)/np.sqrt(len(v))))
    print(ly,'split Rhat',rhat,'delete-one z range',min(omit),max(omit))
    print('chain mean range',min(e.mean(0)),max(e.mean(0)))
    for width in (1,4,16,32,64,len(e)):
        b=e.reshape(-1,width,e.shape[1]).mean(1)
        print('block',width,'SE',b.std(ddof=1)/np.sqrt(b.size))
    for j in range(e.shape[1]):
        early,late=np.split(e[:,j],2)
        yield dict(ly=ly,chain=j,mean=e[:,j].mean(),early=early.mean(),late=late.mean(),
                   accepted=d['accept'][128:,j].mean(),phase_changes=np.count_nonzero(np.diff(d['phase'][128:,j])),
                   min_e=e[:,j].min(),max_e=e[:,j].max(),z_without_chain=omit[j])
if __name__=='__main__':save('direct_chains.csv',[r for ly in (16,32) for r in diagnostics(ly)])
