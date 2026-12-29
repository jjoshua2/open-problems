"""modes.py CELL : are the chains with higher log|psi| a state of their own?  medians per chain in halves, and their energies"""
import sys,glob,numpy as np
c=sys.argv[1]
for k in '12':
    d=f'r/{c}/score{k}.json.blocks/'
    la=np.stack([np.load(f)['la'].ravel() for f in sorted(glob.glob(d+'smp_*.npz'))]);n=la.shape[1]
    ef=sorted(f for f in glob.glob(d+'*.npz') if 'smp' not in f and 'burn' not in f);e=np.concatenate([np.load(f)['e'].ravel() for f in ef])
    N=int(c.replace('p','b').split('b')[0]);e=(e.reshape(-1,n) if e.size%n==0 else None)/N*1e6
    m=np.median(la,0);T=len(la);h=[np.median(la[i*T//4:(i+1)*T//4],0) for i in range(4)];hi=m>np.median(m)+1
    print(f'run {k}: {T} samples of {n} chains; sd of log psi {la.std():.2f}; chains more than 1 above the middle: {hi.sum()}; their medians per quarter (against the middle)',np.round([q[hi]-np.median(q) for q in h],1).tolist())
    print('  correlation of the chain medians, first with second half: %.2f'%np.corrcoef(np.median(la[:T//2],0),np.median(la[T//2:],0))[0,1],' energy of those chains %.1f, of the rest %.1f, error per chain %.1f'%(e[:,hi].mean() if hi.any() else np.nan,e[:,~hi].mean(),e.mean(0).std()))
