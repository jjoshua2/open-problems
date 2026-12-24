import numpy as np,glob,sys
R=np.concatenate([np.load(f) for f in glob.glob(f'/tmp/double-{sys.argv[1]}.*.npy')]); d=2*(R[:,3]-R[:,1]); w=np.exp(d-d.max()); w/=w.sum(); N=len(R); D=(w*R[:,2]).sum(); f=N*w*(R[:,2]-D); r=R[:,0].mean(); g=f-(R[:,0]-r)
print(N,'ESS %.0f'%(1/(w**2).sum()),'max weight %.3f'%w.max(),'doubled %.1f +- %.1f'%(D,f.std()/N**.5),'refit same samples %.1f +- %.1f'%(r,R[:,0].std()/N**.5),'doubled minus refit %.1f +- %.1f'%(D-r,g.std()/N**.5),'sd log ratio %.2f'%(d/2).std())
