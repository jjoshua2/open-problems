import glob,numpy as np
w=[]
for f in sorted(glob.glob('runs/p_new_*.npz')):
    a=np.load(f); nm=f[11:-4]; o=np.load(f'runs/p_old_{nm}.npz'); n=int(nm.split('_')[1]); d=o['la']-a['jl']; r=(len(d),np.ptp(d),np.ptp(a['la']-a['jl']),abs(o['e']-a['e']).max()*1e6/n,np.array_equal(o['sg'],a['js']) and np.array_equal(a['sg'],a['js'])); w.append(r)
    if '_136_' in nm or '_181_' in nm or '_274_' in nm: print(nm,'rows %d range old-JAX %.1e strict-JAX %.1e dE %.1e uHa/e signs %s'%r)
print(len(w),'cells; worst range old %.1e strict %.1e dE %.1e; all signs'%tuple(max(x[i] for x in w) for i in (1,2,3)),all(x[4] for x in w))
