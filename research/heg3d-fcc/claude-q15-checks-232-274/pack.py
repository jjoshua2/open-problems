# python pack.py PARAMFILE NU:ND RS OUTDIR : entry folder with state, weights, instance and reference configurations
import sys,json,os,shutil,hashlib,numpy as np,jax; jax.config.update('jax_enable_x64',True); sys.path.insert(0,'pkg')
import export,state
f,n,rs,out=sys.argv[1],tuple(int(v) for v in sys.argv[2].split(':')),float(sys.argv[3]),sys.argv[4]; os.makedirs(out,exist_ok=True); g,th,z=export.load(f,n,rs); p=export.params(g,th); np.savez(out+'/params.npz',**p); shutil.copy('pkg/state.py',out); json.dump(export.inst(n,rs),open(out+'/instance.json','w'),indent=1)
x=z['X'][:16]; s,l=state.build(export.inst(n,rs))(dict(np.load(out+'/params.npz')),x); s,l=np.asarray(s),np.asarray(l); np.savez(out+'/configs.npz',x=x,logpsi=l+1j*np.pi*(s<0)); print(out,'kernel parity',abs(g.measure(x)['lp']-l).max(),'sha256',hashlib.sha256(open(out+'/params.npz','rb').read()).hexdigest())
