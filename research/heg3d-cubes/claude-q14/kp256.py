# python kp256.py N RS RUN [M] : the verifier's kinetic_paths gate on M samples (256 is its own setting) of a finished run; resumable; result in runs/kp_N_RS_sRUN.json
import sys; A=sys.argv[:]; n,rss,run,Mx=int(A[1]),A[2],A[3],int(A[4]) if len(A)>4 else 256
sys.argv=['vscore.py',f'runs/v_{n}_{rss}_s{run}.json',f'runs/c{n}_{rss}.npz',str(n),rss,run,'second' if run=='2' else 'first']
from vscore import *
import time
z=np.load(f'runs/v_{n}_{rss}_s{run}.json.ck.npz'); comp=C._spread([np.asarray(v) for v in z['s_c']]); model=M(state.build(I)); V={k:jnp.asarray(v) for k,v in par.items()}; cell=C.cell_from_instance(I)
card=json.load(open(sys.argv[1])); sig=card['sigma_total']; E=C.Ewald.build(cell.A)
x=np.asarray(C.spread_pick(comp,Mx)); meth=('revrev','fdpsi') if 'reverse' in json.dumps(next(q for q in card['physics_gates'] if q['name']=='kinetic_paths')).split(' vs ')[0] else ('fdpsi','revrev')
print(x.shape,meth,sig,flush=True); f=[jax.jit(C.local_energy_parts_fn(model,V,cell,E,m)) for m in meth]; ck=f'runs/kp_{n}_{rss}_s{run}.npz'; R=list(np.load(ck)['R']) if os.path.exists(ck) else []; t0=time.time()
for i in range(len(R),len(x),4):
    y=jnp.asarray(x[i:i+4]); a=np.asarray(f[0](y)[1]); b=np.asarray(f[1](y)[1]); R+=list(np.stack([a,b],1)); np.savez(ck,R=np.array(R)); print(len(R),(a-b),f'mean gap {np.mean([p[0]-p[1] for p in R]):.2e} {time.time()-t0:.0f}s',flush=True)
R=np.array(R); r=Mo.kinetic_paths(lambda m:(lambda y:(0.,jnp.asarray(R[:,meth.index(m)]))),x,meth,chunk=len(x),sigma=sig); json.dump(r,open(ck[:-4]+'.json','w'),indent=1); print(r)
