"""Crowded starts of #472 again: the shared verifier's own check, walked with the compiled kernel, every tenth block compared with the entry's own code. Nothing raises, all is kept."""
import sys,time,pickle,json,numpy as np
sys.path[:0]=['/home/claude/research-index/verifier','/home/claude/p472']
import jax,jax.numpy as jnp; jax.config.update('jax_enable_x64',True)
import state
from qrec_verify import heg_kernels as H, heg_crowding as W, continuum as CT
from qrec_verify.heg_kernels import pair2d
SEED=int(sys.argv[1]); MOVES=int(sys.argv[2])
inst=json.load(open('square_114_P_57_57_20.json')); p={k:v for k,v in np.load('params.npz').items()}
f=state.build(inst); g=jax.jit(lambda y: jnp.real(f(p,y)[1]))
own=lambda x: np.concatenate([np.asarray(g(jnp.asarray(b))) for b in np.asarray(x).reshape(-1,32,228)])
k=pair2d.make(inst,H.numbers(p)); fast=lambda x: np.asarray(k.logpsi(np.ascontiguousarray(x,float))[1])
cell=CT.cell_from_instance(inst)
_,d=pickle.load(open('/home/claude/q04/out/472/s_2562838376.json.ck','rb'))
host=np.array(d['x']); L=np.load('keep/1449200941.npz')['logabs']
ref=W.ordinary(L,W.crowding(cell,host)); print(ref,flush=True)
x,size,fac=W.squeeze(cell,host.reshape(128,cell.n,2),np.random.default_rng([SEED,0xC20D]))
w=W._Walk(cell,fast,print,True); w.start(jax.random.fold_in(jax.random.PRNGKey(SEED),0xC20D),x,0.002)
rows=[]; done=0; t=time.time()
while done<MOVES:
    s,nb=w.go(500); done+=500
    a=own(w.x); dif=np.abs(a-s[-1]); r=W.judge(ref,size,fac,s,nb); rows.append((done,np.asarray(w.x),s[-1],a,nb))
    bad=dif>1e-6*np.maximum(1,np.abs(a))
    print(done,f"{time.time()-t:.0f}s",{q:r[q] for q in ('verdict','dissolved','crowded_low','borderline','hidden')},'low top',r.get('crowded_low_highest_log_psi'),'differ',int(bad.sum()),'max',dif.max(),'of those: own',np.round(a[bad][:4],1),'fast',np.round(s[-1][bad][:4],1),'neigh',nb[bad][:4],flush=True)
    pickle.dump(dict(rows=rows,size=size,fac=fac,series=s,ref=ref,seed=SEED,r=r),open(f'crowd_{SEED}.pkl','wb'))
json.dump({q:v for q,v in dict(r,moves=done,seed=SEED,ordinary=ref).items()},open(f'crowd_{SEED}.json','w'),indent=1,default=float)
