"""the crowded-start check of the shared verifier (pull request 28) on the recorded samples of a full run, log psi of the walks from the compiled code, final chains compared with state.py"""
import sys,glob,json,numpy as np
r=sys.argv.pop(1);H='/home/claude/cr57/';W=f'/home/claude/rl/w57p{r}/';sys.path[:0]=[H+'train',H,'/home/claude/ver271']
import jax,jax.numpy as jnp
jax.config.update('jax_enable_x64',True);jax.config.update('jax_cpu_enable_async_dispatch',False)
import state
from engine import Engine
from qrec_verify import heg_crowding as HC,continuum as C
run,seed=sys.argv[1:3];inst=json.load(open(f'/home/claude/qmbl/data/HEG2D/square_57_P_57_0_{r}.json'));p={k:np.asarray(v) for k,v in np.load(W+'params.npz').items()}
E=Engine(inst,p,'double');f0=state.build(inst);f=sorted(q for q in glob.glob(W+f'{run}.json.blocks/smp_*.npz') if 'tmp' not in q);assert len(f)==512;card=json.load(open(W+f'{run}.json'))
la=np.stack([np.load(q)['la'] for q in f],1);k=np.linspace(0,511,32).astype(int);x=np.stack([np.load(f[i])['x'] for i in k],1)
r=HC.after_score(C.cell_from_instance(inst),dict(compression_samples=x,compression_logabs=la[:,k][...,None],logabs=la,logpsi=lambda y: f0(p,jnp.asarray(y))[1],n_burn=card['n_burn'],thin=57,wall_s=card['wall_s']),seed=int(seed),fast=lambda y: np.asarray(E.run(p,np.array(y,dtype=float,order='C'),0)[0]))
json.dump(r,open(W+f'crowd_{run}_{seed}.json','w'),indent=1);print({k:v for k,v in r.items() if k not in('sizes','squeeze')})
