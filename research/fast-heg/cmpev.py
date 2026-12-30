"""cmpev.py PR CKFILE OUTDIR: kernel outputs on eight chains of a running measurement (from its save file) plus two crowded rows, as candidate.npz for compare-evaluators"""
import sys,os,json,pickle;sys.path.insert(0,'/home/claude/q04/k');sys.path.insert(0,'/home/claude/vf');os.chdir('/home/claude/q04')
import numpy as np,jax;jax.config.update('jax_enable_x64',True)
from par import kernel
from qrec_verify import continuum as CT
a,ck,out=sys.argv[1:4];os.makedirs(out,exist_ok=True)
try: s=np.load(ck,allow_pickle=True);s={k:s[k] for k in s.files}
except Exception: s=pickle.load(open(ck,'rb'))
s=s[1] if isinstance(s,tuple) else s
x=np.asarray(s['x'] if isinstance(s,dict) else s[1]);x=x.reshape(x.shape[0],-1)
d=json.load(open(f'code/{a}/info.json'));inst=json.load(open(f"/home/claude/qmbl/data/{d['instance']}.json"));cell=CT.cell_from_instance(inst)
_,_,_,K=kernel(a);y=x[::16][:8].copy();m=y[0].reshape(cell.n,cell.dim).mean(0);z=x[1:3].copy().reshape(2,cell.n,cell.dim);z=z.mean(1,keepdims=True)+.6*(z-z.mean(1,keepdims=True));y=np.concatenate([y,z.reshape(2,-1)])
sg,la=K.logpsi(y);l2,lap,g2=K.lap(y);t=-.5*(lap+g2);pe=np.asarray(jax.vmap(CT.Ewald.build(cell.A).energy_fn(cell.n))(y))
np.savez(out+'/candidate.npz',x=y,logpsi=la+1j*np.pi*(sg<0),kinetic=t,t_grad=.5*g2,eloc=t+pe);print(a,la[:3],t[:3])
