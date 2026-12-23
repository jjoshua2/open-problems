"""bench.py PR...: seconds for one sampler move of 128 chains, and per local energy (forward Laplacian), by chunk. In-process."""
import sys,json,time,os
os.environ['QMBL_ISOLATE']='0'
sys.path.insert(0,'/home/claude/vf')
import jax,numpy as np,jax.numpy as jnp;jax.config.update('jax_enable_x64',True)
import op_verify
from qrec_verify import continuum as CT
import importlib.util
def load(P):
    d=json.load(open(f'code/{P}/info.json'));f=d['file'];sys.path.insert(0,os.path.dirname(f))
    sp=importlib.util.spec_from_file_location(f's{P}',f);m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
    inst=json.load(open(f"/home/claude/qmbl/data/{d['instance']}.json"));fn=getattr(m,d['fn'])(inst)
    p={k:np.asarray(v) for k,v in np.load(d['params']).items()} 
    return d,inst,type('M',(),{'apply':staticmethod(fn)}),p
for P in sys.argv[1:]:
    try:
        d,inst,M,p=load(P);cell=CT.cell_from_instance(inst);x=np.random.default_rng(0).random((128,cell.n,cell.dim))@cell.A;x=jnp.asarray(x.reshape(128,-1))
        lp=jax.jit(CT.logpsi_fn(M,p));lp(x).block_until_ready();t=time.time();k=0
        while time.time()-t<2: lp(x).block_until_ready();k+=1
        mv=(time.time()-t)/k;res=[]
        ew=CT.Ewald.build(cell.A)
        for m in ('fwdlap',):
          for c in (4,):
            f=jax.jit(CT.local_energy_parts_fn(M,p,cell,ew,m));t=time.time();f(x[:c])[1].block_until_ready();tc=time.time()-t;t=time.time();k=0
            while time.time()-t<3 or k<1: f(x[:c])[1].block_until_ready();k+=1
            res.append((m,c,round((time.time()-t)/k/c*1e3,2),round(tc)))
        n=cell.n;tot=(max(2000,20*n)+512*max(8,n))*mv/3600+65536*min(r[2] for r in res)/1e3/3600
        print(P,d['instance'],f'move {mv*1e3:.1f} ms; eloc ms/sample',res,f'=> {tot:.2f} h per seed here',flush=True)
    except Exception as e: print(P,'ERR',repr(e)[:300],flush=True)
