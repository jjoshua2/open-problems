import os; os.environ.update(JAX_PLATFORMS="cpu", CUDA_VISIBLE_DEVICES="", JAX_SKIP_CUDA_CONSTRAINTS_CHECK="1")  # CPU only: must run before jax is imported
import sys; sys.path.insert(0,'/tmp/vzero')
import jax,numpy as np; jax.config.update('jax_enable_x64',True)
import netket as nk
from qrec_verify import hamiltonians as Hm, instance as I, score as SC
q=lambda *a,**k:None
g=lambda c:[(x['name'],x['status'],x['detail'][-40:]) for x in c['gates'] if x['name']=='zero_mean']
inst=I.load("J1J2/square_16_P_0.5"); s=Hm.build(inst); m=nk.models.RBM(alpha=1,param_dtype=complex); v=jax.tree_util.tree_map(lambda a:a*3.,m.init(jax.random.key(3),np.ones((1,16))))
ex=SC.exact_energy_fullsum(s,m,v)
for seed in(3,4):
    c=SC.evaluate(inst,m,v,seed=seed,min_samples=16384,max_hours=.3,log=q,second=True,system=s); print('spin',c['status'],(c['energy_total']-ex)/c['sigma_total'],g(c),flush=True)
kw=dict(U=4.,t1=1.,t2=-.25,axes=("P","A")); hi,H,gr=Hm.hubbard(3,4,3,3,**kw); s=Hm.System("t",hi,H,gr,12,3,4,{"axes":kw["axes"]})
inst={"instance_id":"test/3x4","model":"Hubbard","lattice":"rectangular-3x4","n_sites":12,"boundary":"PA","params":{"Nf":3,"U":4.,"t2":-.25},"rows":[]}
m=nk.models.Slater2nd(s.hilbert,param_dtype=float); v=m.init(jax.random.key(5),s.hilbert.all_states()[:1]); x=s.hilbert.all_states()
f=SC.own_local_energy_fn(s,m); e=f(v,x); c=f.zero_mean.pop(); la=np.real(np.asarray(m.apply(v,x))); w=np.exp(2*(la-la.max())); w/=w.sum(); print('fermion full basis: <C>',w@c,'sd',np.sqrt(w@c**2),'E',w@e.real)
for seed in(13,14,15):
    c=SC.evaluate(inst,m,v,seed=seed,min_samples=32768,max_hours=.3,log=q,second=True,system=s); print('fermion',c['status'],(c['energy_total']-(w@e.real))/c['sigma_total'],g(c),flush=True)
