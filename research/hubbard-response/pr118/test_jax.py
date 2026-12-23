import sys,time,ctypes,numpy as np,jax
jax.config.update("jax_enable_x64",True)
from flax import serialization
sys.path.insert(0,'/home/claude/ext/scidis-discoveries/qmbl/code/wave6_stripe_6x16_u8'); import model, sbf
v=serialization.msgpack_restore(open('/home/claude/ext/ck118/hubbard96.msgpack','rb').read())
v=jax.tree_util.tree_map(jax.numpy.asarray,v); s=sbf.load118(); x=sbf.random_conf(s.geo,64,42,1); rng=sbf.seeds(64,2)
t=time.time(); oc,oe,ol,info=s.run(x,rng,burn=10,ns=1,thin=1); print('run',time.time()-t,info,oe.mean()/96)
c=oc[-1]; an=np.asarray(model.anchor_log(v['anchor']['stack'],c.astype(np.int32),v['anchor']['reference'])); print('anchor',abs(an-ol[-1]).max())
t=time.time(); f,h,l=s.basis(c,h=False); print('basis ms/eval',(time.time()-t)/64*4*1e3)
w=np.tile(np.r_[s.c0,np.ones(21)],2); a=f@w; z=np.asarray(model.Projected().apply(v,c)); print('full',abs(np.log(abs(a))+l-z.real).max(),'sign',abs((a<0)*np.pi-z.imag).max())
t=time.time(); f,h,l=s.basis(c[:16]); print('Eloc s/sample/core',(time.time()-t)/16*4)
one=np.r_[1,np.zeros(21),1,np.zeros(21)]; print('E anchor two ways',abs((h@one)/(f@one)-oe[-1][:16]).max())
