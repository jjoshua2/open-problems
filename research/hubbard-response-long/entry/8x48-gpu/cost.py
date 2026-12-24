import sys,numpy as np; sys.path.insert(0,'.'); import jax, jax_host as J
h=J.build('../8x48/state.npz'); m=h.m; X=np.load('../8x48/configs.npz')['x']; S=(X[:,384:]+2*X[:,:384]).astype(np.int32); S=np.concatenate([S,S])[:64]
sh=lambda t: jax.tree_util.tree_map(lambda a: jax.ShapeDtypeStruct(a.shape,a.dtype),t)
import collections,re
c=jax.eval_shape(h.fresh,m.p,S); mv,_,_=h.moves(S,S,10); f=jax.eval_shape(h.first,m.p,c,mv); b=np.zeros(64,bool)
def rep(name,l):
    k=l.compile(); q=k.cost_analysis(); q=q[0] if isinstance(q,list) else q; a=k.memory_analysis(); print(f"{name}: {q['flops']/1e9:.2f} Gflop, {q['bytes accessed']/1e9:.2f} GB accessed, temp {a.temp_size_in_bytes/1e9:.2f} GB, args {a.argument_size_in_bytes/1e9:.2f}, out {a.output_size_in_bytes/1e9:.2f}",flush=True); return k
rep('fresh64',h.fresh.lower(m.p,S)); ks=rep('step64',h.step.lower(m.p,c,f,b,mv,b)); T=ks.as_text(); E=T[T.index('ENTRY'):]; print(collections.Counter(re.findall(r'= \S+ ([a-z-]+)\(',E)).most_common(12))
P=16; c,A,_,_=jax.eval_shape(h.many,m.p,S[:P]); rep('parents16',h.many.lower(m.p,S[:P])); R=h.ROW; mv=tuple(np.resize(x,(R,)+x.shape[1:]) for x in h.moves(S,S,8)[0]); k=rep(f'near{R}',h.near.lower(m.p,c,A,np.zeros(R,int),mv))
open('near.hlo','w').write(k.as_text())
