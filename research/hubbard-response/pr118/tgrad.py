import numpy as np,sbf,ctypes
s=sbf.load118(response=False); x=sbf.random_conf(s.geo,4,42,3); r=sbf.seeds(4,3); s.run(x,r,burn=5,eloc=False)
rng=np.random.default_rng(0); d={q:rng.normal(size=s.k[q].shape) for q in sbf.KEYS}; g=s.geo
O,lp=s.grad(x); v=np.concatenate([d['v_nn_shell'],d['v_ss_shell'],d['g_gutzwiller'],d['g_dh'].ravel(),d['gate'].ravel(),d['second'].ravel(),d['third'].ravel()]); dF=np.einsum('hij,hij->ij',d['f_r'][:,g.shell],g.mod)
for single in (False,True):
  s.single=single; cls=np.arange(g.L**2,dtype=np.int32).reshape(g.L,g.L).copy(); O,lp=s.grad(x,cls); an=O[:,:len(v)]@v+O[:,len(v):]@dF.ravel()
  def lv(e): t=sbf.State(g,42,s.ref,single=single,**{q:s.k[q]+e*d[q] for q in sbf.KEYS}); return t.grad(x,cls)[1], t.run(x.copy(),r.copy(),burn=0,ns=1,thin=0,eloc=False)[2][0]
  a,b=lv(1e-5),lv(-1e-5); print(single,'logpsi',abs(a[0]-a[1]).max(),'grad',an,(a[1]-b[1])/2e-5)
