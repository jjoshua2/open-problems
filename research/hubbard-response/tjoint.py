import numpy as np,pbf,fast,joint
st,d=pbf.load('r1_avg.npz'); z=np.load('c1.npz'); c=z['coef'].reshape(4,6,128)[:,:3].copy().ravel(); c0=float(z['c0'])-1.0; x=d['x'][:6].copy(); cls,sc=pbf.tie(st.geo,freeze=('cn',),**joint.TIE); R=fast.Resp(st,(.4,),1); O,F,a,l,bad=joint.grad(st,R,c,c0,x,cls,sc); print(cls['n'],{k:v for k,v in cls['ranges'].items()},'a',a,bad)
rng=np.random.default_rng(1)
def lp(e,v): s=st.updated(cls,e*v*sc); r=fast.Resp(s,(.4,),1); return joint.grad(s,r,c,c0,x,cls,sc)[3]
for q,(i,j) in cls['ranges'].items():
    v=np.zeros(cls['n']); v[i:j]=rng.normal(size=j-i); e=1e-5; g=(lp(e,v)-lp(-e,v))/(2*e); an=O@v; g-=g[0]; an-=an[0]; print(q,np.round(an,4),abs(g-an).max())
