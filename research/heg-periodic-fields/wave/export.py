from newwalk import *
import state_wave,hashlib
from rs90 import state as standalone
instance=dict(model='HEG3D',lattice='sc',params=dict(N_up=7,N_dn=7,rs=90))
g,c,o,s=init('14_90')
p=state_wave.params_for(instance)
p.pop('correction')
path=Path('wave/rs90/params.npz')
np.savez(path,**p)
p=dict(np.load(path))
trial_fn=standalone.make(instance)
fast=Fast(g,np.r_[Fast(g,c,o,s).c,p['residual']],7,s)
x=np.load(cache/'rw471000.npy')[:,0,:].copy()
x[1]=x[0]+np.tile([.39,-.94,.118],14)
x[2]=x[0];x[2,1]+=g.L
x[3]=x[0];x[3,:6]=x[0,[3,4,5,0,1,2]]
v=np.asarray([trial_fn(p,q*90) for q in x])
b=draw(g,c,o,spec=s,x=x)
assert np.all(v[:,0]==b[:,1]) and v[0,0]==-v[3,0]
err=max(abs(v[:,1]-fast(x)))
u=np.random.default_rng(13).normal(size=42);u/=np.linalg.norm(u)
d=.0001
def f(t):return trial_fn(p,90*(x[0]+u*t))[1]
e=abs((8*(f(d)-f(-d))-f(2*d)+f(-2*d))/(12*d)-u@(b[0,6:]+trial(g,x[:1],p['residual'])[0,1:]))
assert max(err,e,np.ptp(v[:4,1]))<1e-7
Z=np.random.default_rng(394011).uniform(-g.L/2,g.L/2,(2048,42))
B=2*(fast(.85*Z)-fast(Z))+42*np.log(.85)
ans=dict(sha256=hashlib.sha256(path.read_bytes()).hexdigest(),uniform_n=len(Z),uniform_positive=int((B>0).sum()),maxB=B.max(),log_error=err,gradient_error=e,parameters=sum(a.size for a in p.values()))
print(ans)
save('export',ans)
