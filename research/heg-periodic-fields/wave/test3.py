from newwalk import *
import state_wave
g,c,o,s=init('14_90')
instance=dict(model='HEG3D',lattice='sc',params=dict(rs=90,N_up=7,N_dn=7))
fn=state_wave.make(instance)
a=Fast(g,c,o,s)
x=np.load(cache/'wave14_90.npy')[:8,0,7:].copy()
x[1]=x[0]+np.tile([.54,-.025,.711],g.n)
x[2]=x[0];x[2,1]+=g.L
x[3]=x[0];x[3,:6]=x[0,[3,4,5,0,1,2]]
results={}
for key in ('linearize','tie','all'):
    p=state_wave.params_for(instance,key)
    q=Fast(g,np.r_[a.c,p['residual']],7,s)
    b=draw(g,c,o,spec=s,x=x)
    h=trial(g,x,p['residual'])
    vals=np.array([fn(p,g.r*y) for y in x])
    assert np.all(vals[:,0]==b[:,1]) and vals[0,0]==-vals[3,0]
    err=[np.ptp(vals[:4,1]),abs(vals[:,1]-q(x)).max(),abs(vals[:,1]-b[:,0]-h[:,0]).max()]
    v=np.random.default_rng(345).normal(size=42);v/=np.linalg.norm(v)
    eps=.0001
    def F(t):return fn(p,g.r*(x[0]+v*t))[1]
    d=(8*(F(eps)-F(-eps))-F(2*eps)+F(-2*eps))/(12*eps)
    err.append(abs(d-v@(h[0,1:]+b[0,6:])))
    assert max(err)<1.e-7,err
    results[key]=err
    print(key,err)
save('portable3',results)
