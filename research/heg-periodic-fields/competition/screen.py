"""Compute training and test statistics on the best large-cell guides. Split by whole chains."""
from kernels import *
from compete import save,load
from scipy.linalg import eigh
other=ct.CDLL('./competition/other.so').other
other.argtypes=[I,I,I,D,V,V];other.restype=None
def prepare(tag):
    id=tag[-4:] if tag.endswith('114') else tag[-3:];a=setup_case(id);m=model(a);z=read(tag)
    p=np.array(z['params'])
    old=m.lib.sample.argtypes
    m.lib=ct.CDLL('./competition/flow'+m.key+'.so')
    m.lib.sample.argtypes=old;m.lib.sample.restype=None
    m.activate=lambda p:np.ascontiguousarray(np.r_[p,z['c'],z['mu']])
    i=m.base+124
    # m.base includes the 23-parameter first layer. Kernel add[] starts immediately after bare SJB.
    i=(69 if a.n==54 else 41)+124
    assert round(p[i+4])*5+11+i==len(p)
    p[i:i+3]=0.
    q=read('step'+id) if tag.startswith('slope') else read('fit'+id)[z['key']]
    ix=np.r_[0:30,[a.idx[k] for k in ['G','R','P30','GR','GP','RP']],a.col:a.col+(a.l if a.n==54 else a.nb)]
    t=np.array(q['t'])[ix];t=np.r_[t,np.zeros(4)]
    def source(x):
        x=np.ascontiguousarray(x.reshape(-1,a.d*a.n));o=np.empty((len(x),4,1+a.d*a.n))
        other(a.n,a.d,len(x),a.k,x.ctypes.data,o.ctypes.data)
        return np.concatenate([a.source(x)[:,ix],o],1)
    return SimpleNamespace(a=a,m=m,p=p,i=i,t=t,ix=ix,source=source,offset=q['offset'],c=z['c'])
def generate(tag,stride=3):
    t0=time.time();h=prepare(tag);m=h.m;p=h.p
    y=bank(tag)[:,::stride];x=y[:,:,7:].reshape(-1,h.a.n*h.a.d);e=y[:,:,5]
    d=np.random.default_rng(83).normal(size=x.shape[1]);eps=.000002
    s=h.source(np.array([x[0],x[0]+eps*d,x[0]-eps*d]))
    errF=np.max(abs((s[1,-4:,0]-s[2,-4:,0])/(2*eps)-s[0,-4:,1:]@d))
    assert errF<1.e-5
    assert abs(m.evalenergy(p,y[:2,:4])[2]-e[:2,:4]).max()<1.e-5
    test=p.copy();test[h.i:h.i+3]=[.087,-.061,.013]
    checks=fdcheck(m,test,x[0]);print(tag,'confirmed',checks,errF,flush=True)
    f=[];Q=[]
    for i in range(0,len(x),64):
        w=h.source(x[i:i+64]);f.append(w[:,:,0]);u=w[:,:,1:]
        Q.append((u@u.transpose(0,2,1))*m.K)
    v=np.concatenate(f);Q=np.concatenate(Q)
    np.save(cache/('triGram'+tag),Q)
    print(tag,'gram',time.time()-t0,flush=True)
    base=(1/(h.c+y[:,:,3]));base/=base.mean()
    # Estimate signed derivative of the state and Hamiltonian action, normalized by old signed state.
    def rel(q):
        l,sg,E=m.evalenergy(q,y)
        u=sg*y[:,:,1]*np.exp(l-y[:,:,0]);return np.stack([u,u*(E-e.mean())],-1)
    b=[]
    for j in range(3):
        a=np.zeros_like(p);a[h.i+j]=.00005;b.append((rel(p+a)-rel(p-a))/.0001)
    np.savez(cache/('triBase'+tag),f=v,base=base,E=e,deriv=np.stack(b,2),stride=stride)
    save('flowcheck'+tag,dict(**checks,other=errF,stride=stride,seconds=time.time()-t0))
    print(tag,'done',time.time()-t0,flush=True)
if __name__=='__main__':
    for tag in sys.argv[1:]:generate(tag)
