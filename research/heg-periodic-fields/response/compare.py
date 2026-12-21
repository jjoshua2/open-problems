"""Use two independent endpoint distributions for low-variance paired estimates."""
from alternate import *
from scipy.special import expit,logsumexp
from scipy.optimize import brentq
def probe(m):
    if m.s is None:
        lib=ct.CDLL('./response/probe'+m.key+'.so')
        lib.sample.argtypes=m.lib.sample.argtypes;lib.sample.restype=None
        m.lib=lib
def collect(m,states,idx,y):
    l=[];e=[];sg=[]
    for v in states:
        a,b,c=m.evalenergy(v,y)
        l.append(a);sg.append(b);e.append(c)
    np.testing.assert_allclose(l[idx],y[:,:,0],atol=1.e-6,rtol=0)
    np.testing.assert_allclose(e[idx],y[:,:,5],atol=1.e-4,rtol=0)
    assert np.all(sg[idx]==y[:,:,1])
    return np.stack(l),np.stack(e),np.stack(sg)
def paired(banks):
    # Index 0 and 1 supply samples. Each bank gets equal mixture weight.
    n=[len(k[0][0]) for k in banks]
    def once(drop=(-1,-1)):
        def mean(z,i):
            v=z.mean(-1);return v.mean(-1) if drop[0]!=i else (v.sum(-1)-v[...,drop[1]])/(n[i]-1)
        a,b=[2*(l[1]-l[0]) for l,e,s in banks]
        c=brentq(lambda q:mean(expit(a-q),0)-mean(expit(q-b),1),-10000.,10000.)
        zz=[];ee=[];ww=[];over=[];cross=[]
        for i,(l,e,s) in enumerate(banks):
            w=2*l-np.logaddexp(2*l[0],2*l[1]-c)
            w=np.exp(w-shift[:,None,None])
            zz.append(mean(w,i));ee.append(mean(w*(e-center),i));ww.append(mean(w*w,i))
            over.append(mean(expit((1 if i==0 else -1)*(2*l[1]-2*l[0]-c)),i))
            cross.append(mean(s[0]!=s[1],i))
        z=np.mean(zz,0);v=np.mean(ee,0)/z
        return np.r_[v[0]-v[1],v[0]-v[2],v[2]-v[1],v[2]-v[3],v[3]-v[1],v[2]-v[4],v[4]-v[1],
                     np.sum(over),np.mean(cross),z*z/np.mean(ww,0)]
    center=banks[0][1][0].mean();shift=np.mean([np.median(2*(q[0]-q[0][0]),axis=(1,2)) for q in banks],0)
    val=once();err2=np.zeros_like(val)
    for i,N in enumerate(n):
        j=np.array([once((i,l)) for l in range(N)])
        err2+=j.var(0)*(N-1)
    table=dict(zip(['total','quadBlock','alternations','orbitalAtQ','ampAfterOrbital','ampAtOld','orbitalAfterAmp','bridge','sign','essOld','essFinal','essQ','essNode','essAmp'],np.c_[val,np.sqrt(err2)].tolist()))
    return table
def swap(m,p,q):
    # Keep amplitudes from p and orbital parameters from q.
    z=p.copy()
    if m.crystal:z[0]=q[0]
    elif m.key=='twist':z[-16:]=q[-16:]
    else:
        z[16:32]=q[16:32]
        if m.d==3:z[67:69]=q[67:69]
    return z
def compare(tag,r):
    m=Trial(tag,r);probe(m)
    y=m.y[len(m.y)//2:]
    z=bank('alt2'+tag)
    q=np.array(result('alt'+tag)[-1]['params'])
    states=[m.parent,q,m.p,swap(m,m.p,q),swap(m,q,m.p)]
    # The old bank second half was excluded from training. The endpoint is independently sampled.
    i,j=(4,6) if m.n==114 else (2,3)
    v=paired([collect(m,states,0,y[:,::i]),collect(m,states,1,z[:,::j])])
    print(tag,[(k,np.round(w,3).tolist()) for k,w in v.items()][:9],flush=True)
    dump('paired'+tag,v)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        k,r=arg.split(':');compare(k,int(r))
