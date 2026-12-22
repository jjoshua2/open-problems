from screen import *
import stripe as files
fnW=ct.CDLL('./spinsector/weights.so').weights
fnW.argtypes=[I,I,I,D,V,V];fnW.restype=None
def get(tag):
    combo=tag.startswith('direct')
    h=prepare(tag[6:] if combo else tag);a=h.a
    if combo:
        old=load('projectslopeB90')['assess']['joint']
        h.t+=old['step'];h.offset+=old['offset']
    return h
def make(tag):
    h=get(tag);a=h.a;d=a.n*a.d
    y=bank(tag)[:,::2 if tag.startswith('direct') else 3]
    def fields(x):
        x=np.ascontiguousarray(x.reshape(-1,d));out=np.empty((len(x),18,1+d))
        fnW(a.n,a.d,len(x),a.k,x.ctypes.data,out.ctypes.data)
        return np.concatenate([a.source(x)[:,h.ix],out],1)
    x=y[:,:,7:].reshape(-1,d)
    t=np.random.default_rng(771).normal(size=d)*2.e-6
    f=fields(np.stack([x[0],x[0]+t,x[0]-t]))
    e=abs((f[1,:,0]-f[2,:,0])*.5-f[0,:,1:]@t).max()/2.e-6
    assert e<2e-5,e
    diff=abs(h.source(x[:3])[:,-4:-1]-fields(x[:3])[:,-12:-9]).max()
    assert diff<1.e-7
    F=[];A=[]
    for i in range(0,len(x),64):
        f=fields(x[i:i+64]);g=f[:,:,1:];A.append(h.m.K*(g@g.transpose(0,2,1)));F.append(f[:,:,0])
    w=1/(h.c+y[:,:,3])
    np.savez(cache/('scalar'+tag),w=w,E=y[:,:,5],F=np.concatenate(F),Q=np.concatenate(A),fd=e,diff=diff)
    print(tag,e,diff,len(x),flush=True)
if __name__=='__main__':
    for tag in sys.argv[1:]:make(tag)
