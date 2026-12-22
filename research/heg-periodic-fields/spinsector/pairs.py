"""Symmetric AGP with two variants. Pure is spin independent outside the determinant.
Dressed uses the original spin-dependent pair functions. Both have 32+32 spin labels."""
from stripe import *
import compete as cp
class Pair(Cell):
    def __init__(self,pure):
        super().__init__('PM',32)
        self.pure=pure
        self.sites=np.ascontiguousarray(np.r_[self.sites[:16],Cell('FM',32).sites[16:]])
        self.p=np.r_[load('PM32')['history'][-1]['p'],np.zeros(8)]
        if pure:
            t=self.p;t[105]=1;t[10:19]=0
            t[73:81]=t[81:89]=.5*(t[73:81]+t[81:89])
            for l,r in [(24,29),(32,39),(47,52),(55,62),(65,72)]:t[l:r]=0.
def build():
    env=vars(cp).copy()
    obj=ct.CDLL('./spinsector/paired.so');obj.fermion.argtypes=fn.argtypes;obj.fermion.restype=None
    env['lib']=obj
    def method(f,rules):
        import textwrap
        s=textwrap.dedent(inspect.getsource(f))
        for a,b in rules:
            assert s.count(a)==1
            s=s.replace(a,b)
        exec(s,env);return env[f.__name__]
    Pair.call=method(Cell.call,[('len(p)==101','len(p)==109')])
    return method(cp.fitstep,[('m.u==64','m.pure'),('idx=([0] if m.crystal else [])+[95,96,97]','idx=[95,96,97]+([101,102,103,104] if m.agp else [])+([] if m.pure else [106,107,108])'),('[.16]*','[.10]*'),('.85,.29','.74,.26')])
def spintest(m,p,points):
    # Coefficient of an S+ image. Reorder with the sign of the exchange of a spin label.
    a=points.reshape(-1,64,2);x=[]
    for i in list(range(32))+[32]:
        y=a.copy();y[:,[32,i]]=y[:,[i,32]];x.append(y)
    z=m.call(p,np.array(x))[0].reshape(33,len(a),-1)
    v=z[:,:,2]*np.exp(z[:,:,0]-z[:,:,0].max(0));v[:-1]*=-1
    return max(abs(v.sum(0))/abs(v).sum(0))
def checks(m):
    p=m.p.copy();p[101:105]=[.17,-.032,.06,.021]
    z=bank('racePM32')[:4,0,7:]
    spin=spintest(m,p,z)
    if m.pure:assert spin<1.e-8,spin
    if not m.pure:p[106:109]=[.04,.02,.008]
    x=z[0];b=m.call(p,x)[0][0]
    def fd(e):
        u=e*np.eye(128);l,r=np.split(m.call(p,np.r_[x+u,x-u])[0],2)
        return np.r_[np.trace(l[:,3:]-r[:,3:]),l[:,0]-r[:,0]]/(2*e)
    diff=abs((4*fd(.00004)-fd(.00008))/3-np.r_[b[1],b[3:]])
    q=m.p.copy();q[105]=0
    v=m.call(q,z)[0];w=Cell('PM',32).call(q[:101],z)[0];match=abs(w-v).max()
    assert diff.max()<.001 and match<.0001,(diff.max(),match)
    return dict(grad=diff[1:].max(),lap=diff[0],raiseError=spin,reduction=match)
def experiment(tag,cycles=3):
    fit=build();m=Pair(tag.startswith('pure'));m.agp='agp' in tag
    p=m.p.copy();seed=244000000+int(m.pure)*100000+int(m.agp)*10000
    out=dict(check=checks(m),site=m.sites,history=[])
    print(tag,out['check'],flush=True)
    start=time.time()
    for k in range(cycles+1):
        spec=[seed+100*k,10,204,1150,5] if k<cycles else [seed+100*k,16,624,3400,6]
        y=m.draw(p,*spec);s=desc(y);entry=dict(p=p,spec=spec,stats=s)
        if k<cycles:p,entry['step']=fit(m,p,y[:,::2])
        else:
            np.save(cache/('spin'+tag),y)
            entry['spin']=spintest(m,p,y[:8,0,7:])
        out['history'].append(entry);save(tag,out)
        print(tag,k,np.round([*s['E'],s['std'],s['groups'],s['time'],*s['balance'],time.time()-start],3),np.round(p[101:],5),flush=True)
if __name__=='__main__':
    for tag in sys.argv[1:]:experiment(tag)
