"""Paired positive-factor test using the exact integration-by-parts identity."""
from base import *
rad=ct.CDLL('./spectra/radial.so');rad.radial.argtypes=[I,I,I,I,V,V,V];rad.radial.restype=None
shapes=dict(P25=[2.5,0,.05,0],D25=[2.5,1.5,.05,0],P15=[1.5,0,.05,0],P35=[3.5,0,.05,0],
            Unit=[0,1,.05,0],Z55=[-1,.55,0,0],Z75=[-1,.75,0,0],Z135=[-1,1.35,0,0],
            Spin75=[-1,.75,0,1],Spin1=[-1,1.,0,1],Psoft=[2.5,0,.45,0],Dsoft=[2.5,1.5,.45,0])
def radial(x,d,n,spec):
    a=np.ascontiguousarray(spec,float).reshape(-1,4);assert n<=128 and d in [2,3]
    x=np.ascontiguousarray(x.reshape(-1,n*d),float);y=np.empty((len(x),len(a),1+n*d))
    rad.radial(d,n,len(x),len(a),a.ctypes.data,x.ctypes.data,y.ctypes.data);return y
def source(x,d,n,tri):
    assert not tri
    return np.concatenate([channel(x,d,n,False),radial(x,d,n,list(shapes.values()))],1)
def one(a,t,c):
    e,f,q=a;v=(f-c)@t;g=(q@t*t).sum(-1)
    w=np.exp(2*np.arcsinh(v));gain=leave(e)-leave(w*(e+g/(1+v*v)))/leave(w)
    return gain,dict(gain=err(gain),ess=w.mean()**2/np.mean(w*w),peak=w.max()/w.mean(),mean=v.mean(),std=v.std(),kin=g.mean())
def scan(tag):
    t0=time.time();y=bank(tag);d,n,tri=geom(y);r=90 if d==3 else 30
    x=y[0,0,7:];dx=1.e-5*np.eye(n*d);spec=list(shapes.values())+[[-1,1,0,0]]
    f,g=np.split(radial(np.r_[x+dx,x-dx],d,n,spec),2)
    orig=radial(x,d,n,spec)[0];fd=abs((f[:,:,0]-g[:,:,0]).T/2.e-5-orig[:,1:]).max(axis=1)
    assert max(fd)<1.e-6 and np.max(abs(orig[-1]-gauss(x,d,n,1)[0,0]))<1.e-9
    a=feature(y,r,np.arange(31+len(shapes)),source)
    b,G,c=moments(split(a,0));test=split(a,1);basis=np.eye(len(c))
    ref=choose(b,G,basis[:31].T,.012);base,details=one(test,ref,c);ans={}
    for j,key in enumerate(shapes,31):
        t=choose(b,G,basis[np.r_[:31,j]].T,.012)-ref
        w=t[31:];row=dict(step=np.r_[t[:31],t[j]],R2=G[j,:31]@fit(G[:31,:31],G[:31,j],.012)/G[j,j],pred=-2*t@b-t@G@t)
        for name,k in [('full',1.),('half',.5),('small',.3),('reverse',-1.)]:
            row[name]=one(test,k*t,c)[1]
        if key.startswith(('P','D')):row['raw055']=one(test,.55*basis[j],c)[1]
        u,row['withRefit']=one(test,ref+t,c);row['increment']=err(u-base)
        ans[key]=row
    save('scan'+tag,dict(fd=fd,c=c,refit=details,models=ans))
    print(tag,round(time.time()-t0,2),[(k,np.round([z['step'][-1],*z['full']['gain'],*z['increment']],4).tolist()) for k,z in ans.items()],flush=True)
if __name__=='__main__':
    for key in sys.argv[1:]:scan(key)
