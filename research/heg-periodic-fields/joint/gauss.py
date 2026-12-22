"""Test Gemini's channels on the fitted multi-radial states."""
from start import *
g=ct.CDLL('./joint/gaussian.so');g.gaussian.argtypes=[I,I,I,D,D,D,V,V];g.gaussian.restype=None
def gauss(x,d,n,sig,center=0.,bend=10.):
    x=np.ascontiguousarray(x.reshape(-1,d*n))
    y=np.empty((len(x),3,1+d*n))
    g.gaussian(d,n,len(x),sig,center,bend,x.ctypes.data,y.ctypes.data)
    return y
def test(id):
    y=bank('q'+id)[:,::2];d,n,tri=geom(y);r=90 if d==3 else 30
    x=y[:,:,7:].reshape(-1,n*d);assert not tri
    source=gauss(x[:len(x)//2],d,n,1.)
    center=source[:,0,0].mean()/n
    def channels(x,d,n,tri):
        return np.concatenate([calc(x,d,n,False)[:,np.r_[:10,20:40]],gauss(x,d,n,.9)[:,:1],gauss(x,d,n,1.,center),gauss(x,d,n,1.15)[:,:1]],1)
    def fd(x,h):
        l,u=np.split(gauss(np.r_[x+np.eye(n*d)*h,x-np.eye(n*d)*h],d,n,1.,center),2)
        return (l[:,:,0]-u[:,:,0]).T/(2*h)
    e=np.max(abs(fd(x[0],1.e-5)-gauss(x[:1],d,n,1.,center)[0,:,1:]));assert e<1.e-7
    a=feature(y,r,np.arange(35),channels);b,G,c=moments(split(a,0));test=split(a,1)
    U=np.eye(len(c));Q=U[:30];dip=U[:20]
    models=dict(pair=U[:10],dip=dip,full=Q,gauss=U[np.r_[:10,31]],dipGaussian=U[np.r_[:20,31]],allGauss=U)
    for i,t in enumerate(['short','sigma1','spin','local','long']):models[t]=np.vstack([Q,U[30+i]])
    res={};val={}
    for name,base in models.items():
        step=choose(b,G,base.T,.012);z,row=score(test,step,c)
        val[name]=z;res[name]=dict(step=step.tolist(),**row)
    for name in models:
        for key in ['dip','full']:res[name]['vs'+key]=err(val[name]-val[key])
    # Direct per-electron asinh applied without the outer gate, frozen lambda=2.
    e0,f,q=test;v=2*f[:,:,33];w=np.exp(2*v-2*v.max())
    res['fixedLocal']=dict(gain=err(leave(e0)-leave(w*(e0+4*q[:,:,33,33]))/leave(w)),ess=w.mean()**2/(w*w).mean(),peak=w.max()/w.mean())
    rng=np.random.default_rng(74012000+n);L=(n*(np.pi if d==2 else 4*np.pi/3))**(1/d)
    z=gauss(L*rng.random((256,n*d)),d,n,1.,center)
    raw=2*(z[:,0,0]-n*center)
    stress={k:np.percentile(abs(v),[50,95,100]).tolist() for k,v in [('raw',raw),('global',np.arcsinh(raw)),('local',2*z[:,2,0])]}
    store('gauss'+id,dict(test=res,gradient=e,center=center,stress=stress))
    print(id,{k:np.round(res[k]['vsfull'],3).tolist() for k in ['dip','sigma1','spin','local','allGauss']},res['fixedLocal'],flush=True)
if __name__=='__main__':
    for id in ('B90','S74','S114','X90'):test(id)
