"""Use the shortest three reciprocal directions to preserve D6 in a triangular torus."""
from scan import *
import phase as parity
rad.triangle.argtypes=rad.radial.argtypes;rad.triangle.restype=None
def triangle(x,d,n,t):
    assert t and d==2 and n==64
    a=np.array([[-1,1,0,0],shapes['P25'],shapes['D25'],shapes['P15'],shapes['Psoft']],float)
    x=np.ascontiguousarray(x.reshape(-1,n*d),float);y=np.empty((len(x),len(a),1+n*d))
    rad.triangle(d,n,len(x),len(a),a.ctypes.data,x.ctypes.data,y.ctypes.data)
    return np.concatenate([calc(x,d,n,True)[:,np.r_[:10,20:40]],y],1)
def checktri(y):
    v=y[0,0,7:];dx=1.e-5*np.eye(128);a=triangle(v,2,64,True)[0]
    u,w=np.split(triangle(np.r_[v+dx,v-dx],2,64,True),2)
    fd=abs((u[:,:,0]-w[:,:,0]).T/2.e-5-a[:,1:]).max()
    L=np.sqrt(128*np.pi/np.sqrt(3))
    z=v.reshape(64,2)@parity.reflect;z[7]+=L*np.array([.5,np.sqrt(.75)])
    b=triangle(z,2,64,True)[0];par=max(abs(b[:,0]-a[:,0]).max(),abs(b[:,1:].reshape(-1,2)@parity.reflect-a[:,1:].reshape(-1,2)).max())
    assert fd<2.e-6 and par<1.e-8
    return [fd,par]
def runtri(id):
    m=Parent(id);y=bank('f'+id);out=dict(errors=checktri(y))
    a=feature(y,m.r,np.arange(35),triangle);b,G,c=moments(split(a,0));I=np.eye(len(c));test=split(a,1)
    ref=choose(b,G,I[:30].T,.012)
    steps={}
    for k,j in [('Z',[30]),('P',[31]),('D',[32]),('ZP',[30,31]),('ZP15',[30,33]),('Zsoft',[30,34])]:
        steps[k]=choose(b,G,I[list(range(30))+j].T,.012)-ref
    out['fitted']={k:one(test,t,c)[1] for k,t in steps.items()}
    out['step']=steps['ZP'];out['center']=c
    # Same frozen fluid correction at all four densities, no changes to coefficients or offset.
    if id!='F32':
        src=readout('triF32');t=np.array(src['step']);c=np.array(src['center'])
    else:t=steps['ZP']
    E,f,q=a;v=(f-c)@t;w=np.exp(2*np.arcsinh(v));cost=(q@t*t).sum(-1)/(1+v*v)
    cut=8 if id=='F32' else 0
    def mean(v):return leave(v[cut:])
    def ess(v):return v[cut:].mean()**2/np.mean(v[cut:]**2)
    out['frozen']=one(tuple(v[cut:] for v in a),t,c)[1]
    if id.startswith('F'):
        x,A,B=parity.components(m,y)
        def energy(a):return y[:,:,4]-m.K*(a[:,1]+(a[:,3:]**2).sum(1)).reshape(E.shape)
        l=.5*np.logaddexp(2*A[:,0],2*B[:,0]);u=(A[:,2]*np.exp(A[:,0]-l)).reshape(E.shape)
        h=(B[:,2]*np.exp(B[:,0]-l)).reshape(E.shape)
        ea=energy(A);eb=energy(B);e0=u*u*ea+h*h*eb
        corr=mean(w*(e0+cost))/mean(w)
        out['fluid']=dict(energy=err(corr),gain=err(mean(e0)-corr),ess=ess(w))
        energies=[]
        for k,s in [('even',1.),('odd',-1.)]:
            z=u+s*h;num=z*(u*ea+s*h*eb);weight=z*z
            before=mean(num)/mean(weight);after=mean(w*(num+cost*weight))/mean(w*weight)
            out[k]=dict(gain=err(before-after),energy=err(after),vsFluid=err(corr-after),ess=ess(w*weight))
            energies.append([before,after])
        (e,g),(o,h)=energies
        out['gap']=dict(before=err(o-e),after=err(h-g),shift=err(h-g-o+e))
    save('tri'+id,out)
    print(id,'own',[(k,round(z['gain'][0],3)) for k,z in out['fitted'].items()],out['frozen']['gain'],out.get('gap'),flush=True)
if __name__=='__main__':
    for id in sys.argv[1:]:runtri(id)
