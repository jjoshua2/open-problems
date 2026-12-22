"""Two-bank backflow screen. Positive savings compare with Gaussian residual alone."""
from direct import *
def test(id):
    m,p,m.lib=setup(id);a=bank('direct'+id)[:,::2];b=bank('f'+id)[:,::2]
    u,e=rel(m,p,b)
    out={}
    for v in ([-.2,-.35,-.5,-.65,-.8,-1.] if id=='B90' else [-.05]):
        t=p.copy();t[-1]=v;w,h=rel(m,t,b);z=pair(m,t,a)
        z['other']=err(leave(u*u*e)/leave(u*u)-leave(w*w*h)/leave(w*w))
        z['otherEss']=np.mean(w*w)**2/np.mean(w**4)
        out[str(v)]=z
        print(id,v,z,flush=True)
    store('flow'+id,out)
if __name__=='__main__':
    for s in ['B90','S74','S114']:test(s)
