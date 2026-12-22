"""Check analytic Fourier patch and portable replacement on multiple samples."""
from pairtest import *
import pade
def verify(id):
    n=int(id[1:]);y=bank('direct'+id)[1,:5];x=y[:,7:].reshape(-1,n,2)
    src,m,b=kspace(n);z=src(x,2,n,False)
    out={}
    for name,t in readout('models'+id)['models'].items():
        step=np.array(t['t']);u=z[:,:,0]@step+t['offset'];f=pade.make_extended(n,variant=name)
        sign,l=np.array([f(30*a) for a in x]).T
        assert np.all(sign==y[:,1])
        e=abs(l-y[:,0]-np.arcsinh(u)).max();assert e<1.e-8
        out[name]=e
    return out
if __name__=='__main__':
    out={id:verify(id) for id in ['S74','S114']}
    save('portableExt',out);print(out)
