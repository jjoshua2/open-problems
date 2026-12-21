"""Which part of the kinetic-metric optimum would follow r_s for fixed wavefunctions?"""
from predict import *
def analyze(tag):
    y,d,n,t,r=info(tag)
    a=coord(tag);e,f,q,z=split(a,False)
    rec=read('predict'+tag)
    u=np.array(rec['pure']['step'][:13])/rec['strength']
    pot=y[len(y)//2:,:,4].copy()
    if n!=64 and not tag.startswith('crystal'):pot*=1e6/(r*n)
    assert np.mean(pot)<np.mean(e)
    F=f@u;K=leave((q@u)@u)
    def cov(x):return leave(F*x)-leave(x)*leave(F)
    kin=-(cov(e-pot)+leave(z@u))/K;v=-cov(pot)/K
    b=kin+v
    ans=dict(kin=err(kin),potential=err(v),linear=err(b),ratio=err(b/rec['strength']),slope=err(v/r))
    print(tag,*(np.round(ans[k],3).tolist() for k in ['kin','potential','linear','ratio']),flush=True)
    dump('affine'+tag,ans)
if __name__=='__main__':
    for tag in sys.argv[1:]:analyze(tag)
