"""First and second response to the density parameter on the actual sampled family."""
from bands import *
def process(tag):
    x,n,r,e,_=bank(tag);x=np.ascontiguousarray(x)
    y=np.empty((len(x),454));p=kernel(n)
    native.measure(n,len(x),x.ctypes.data,p.ctypes.data,y.ctypes.data)
    d=y[:,2::2]@model(n)[1]
    a,b=y[:,0],y[:,1]
    score=a/np.sqrt(r)+2*b
    charge=0.
    for j,h in enumerate((1,2,4,5,8,9,10,13)):
        charge=charge+n*p[36+j]*y[:,3+2*h]/np.sqrt(r)
    # Subtracting any constant from the score is harmless.
    spin=p.copy();spin[36:44]=0.
    uv=spin[:36].reshape(2,2,-1)
    uv-=uv.mean(1,keepdims=True)
    z=np.empty_like(y);native.measure(n,len(x),x.ctypes.data,spin.ctypes.data,z.ctypes.data)
    ss=z[:,0]/np.sqrt(r)+2*z[:,1]
    def mean(v):return leave(v.reshape(e.shape).mean(1))
    def cov(v):return mean(d*v)-mean(d)*mean(v)
    s=score-score.mean()
    first=cov(s)
    second=cov(s*s-a/(2*r**1.5))-2*mean(s)*first
    exponent=1+r*second/first
    res={k:jk(v) for k,v in dict(first=first,second=second,exponent=exponent,spin=cov(ss),fourier=cov(charge),central=cov(score-charge-ss),netCharge=cov(score-ss),fraction=cov(ss)/first).items()}
    print(tag,np.round([res[k][0] for k in ['first','spin','fourier','central','fraction']],5),np.round(res['exponent'],3),flush=True)
    return res
if __name__=='__main__':
    results={t:process(t) for t in sys.argv[1:]}
    (out/'derivative.json').write_text(json.dumps(results,indent=1))
