from features import *
from itertools import permutations,product

def brute(x,L,win):
    n,d=x.shape;a,rc,h=win
    shifts=np.array(list(product(range(-1,2),repeat=d)))
    out=np.zeros(13)
    for i in range(n):
        r=x[i]-np.delete(x,i,0)
        r=r[:,None,:]+L*(shifts[None]-np.rint(r[:,None,:]/L))
        dist=np.linalg.norm(r,axis=-1)
        t=np.clip((rc-dist)/h,0.,1.);v=(dist/a)**2
        b=r/dist[:,:,None]
        q=v**3*np.exp(3-3*v)*t**3*(10-15*t+6*t*t)
        w=q.sum(1);u=(b*q[:,:,None]).sum(1)
        T=((b[:,:,:,None]*b[:,:,None,:]-np.eye(d)/d)*q[:,:,None,None]).sum(1)*np.sqrt(d/(d-1))
        s=np.where((np.delete(np.arange(n),i)<n//2)==(i<n//2),1.,-1.)
        for j,k,l in permutations(range(n-1),3):
            f=w[l]*np.array([w[j]*w[k],u[j]@u[k],(T[j]*T[k]).sum()])
            out[:3]+=f;out[3:6]+=f*s[j]*s[k]*s[l];out[6]+=f[1]*s[l];out[10:12]+=f[1:]*s[j]*s[k]
            for t in set(range(n-1))-{j,k,l}:out[7:9]+=f[:2]*w[t]
        out[9]+=((u*u).sum(1)*(w.sum()-2*w)).sum()
        out[12]+=(w*w*(w.sum()-2*w)).sum()
    return out

def run():
    tests={}
    for d in (2,3):
        for label,win in [('old',old),('tight',narrow(d))]:
            n=8;L=3.89;x=np.random.default_rng(51+d).uniform(0,L,(n,d))
            f=lambda p:feat(p.reshape(-1,n*d),d,win,L)
            y=f(x)[0];h=2.e-5;dx=h*np.eye(n*d)
            err=max(abs(y[:,0]-brute(x,L,win)))
            grad=np.max(abs((f(x.ravel()+dx)[:,:,0]-f(x.ravel()-dx)[:,:,0]).T/(2*h)-y[:,1:]))
            com=np.max(abs(y[:,1:].reshape(13,n,d).sum(1)))
            assert err<1.e-9 and grad<2.e-5 and com<1.e-9,(err,grad,com)
            tests[str(d)+label]=dict(value=err,grad=grad,com=com)
    print(tests)
    (dest/'checks.json').write_text(json.dumps(tests,indent=1))
if __name__=='__main__':run()
