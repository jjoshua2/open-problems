"""Bounded bridge with each endpoint supplying half the mixture. Refit normalization in every delete."""
from coupled import *
def combine(banks):
    # l = log(abs(joint / alternating)), s relative sign
    center=np.mean(banks[0][2])
    def mean(v,i,drop):
        z=v.mean(-1)
        if i==drop[0]:return (z.sum()-z[drop[1]])/(len(z)-1)
        return z.mean()
    def run(drop=(-1,-1)):
        def avg(v):return sum(mean(w,i,drop) for i,w in enumerate(v))*.5
        c=brentq(lambda c:avg([expit(2*l-c) for l,s,a,b in banks])-.5,-2000,2000)
        W=[expit(2*l-c) for l,s,a,b in banks];P=[expit(-2*l+c) for l,s,a,b in banks]
        S=[s*np.sqrt(w*p) for w,p,(_,s,a,b) in zip(W,P,banks)]
        E0=2*avg([p*(a-center) for p,(l,s,a,b) in zip(P,banks)])
        E1=2*avg([w*(b-center) for w,(l,s,a,b) in zip(W,banks)])
        ov=2*avg(S);K=avg([z*(a+b-2*center) for z,(l,s,a,b) in zip(S,banks)])
        def save(t):
            f=1-t;return E0-(f*f*E0+t*t*E1+2*f*t*K)/(f*f+t*t+2*t*f*ov)
        return np.r_[E0-E1,save(.5),save(.25),ov,4*avg([w*p for w,p in zip(W,P)]),K-.5*(E0+E1)*ov,c]
    q=run();var=0.
    for i,t in enumerate(banks):
        n=len(t[0]);var+=np.var([run((i,j)) for j in range(n)],axis=0)*(n-1)
    return dict(zip(['vsAlt','half','quarter','overlap','mix','offdiag','logNorm'],np.c_[q,np.sqrt(var)].tolist()))
def bridge(id):
    m=Parent(id);probe(m)
    p=np.array(getj('steps'+id)[-1]['params']);q=m.alt
    step=2 if m.n<=64 else (3 if m.n==74 else 4)
    a=bank('f'+id)[:,::step];b=bank('j2'+id)[:,::step]
    u,s,e=m.evalenergy(p,a)
    v,t,f=m.evalenergy(q,b)
    rows=[(u-a[:,:,0],s*a[:,:,1],a[:,:,5],e),(b[:,:,0]-v,t*b[:,:,1],f,b[:,:,5])]
    z=combine(rows);z['stride']=step
    z['firstHalf']=combine([tuple(c[:len(c)//2] for c in r) for r in rows])
    z['secondHalf']=combine([tuple(c[len(c)//2:] for c in r) for r in rows])
    store('bridge'+id,z);print(id,z['vsAlt'],z['half'],z['overlap'],flush=True)
if __name__=='__main__':
    for id in sys.argv[1:]:
        while not all((J/(k+id+'.json')).exists() for k in ('f','j2')):time.sleep(1)
        bridge(id)
