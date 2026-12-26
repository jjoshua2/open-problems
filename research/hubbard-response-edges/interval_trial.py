"""Search for small integer Rayleigh witnesses for affine upper bounds."""
import numpy as np
from fractions import Fraction as F
from interval import A,B,EA,EB
from ferro import matrices,parts,low
from analyze import save

def upper(M,W,d,k):
    v=np.rint(low(M,W,d,float(k))[1][:,0]*2**34).astype(np.int64)
    assert max(abs(v))<2**35 and np.asarray(abs(M).sum(axis=1)).max()<2**20
    norm=sum(int(a)**2*int(w) for a,w in zip(v,W))
    slope=sum(int(a)**2*int(w)*int(z) for a,w,z in zip(v,W,d))
    kin=sum(int(a)*int(b) for a,b in zip(v,M@v))
    assert norm>0
    return F(kin,10*norm),F(slope,norm),v

def trial():
    if not __debug__:raise RuntimeError('Assertions are required')
    m,T,D,f=matrices()
    cases={0:[(2,(0,F(-66,5)),(3,F(-12))),
              (4,(3,F(-12)),(5,F(-23,2))),
              (A,(3,F(-12)),(A,EA)),(A,(B,F(-11635,1000)))],
           6:[(6,(5,F(-23,2)),(7,F(-113,10))),
              (B,(B,EB),(7,F(-113,10))),(B,(A,F(-11635,1000))),
              (9,(9,F(-113,10)))]}
    out=[]
    for i,sig,R,ids,M,W,d,z in parts(m,T,D,f):
        if i not in cases:continue
        tab={}; cache={}
        for k,*endpoints in cases[i]:
            if k not in cache:cache[k]=upper(M,W,d,k)
            t,s,v=cache[k]
            tab['U'+str(k).replace('/','_')]=v
            for u,e in endpoints:
                value=t+u*s
                print(i,k,u,float(value),float(e),float(e-value),flush=True)
                assert value<e
                out.append(dict(block=i,training_U=k,check_U=u,ceiling=e,kinetic=t,doublons=s,margin=e-value))
        save(f'interval_{i}.csv',[dict(leader=leader,**{k:int(v[j]) for k,v in tab.items()}) for j,leader in enumerate(ids)])
    assert len(out)==13
    save('interval_trials.csv',out)
    lower=(F(-113,10)+F(11635,1000))/(7-B)
    upperbound=(F(-11635,1000)+F(47,4))/(A-4)
    assert A<B and lower>upperbound
    print('S0 minimum slope',float(lower),'S2 maximum slope',float(upperbound))

if __name__=='__main__':trial()
