# SPDX-License-Identifier: Apache-2.0
"""Finite-shell substitutions. All changes are smooth and leave the real-space cusp alone."""
from star_score import *
def changes(n,tri,r):
    _,q,O,M=shells(n,tri)
    def difference(r,k,d):
        u,eta,p,*_=shape(n,tri,r)
        B=fourier(u,q)+n*p[np.argmax(M,axis=0)]
        R=-.5*(np.sqrt(O**-2+8*r/q**3)-1/O)
        return R*(1-k*q*q/(d+q*q))-B
    return dict(third=difference(r,.333,4),half=difference(r,.5,4),
                cusp=difference(r,2/3,4),fermi=difference(r,2/3,8),
                carried=np.sqrt(r/30)*difference(30,2/3,8))
def newarms(n,tri,r):
    m,b=vectors(n,tri,r)['s8_8']
    out={'ref':(m,b)}
    for key,v in changes(n,tri,r).items():
        a=b.copy()
        a[12:]=v
        out[key]=(m,a)
    return out
def generate_charge(name):
    n,tri,r,z=fetch(name)
    t=newarms(n,tri,r)
    save(root/(name+'_stress.json'),stress(name,t))
    a=bank(name,8)[:4]
    np.savez_compressed(root/(name+'_charge.npz'),**{k:cost(*a,b) for k,(m,b) in t.items()})
def score_charge(name):
    n,tri,r,z=fetch(name)
    Q=dict(np.load(root/(name+'_charge.npz')))
    np.testing.assert_allclose(Q['ref'],np.load(root/(name+'_arms.npz'))['s8_8'],rtol=0,atol=1e-8)
    p=read(name+'_stress')
    ok=safety(name)['ok'] and p['ref']<0
    gains={k:compare([Q['ref'],Q[k]],{0:1,1:-1},ok and p[k]<0) for k in Q if k!='ref'}
    for k,d in gains.items():print(name,k,np.round(d['value'],3),d['admit'],flush=True)
    return dict(changes=changes(n,tri,r),arms={k:describe(a) for k,a in Q.items()},gains=gains)
if __name__=='__main__':
    for name in read(sys.argv[1]):
        generate_charge(name)
        save(root/(name+'_charge.json'),score_charge(name))
