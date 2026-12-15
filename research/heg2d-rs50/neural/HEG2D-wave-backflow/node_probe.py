# SPDX-License-Identifier: Apache-2.0
"""Locate nodes by a continuous same-spin exchange, then test common points for sign reversal."""
from flow_check import *
def probe(s,b):
    x=np.load(folder/f'prep{s}.npz')['x'][::150].copy()
    i,jj=np.triu_indices(13,1)
    d=x[:,i]-x[:,jj]
    d-=np.rint(d)
    ix=((d*d).sum(-1)).argmin(1)
    rows=np.arange(len(x))
    left,right=i[ix],jj[ix]
    r=.5*d[rows,ix]
    center=x[rows,left]-r
    tangent=np.stack([-r[:,1],r[:,0]],1)
    def path(f):
        p=x.copy()
        shift=r*np.cos(np.pi*f[:,None])+tangent*np.sin(np.pi*f[:,None])
        p[rows,left]=center+shift
        p[rows,right]=center-shift
        return p
    w=dict(np.load(folder/f'states/full_{b}.npz'))
    def sign(fn,p):
        sig,lv=fn(w,j.asarray(p.reshape(-1,52)*L))
        return np.asarray(sig),np.asarray(lv)
    lo=np.zeros(len(x));hi=lo+1.
    start,_=sign(old,path(lo))
    np.testing.assert_array_equal(sign(old,path(hi))[0],-start)
    for _ in range(36):
        mid=(lo+hi)/2
        a=sign(old,path(mid))[0]
        lo,hi=np.where(a==start,mid,lo),np.where(a==start,hi,mid)
    root=path((lo+hi)/2)
    dummy=np.zeros((len(x),52))
    mapped=maps(root,dummy,dummy,w['triad_flow'])[0]
    sample=(root+mapped)/2
    o,l1=sign(old,sample)
    n,l2=sign(new,sample)
    ok=(o*n==-1)&np.isfinite(l1)&np.isfinite(l2)
    assert ok.any()
    np.savez(folder/f'probe{s}.npz',left=left,right=right,lo=lo,hi=hi,midpoints=sample,old=o,new=n,old_log=l1,new_log=l2)
    return dict(seed=s,base=b,total=len(x),different=int(ok.sum()),median_gap=float(np.median(abs(l1[ok]-l2[ok]))))
if __name__=='__main__':
    ans=[probe(s,b) for s,b in [(642891,310052),(642892,685120)]]
    print(ans)
    (folder/'nodes.json').write_text(json.dumps(ans,indent=2))
