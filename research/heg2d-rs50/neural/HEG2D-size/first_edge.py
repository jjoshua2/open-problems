# SPDX-License-Identifier: Apache-2.0
"""Do shell-edge matching and a constant contact offset generalize?"""
from first_balance import *
from scipy.special import j0
from state_capped import _closed_shell,_g_shells
def raw(n,r,up,u,c,k,m):
    shells=_g_shells(2*np.pi,m+1)
    g=np.stack([s[0] for s in shells])
    rad=np.linalg.norm(g,axis=1)
    q=rad*np.sqrt(4*np.pi/n)
    overlap=np.zeros(m+1)
    for size in [up,n-up]:
        if not size:continue
        K=_closed_shell(size,2*np.pi)
        occ=np.vstack([np.zeros((1,2)),K,-K])
        overlap+=(np.linalg.norm(occ[:,None,:]+g,axis=2)<=np.linalg.norm(K,axis=1).max()+1.e-8).sum(0)
    s0=1-overlap/n
    target=(1/s0-np.sqrt(s0**(-2)+8*r/q**3))/(2*n)
    x,w=np.polynomial.legendre.leggauss(128)
    t=(x+1)/2
    def radial(A):return np.polynomial.polynomial.polyval(t,A.T).mean(0)*(t-1)**3
    ph=np.pi*t[:,None]*rad
    pair=(np.pi/4*w*t*radial(u))@j0(ph)
    disp=(np.pi/8*w*t*t*radial(c))@j1(ph)
    return target,pair,n*k*disp**2
def old(path):
    n,_,up,_,r=path.parent.name.split('_')
    n,up,r=int(n),int(up),int(r)
    a=dict(np.load(path))
    length=r*np.sqrt(n*np.pi)/2
    u=[];c=[]
    for key,gamma in [('par',1/3),('anti',1.)][:1 if n==up else 2]:
        f=a['u_'+key]
        b=np.insert(f,1,(3*length**2*f[0]-gamma)/length**3)
        u.append(b*length**np.arange(3,len(b)+3))
        v=a['eta_'+key]
        c.append(v*length**np.arange(3,len(v)+3))
    return n,r,up,np.array(u),np.array(c),0.,a['p']
def evaluate(args):
    n,r,up,u,c,k,p=args
    target,pair,square=raw(n,r,up,u,c,k,len(p))
    base=target-pair-square
    preds=dict(plasma=(target-pair)[:-1],raw=base[:-1],constant=base[:-1]+.5/n,edge=base[:-1]-base[-1])
    return dict(reference=p,target=target,pair=pair,displacement=square,predictions=preds,
                offset=-base[-1],rms={k:np.mean((v-p)**2)**.5 for k,v in preds.items()})
def audit():
    out={}
    u,c,p,*_,k=params()
    out['source']=evaluate((26,50,13,u,c,k,p[:8]))
    np.testing.assert_allclose(out['source']['predictions']['constant'],balanced('shift')[2][:8],atol=1.e-10)
    for path in sorted(Path('../HEG2D-hierarchy/models').glob('*/params.npz')):
        out[path.parent.name]=evaluate(old(path))
    return out
if __name__=='__main__':
    a=audit()
    save('edge',a)
    for k,t in a.items():print(k,np.round(list(t['rms'].values()),5),round(t['offset'],5),t['reference'][:2])
