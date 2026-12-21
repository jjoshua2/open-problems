"""Real-space orientational correlation of nonoverlapping six-neighbor disks."""
from exterior import *
labels=['short','middle','far','outer','fraction','total']
def calc(x):
    n=x.shape[1];L=np.sqrt(n*np.pi)
    r2,rad,H,A,res,eligible=probabilities(x,axes=True)
    r=np.sqrt(r2);ok=r>rad[:,:,None]+rad[:,None,:]
    both=eligible[:,:,None]&eligible[:,None,:]
    def dot(x,y):return x.real[:,:,None]*y.real[:,None,:]+x.imag[:,:,None]*y.imag[:,None,:]
    arms=dot(A,A);hexes=dot(H,H);score=dot(res,A)
    v=np.stack([np.ones_like(r),hexes,both,arms,score],-1).reshape(len(x),n*n,5)
    out=[]
    for bin in [r<5.5,(r>=5.5)&(r<6.6),(r>=6.6)&(r<.5*L),r>=6.6,(r>=.4*L)&(r<.5*L),r>0]:
        out.append(((bin&ok).reshape(len(x),1,-1)@v)[:,0])
    same=np.stack([np.full(len(x),n),np.sum(abs(H)**2,1),eligible.sum(1),np.sum(abs(A)**2,1),np.sum((res*A.conj()).real,1)],1)
    out.append(same)
    return np.stack(out,1)
def measure(tag):
    if tag=='star74':
        y=np.load(cache/'star74.npy');h=y.shape[:2];x=y[:,:,7:].reshape(-1,148)
    else:
        x,e,*_=coords(tag);h=e.shape
    n=x.shape[1]//2
    x=x.reshape(-1,n,2)
    z=np.vstack([calc(x[i:i+56]) for i in range(0,len(x),56)]).reshape(*h,len(labels)+1,5)
    def est(z):
        c=z.sum(1);v=np.concatenate([c.sum(0)[None],c.sum(0)[None]-c])
        ans={}
        for nm,a in zip(labels+['site'],v.transpose(1,0,2)):
            if a[:,2].min()<=0:continue
            ans[nm]=dict(count=int(a[0,0]),eligible=int(a[0,2]),hex=jk(a[:,1]/a[:,0]),axis=jk(a[:,3]/a[:,2]),excess=jk(a[:,4]/a[:,2]))
        return ans
    ans=est(z)
    print(tag,[(k,np.round([v['hex'],v['axis'],v['excess']],5).tolist()) for k,v in ans.items() if k in ['outer','total','site']],flush=True)
    ans['time']=[est(y) for y in np.split(z,2,1)]
    (dest/('distance'+tag+'.json')).write_text(json.dumps(ans,indent=1))
if __name__=='__main__':
    for tag in sys.argv[1:]:measure(tag)
