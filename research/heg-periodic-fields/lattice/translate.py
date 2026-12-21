"""Projection onto zero total momentum by common translations of all orbitals."""
from solve import *
def leave(v):
    a=v.reshape(len(v),-1).mean(1)
    return np.r_[a.mean(),(a.sum()-a)/(len(a)-1)]
def err(a):return [a[0],a[1:].std()*np.sqrt(len(a)-2)]
def get(s):
    rec=json.load(open(dest/(s.tag+'.json')))['steps']
    assert len(rec)==(7 if s.kind=='crystal' else 13) and rec[-1]['seed']>43000000
    return np.array(rec[-1]['params'])
def proj(s,p,y,seed):
    n,d=s.n,s.d;h=y.shape[:2];M=h[0]*h[1]
    x=y[:,:,7:].reshape(M,n,d);E=y[:,:,5];v=y[:,:,4].ravel()
    # Periods of common translations of the whole crystal, including determinant signs.
    L=s.L/s.m
    if d==2:
        if s.kind=="zigzag":L[1]=L[0]+2*L[1]
        if s.kind=="half":L[1]*=4
        if s.kind=="block":L[1]=L[0]+4*L[1]
        L[0]*=2
    inv=np.linalg.inv(L)
    rng=np.random.default_rng(seed)
    sigma=np.sqrt(2/(p[0]*n))
    # Wrapped normal plus a uniform component. Integrate shifts over one common-translation cell.
    z=rng.normal(size=(M,d))*sigma
    t=z@inv;t-=np.rint(t)
    mask=rng.random(M)<.03;t[mask]=rng.random((mask.sum(),d))-.5
    u=t@L
    density=np.zeros(M)
    for b in product(range(-2,3),repeat=d):
        density+=np.exp(-np.sum((u+np.asarray(b)@L)**2,1)/(2*sigma**2))
    density*=.97;density+=.03*(np.sqrt(2*np.pi)*sigma)**d/np.linalg.det(L)
    # Bridge the midpoint and both endpoints. This retains support at nodes of the midpoint.
    j=rng.choice([-1,0,1],M,p=[.04,.92,.04])
    q=[];K=5e5/n/s.r**2
    for b in [-1,0,1]:
        x1=x+(b-j[:,None])[:,None]*u[:,None,:]*.5
        a=s.evaluate(p,x1)[0]
        q.append(a)
    a,b,c=q
    den=np.logaddexp(np.log(.92)+2*b[:,0],np.log(.04)+np.logaddexp(2*a[:,0],2*c[:,0]))
    W=a[:,2]*c[:,2]*np.exp(a[:,0]+c[:,0]-den)/density
    def energy(row):return v-K*(row[:,1]+(row[:,3:]**2).sum(1))
    sam=np.stack([a,b,c])[j+1,np.arange(M)]
    assert abs(sam[:,0]-y[:,:,0].ravel()).max()<1e-7
    np.testing.assert_allclose(energy(sam),E.ravel(),atol=1e-6,rtol=0)
    cm=(K/n*np.sum(sam[:,3:].reshape(M,n,d).sum(1)**2,1)).reshape(h)
    e=.5*(energy(a)+energy(c))
    def av(z):return leave(z.reshape(h))
    trial=av(W*e)/av(W);gain=leave(E)-trial
    return dict(seed=seed,predicted=1e6*d*p[0]/(4*n*s.r**2),cm=stat(cm),energy=err(trial),gain=err(gain),deviation=err(gain-leave(cm)),
        norm=err(av(W)),ess=W.mean()**2/(W*W).mean(),negative=np.mean(W<0),peak=abs(W).max()/abs(W.mean()))
def main(tag):
    name,dim,r=tag.split('_');s=System(int(dim),int(r));p=get(s)
    key=s.tag if name=='original' else 'repeat'+s.tag
    seed=48000000+s.r*1000+s.d*1000000+(400000 if name=='original' else 0)
    if name=='original':y=np.load(cache/(s.tag+'.npy'))
    else:
        y=s.draw(p,seed,24,3600,1152,6)
        np.save(cache/key,y)
    ans=dict(draw=desc(y),peaks=s.peaks(y),projection=proj(s,p,y,seed+100))
    print(key,ans,flush=True);(dest/('translate'+key+'.json')).write_text(json.dumps(ans,indent=1))
if __name__=='__main__':
    for tag in sys.argv[1:]:main(tag)
