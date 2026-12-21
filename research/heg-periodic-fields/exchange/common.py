import sys
sys.path.insert(0,'lattice')
from translate import *
from state import weights,lattice
out=Path('exchange/data')
def read(name):return json.loads((out/(name+'.json')).read_text())
def dump(name,q):(out/(name+'.json')).write_text(json.dumps(q,indent=1))
def get_model(d,r,name):
    base=name if name in ('crystal','half','zigzag','block') else 'crystal'
    s=System(d,r);p=weights(d,r,base)
    z,L,U=lattice(d,base);m=s.n//2
    # Use the same column ordering as the native lattice sample.
    idx=np.argmin(np.sum((z[:,None]-s.x)**2,axis=2),axis=1)
    assert np.max(abs(z-s.x[idx]))<1e-8
    if name in ('pair','along','square','row'):
        u=np.rint(s.x@np.linalg.inv(s.L)*s.m*2).astype(int)
        if d==2:
            key=u//2
            mask=key[:,1]==0
            if name=='pair':mask&=key[:,0]<2
            elif name=='along':mask=(key[:,0]+key[:,1]==0)|((key[:,0]==1)&(key[:,1]==7))
            elif name=='square':mask=key[:,1]<2;mask&=key[:,0]<2
        else:
            assert name=='pair'
            mask=np.max(u,1)<=1
        a=np.where(mask[:m])[0];b=m+np.where(mask[m:])[0]
        assert len(a)==len(b)>0
        idx[a],idx[b]=idx[b].copy(),idx[a].copy()
    s.site=s.x=s.x[idx].copy()
    s.B=s.B.reshape(s.n,s.d,-1)[idx].reshape(s.h,-1)
    s.tag=name+str(s.n)+'_'+str(r)
    return s,p
def bank(s):return np.load(cache/(s.tag+'.npy'),mmap_mode='r')
def new(args):
    for item in args:
        d,r,kind=item.split('_');d=int(d);r=int(r)
        seed=71000000+d*1000000+r*1000+['pair','along','square','row'].index(kind)*100
        s,p=get_model(d,r,kind)
        y=s.draw(p,seed,12,1800,512,6)
        np.save(cache/s.tag,y)
        dump(s.tag,dict(seed=seed,params=p.tolist(),stats=desc(y)))
        print(s.tag,desc(y)['E'],flush=True)
if __name__=='__main__':new(sys.argv[1:])
