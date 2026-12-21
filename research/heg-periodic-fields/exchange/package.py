from directrun import *
import patch
def export():
    z=dict(reference={'2':read('predictbf64_30')['pure']['step'],'3':read('predictfollow90')['pure']['step']},square={})
    for path in sorted(out.glob('*bare*.json')):
        if path.stem.startswith(('check','dip','soft','frozen')):
            spec=read(path.stem);y,d,n,t,r=info(spec['tag'])
            base=json.load(open('stiffness/data/'+spec['tag']+'.json'))['params']
            z['square'][path.stem]=dict(n=n,rs=r,base=base,patch=spec['patch'])
    Path('exchange/portable.json').write_text(json.dumps(z,indent=1))
    return z
def main():
    z=export();table={}
    for key,spec in z['square'].items():
        y=np.load(cache/(key+'.npy'),mmap_mode='r')
        n=spec['n'];r=spec['rs'];f=patch.make_square(key)
        a=y[:,::128].reshape(-1,2*n+7)
        X=a[:,7:].reshape(-1,n,2)*r
        v=np.array([f(x) for x in X])
        error=max(abs(v[:,1]-a[:,0]));assert np.all(v[:,0]==a[:,1])
        x=X[0].copy();x[[0,1]]=x[[1,0]];assert f(x)[0]==-v[0,0]
        x[0,0]+=np.sqrt(n*np.pi)*r;delta=abs(f(x)[1]-v[0,1])
        # Compression about the origin in a centered simulation cell.
        y=np.load(cache/(key+'.npy'),mmap_mode='r')
        stress={}
        for scale in [.45,.6,.75,.85]:
            changes=np.array([f(x*scale)[1]-q[1] for x,q in zip(X,v)])
            stress[scale]=[changes.mean(),changes.max()]
        print(key,len(a),error,delta,stress[.85],flush=True)
        assert max(error,delta)<1e-6
        table[key]=dict(log=error,period=delta,count=len(a),compression=stress)
    for key in ('dipbf64_30','dipcrystal64_30','dipfollow90','dipcrystal54_90','frozenfollow75','frozenbf64_34'):
        spec=read(key);y,d,n,t,r=info(spec['tag']);p=np.array(spec['patch'])
        x=y[:,:3,7:].reshape(-1,n,d);v=calc(x,d,n,t)[:,np.r_[0:10,20:30],0]@p[:20]+p[20]
        a=v/p[-2];u=a/np.hypot(1,a);ref=p[-2]*(np.arcsinh(a)+u**3/6+.175*u**5*(p[-1]>=2))
        error=np.max(abs([patch.log_patch(np,X,p,t) for X in x]-ref))
        assert error<1e-7
        table[key]=dict(log=error)
    dump('parity',table)
if __name__=='__main__':main()
