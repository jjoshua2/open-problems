"""New 128-particle commensurate cell. Sample wavefunction observables, with no energy calculation."""
from forecast128 import *
from start import result,cache
import ctypes as ct, subprocess,time
from twists import lib
def build():
    env={};exec(Path('joint/large.py').read_text().rsplit('subprocess.run(cmd',1)[0],env)
    s=env['src'].replace('M=60,N=120,H=240','M=64,N=128,H=256')
    s=s.replace('n==120','n==128').replace('[240]','[256]').replace('spin*120','spin*128').replace('site[60]','site[64]').replace('site+61','site+65')
    ix=s.index('inline void wrap120');end=s.index('}',ix)+1
    # Any vector in a non-central fractional image is outside the longest radial cutoff.
    inv=np.linalg.inv(L)
    assert np.min(1/np.linalg.norm(inv,axis=0))>2*7.58
    s=s[:ix]+f'''inline void wrap120(double*v){{
      double i=nearbyint(v[0]*({inv[0,0]})+v[1]*({inv[1,0]}));
      double j=nearbyint(v[0]*({inv[0,1]})+v[1]*({inv[1,1]}));
      v[0]-=i*({L[0,0]})+j*({L[1,0]});v[1]-=i*({L[0,1]})+j*({L[1,1]});
    }}'''+s[end:]
    assert '240' not in s[s.index('constexpr int M=64'):]
    subprocess.run(env['cmd'].replace('joint/large.so','lowq/tri128.so').split(),input=s,text=True,check=True)
def sample(j):
    tic=time.time();cfg=json.load(open('lowq/data/forecast128.json'));t=twists[j];seed=cfg['seed'][j]
    ch,m,burn,thin=cfg['spec'];r=32;n=N
    fn=ct.CDLL('./lowq/tri128.so').fermion;fn.argtypes=lib.fermion.argtypes;fn.restype=None
    co=np.array(result('altinterpfluid64_32')[-1]['params']);co[[39,72]]*=n/64
    P=co[:-16].copy();F=(occupy(t)+np.array(t)*.5)@B
    half=F[(F[:,0]>1.e-9)|((abs(F[:,0])<=1.e-9)&(F[:,1]>0))]
    assert len(half)==32
    site=np.r_[half.ravel(),json.load(open('return/weights.json'))['74_20']['base'][-1]/20,co[-16:]]
    def ev(x,seed=0):
        x=np.ascontiguousarray(x.reshape(-1,n*2));y=np.empty((len(x),m,7+n*2) if seed else (len(x),3+n*2))
        fn(2,n,r,P.ctypes.data,site.ctypes.data,seed,len(x),burn,m,thin,.149,x.ctypes.data,y.ctypes.data,None)
        assert np.isfinite(y).all();return y
    k=sp.grid@np.linalg.inv(U);sites=sp.grid[np.all((k>=-1.e-8)&(k<1-1.e-8),axis=1)]@a
    assert len(sites)==n
    rng=np.random.default_rng(seed);x=rng.random((ch,n,2))@L
    for i in range(1,ch,2):x[i]=rng.permutation(sites)+.27*rng.normal(size=(n,2))
    h=x[1].ravel();v=ev(h)[0];eps=1.e-5;dx=eps*np.eye(2*n)
    A,D=np.split(ev(np.r_[h+dx,h-dx]),2)
    err=max(abs((A[:,0]-D[:,0])/(2*eps)-v[3:]))/(1+max(abs(v[3:])))
    assert err<2.e-4,err
    for l in (0,1):
        u=x[1].copy();u[2]+=L[l];test=ev(u)[0]
        assert abs(v[0]-test[0])<1.e-7 and v[2]==test[2]*(-1)**t[l]
    print('checked',j,err,flush=True)
    y=ev(x,seed);np.save(cache/('tri128_'+str(j)),y)
    out=dict(twist=t,seed=seed,acceptance=y[:,-1,6].mean(),fd=err,seconds=time.time()-tic)
    print(out,flush=True);Path('lowq/data/run128_'+str(j)+'.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':
    build()
    for j in [0,1]:sample(j)
