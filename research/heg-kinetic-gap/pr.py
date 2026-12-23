"""The states of PRs 63 (113 e), 56 (114 e) and 55 (74 e). PR points at a folder with N/state.py and N/params.npz.
python pr.py check N            compare with the submitted JAX code, and derivatives with differences
python pr.py run N SEED CHAINS BURN COUNT THIN GUIDE(0 or 1)
"""
from stats import *
from scipy.special import erfc
pr=Path(os.environ['PR'])
lt=ct.CDLL(str(heg/'transport.so'))
head=[I,I,R,P,R,R,I,P,R]
lt.probe.argtypes=head+[I,I,I]+[P]*4;lt.probe.restype=None
lt.transport.argtypes=head+[I]*6+[R,R,I]+[P]*3;lt.transport.restype=None
class PR:
    def __init__(self,n):
        self.n=n;self.h=2*n;self.u=n if n%2 else n//2;rs=10.;self.r=rs
        z=np.load(pr/str(n)/'params.npz')
        assert not np.any(z['ps']) and not np.any(z['w'])
        self.p=np.concatenate([z[k] for k in ('u_par','u_anti','eta_par','eta_anti')]+[z['p'],[z['cutoff']]]).astype(float)
        L=self.L=rs*np.sqrt(np.pi*n);self.K=5e5/n/rs**2
        t=self.t=np.pi*26*50**2/(2*5382.305237705831)*(rs/50)**1.5;self.s=1.5*t
        w={}
        for a in range(33):
            for b in range(-32,33):
                if not(a or b>0):continue
                g=2*np.pi*np.hypot(a,b)/L;q=(g*rs)**2
                f=-self.s*2*np.pi/(L*L*g)*erfc(2*np.sqrt(t)*g)*np.exp(-q/4)*(q/4 if n==113 else q/4-q*q/48)
                if abs(f)>1e-17:w[a,b]=f
        for a in range(8):
            for b in range(-7,8):
                if a or b>0:
                    k=np.hypot(a,b);f=-1.5*t/L*erfc(np.pi*k/3.5)/k
                    if abs(f)>1e-17:w[a,b]=w.get((a,b),0)+f
        self.modes=np.array([(a,b,f) for (a,b),f in w.items()])
        self.args=[n,self.u,rs,self.p.ctypes.data,t,self.s,len(self.modes),self.modes.ctypes.data,REF[n]]
    def probe(self,x,dirs=0,seed=1):
        x=np.ascontiguousarray(x,dtype=float).reshape(-1,self.h);m=len(x)
        rec=np.empty((m,9));y=np.empty((m,self.h));G=np.empty((m,self.h))
        lt.probe(*self.args,dirs,seed,m,x.ctypes.data,rec.ctypes.data,y.ctypes.data,G.ctypes.data)
        return rec,y,G
    def sample(self,seed,x,burn,count,thin,guide,moves=None,s1=.6,dirs=1):
        x=np.array(x,dtype=float,order='C');rec=np.empty((len(x),count,9));st=np.empty((len(x),2))
        lt.transport(*self.args,seed,len(x),burn,count,thin,moves or self.n//2,s1,guide,dirs,x.ctypes.data,rec.ctypes.data,st.ctypes.data)
        return x,rec,st
    def start(self,seed,chains,burn):
        c=Cell(self.n,joint=False);assert np.array_equal(c.g.p,self.p)
        return equil(c,chains,seed,burn)/c.L
def check(n):
    import importlib.util,jax
    jax.config.update('jax_enable_x64',True)
    s=importlib.util.spec_from_file_location('st',pr/str(n)/'state.py');m=importlib.util.module_from_spec(s);s.loader.exec_module(m)
    c=PR(n);u=c.u
    fn=jax.jit(m.build(dict(model='HEG2D',lattice='square',params=dict(N_up=u,N_dn=n-u,rs=10.))))
    z=dict(np.load(pr/str(n)/'params.npz'))
    x=c.start(5,4,20);rec,y,G=c.probe(x,dirs=400)
    sg,l=fn(z,y*c.L);print('log error',abs(np.array(l)-rec[:,0]).max(),'sign',np.array(sg)*rec[:,1],'logdet',rec[:,2],flush=True)
    # Gradient in y: central differences of the submitted code along 3 random directions.
    rng=np.random.default_rng(1);out=[]
    for i in range(2):
        for _ in range(3):
            d=rng.normal(size=c.h);d/=np.linalg.norm(d);h=1e-3
            q=y[i]*c.L+10*h*np.array([1,-1,2,-2])[:,None]*d
            v=np.array(fn(z,q)[1]);out.append([(8*(v[0]-v[1])-(v[2]-v[3]))/(12*h),G[i]@d])
    out=np.array(out);print('gradient error',abs(out[:,0]-out[:,1]).max(),'q',rec[:,3],flush=True)
    # Full Laplacian of the submitted code by differences of psi, versus the random-direction one.
    h=3e-3;e=np.eye(c.h);v0=np.array(fn(z,y[:1]*c.L)[1])[0];s0=np.array(sg)[0];tot=0
    for a in np.array_split(e,8):
        q=(y[0]*c.L)[None,None]+10*h*np.array([1,-1,2,-2])[:,None,None]*a[None]
        S,v=fn(z,q.reshape(-1,c.h));r=(np.array(S)*s0*np.exp(np.array(v)-v0)).reshape(4,-1)
        tot+=((16*(r[0]+r[1])-(r[2]+r[3])-30)/(12*h*h)).sum()
    print('trace, submitted code',tot,'random directions',rec[0,5],'inversion residual',rec[:,6].max(),flush=True)
    save(f'pr_check_{n}',dict(log_err=float(abs(np.array(l)-rec[:,0]).max()),grad_err=float(abs(out[:,0]-out[:,1]).max()),trace=[float(tot),float(rec[0,5])]))
def main(n,seed,chains,burn,count,thin,guide):
    c=PR(n);t=time.time();x=c.start(seed,chains,200)
    mu=c.K*np.median(c.probe(x)[0][:,3]);G=.2*mu if guide else 0.
    x,rec,st=c.sample(seed+3,x,burn,count,thin,G)
    np.savez(bank/f'pr{n}_{seed}.npz',rec=rec,c=G,x=x)
    print('pr',n,seed,rec.shape,'accept',st.mean(0),'min block accept',st[:,1].min(),'seconds',round(time.time()-t),flush=True)
    report(f'pr{n}_{seed}')
def report(name):
    z=np.load(bank/(name+'.npz'));rec=z['rec'];n=int(name[2:].split('_')[0]);K=5e5/n/100
    q=rec[...,3];tr=rec[...,5];G=float(z['c']);w=1/(G+K*q) if G>0 else np.ones_like(q)
    med=REF[n];y=np.clip((q/med-1.5)/1.5,0,1);phi=y*y*(3-2*y);dphi=6*y*(1-y)/(1.5*med)
    near=-K*(phi*(tr+q)+2*q*dphi*rec[...,8])
    a=dict(shape=q.shape,energy=ratio(w,rec[...,4]-K*tr),energy_grad=ratio(w,rec[...,4]+K*q),gap=ratio(w,-K*(tr+q)),q=ratio(w,q),q_median=float(np.median(q)),near=ratio(w,near),rest=ratio(w,-K*(tr+q)-near),tail={str(m):ratio(w,q>m*med) for m in cuts},gap_std=float(np.std(-K*(tr+q))),
        rhat_log=rh(rec[...,0]),rhat_energy=rh(rec[...,4]-K*tr),residual=float(rec[...,6].max()),detsign=float(rec[...,7].min()),logdet=ratio(w,rec[...,2]))
    save(name,a);print(name,a,flush=True)
if __name__=='__main__':
    if sys.argv[1]=='check':check(int(sys.argv[2]))
    else:main(*map(int,sys.argv[2:]))
