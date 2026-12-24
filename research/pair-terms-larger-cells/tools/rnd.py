# share of uniform random starts that stay trapped: python rnd.py N FILE[@avg]...
import sys;sys.path.insert(0,'/home/user/pm4/train');from shared import *
n=int(sys.argv[1])
for f in sys.argv[2:]:
    T=time.time();s,p=load(f);c=make_cfg(**json.loads(str(s['cfg'])));E=Engine(c,p);cap2=25*(5/c.rs)**1.55;L=c.L*c.rs;mc=float(s['mc']);r=np.random.default_rng(int(os.environ.get('SEED','77')))
    ref=E.value(p,s['x'][:2048]);x=r.uniform(size=(n,2*c.n))*L
    for i,(a,k) in enumerate([(.02,30),(.1,30),(.4,30),(1,50)]):x,ac=E.sample(p,x,a*mc,k,cap2,i+9)
    l=E.value(p,x);b=l<ref.mean()-9*ref.std();e=E.energy(p,x[b][:64])[0]/c.n*1e6 if b.any() else []
    print(f,'trapped',b.sum(),'of',n,'log psi below ordinary by',np.round(ref.mean()-l[b][:12]),'energies',np.round(e[:8]),'t %.0f'%(time.time()-T),flush=True)
    if b.any():np.savez('trap_'+f.replace('/','_').replace('@avg','')+'.npz',x=x[b])
