# energy of states by their own sampling: python meas.py ROUNDS CFGFILE[:avg] ...   appends to meas.log
import sys;sys.path.insert(0,'/home/user/pm4/train');from vmc import *
from model import lift_table
for g in sys.argv[2:]:
    T=time.time();f,_,w=g.partition(':');s=dict(np.load(f,allow_pickle=True));c=make_cfg(**json.loads(str(s['cfg'])));p={k[2:]:np.asarray(v) for k,v in s.items() if k.startswith('p_')}
    if w=='avg':p=unflat(s['avg'],p,[str(k) for k in s['keys']])
    if w=='nolift':p['cl']=p['cl']*0
    R=Runner(c,sorted(p),Engine(c,p));x=s['x'];key=jax.random.PRNGKey(int(os.environ.get('SEED','5')));mc=float(s['mc']) if 'mc' in s else 2.2*(26/c.n)**.89*(c.rs/5)**1.55;B=[];V=[]
    key,k=jax.random.split(key);x,ac=R.sample(p,x,k,mc,40)
    for i in range(int(sys.argv[1])):
        key,k=jax.random.split(key);x,ac=R.sample(p,x,k,mc,12);e=R.energy(p,x)/c.n*1e6;m=np.median(e);d=abs(e-m)<bad_(c)/c.n*1e6;B.append(e[d].mean());V.append(e[d].std())
        if i%4==3 or i+1==int(sys.argv[1]):
            q=np.array(B);print(g,'n',i+1,'E %.2f +- %.2f'%(q.mean(),q.std(ddof=1)/len(q)**.5),'sd %.1f'%np.mean(V),'t %.0f'%(time.time()-T),flush=True)
