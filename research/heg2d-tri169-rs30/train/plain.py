"""random starts under plain Gaussian moves of all electrons, as in the official sampler: how many stay stuck?  plain.py train.npz"""
import sys; sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from vmc import *
s=dict(np.load(sys.argv[1],allow_pickle=True)); c=make_cfg(**json.loads(str(s['cfg'])))
p={k[2:]:np.asarray(v,float) for k,v in s.items() if k.startswith('p_')}; p=unflat(s['avg'],p,[str(k) for k in s['keys']])
E=Engine(c,p); rng=np.random.default_rng(3); n=int(sys.argv[2]) if len(sys.argv)>2 else 1024
x=spread(c,rng.uniform(size=(n,c.n,2))).reshape(n,-1); l=E.value(p,x); step=0.1*c.rs; T=time.time(); acc=[]
ref=np.median(E.value(p,s['x'][:512])); i=0
while time.time()-T<float(sys.argv[3] if len(sys.argv)>3 else 55):
    y=x+step*rng.normal(size=x.shape); k=E.value(p,y); a=np.log(rng.uniform(size=n))<2*(k-l); x[a],l[a]=y[a],k[a]; acc.append(a.mean()); i+=1
    if i%50==0: step*=np.exp(np.mean(acc[-50:])-.25)
    if i%1000==0 or i in(200,500): print(i,'moves, step %.3f rs, log psi - usual: median %.1f, below -20: %d, below -40: %d, t %.0f'%(step/c.rs,np.median(l)-ref,(l<ref-20).sum(),(l<ref-40).sum(),time.time()-T),flush=True)
print(i,'moves; end: below -20: %d, below -40: %d of %d'%((l<ref-20).sum(),(l<ref-40).sum(),n))
