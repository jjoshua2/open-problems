from vmc import *
def load(f): s=dict(np.load(f,allow_pickle=True));c=make_cfg(**json.loads(str(s['cfg'])));return c,{k[2:]:np.asarray(v) for k,v in s.items() if k.startswith('p_')},s
ca,pa,sa=load(sys.argv[1]);cb,pb,sb=load(sys.argv[2]);Ra=Runner(ca,sorted(pa));Rb=Runner(cb,sorted(pb));x=sa['x'];key=jax.random.PRNGKey(4242);S=[]
T=time.time();i=0
while time.time()-T<float(sys.argv[3]):
    key,k=jax.random.split(key);x,a=Ra.sample(pa,x,k,1.08,16)
    if i<2: i+=1;continue
    i+=1;la=np.asarray(Ra.lp(pa,Ra.sh(x))).ravel();lb=np.asarray(Rb.lp(pb,Rb.sh(x))).ravel();S.append((Ra.energy(pa,x),Rb.energy(pb,x),lb-la))
e,f,l=[np.concatenate([s[j] for s in S]) for j in range(3)];w=np.exp(2*(l-np.median(l)));w/=w.mean();N=len(e);u=1e6/58
Ea=e.mean();Eb=(w*f).mean();z=w*(f-Eb)-(e-Ea);nb=64;zz=np.array([q.mean() for q in np.array_split(z.reshape(-1,len(x)).mean(0) if 0 else z,nb)])
print('A %.2f +- %.2f  B reweighted %.2f +- %.2f  B-A %.2f +- %.2f  ESS %.3f n %d sdA %.4f sdB %.4f'%(Ea*u,e.std()/N**.5*u,Eb*u,(w*(f-Eb)).std()/N**.5*u,(Eb-Ea)*u,z.std()/N**.5*u,1/(w*w).mean(),N,e.std(),f.std()))
