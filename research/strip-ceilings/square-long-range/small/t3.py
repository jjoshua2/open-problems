"""toy gates as a start for the infinite strips: small penalty picks the smallest gates"""
import sys; which=sys.argv[1]; pen=float(sys.argv[2]); sys.argv=['t1.py','2','4','','u1','200','p','tr']
exec(open('t1.py').read().split("first=torch.zeros(d)")[0])
import pickle
first=torch.zeros(d); first[0]=1.; rng=torch.Generator().manual_seed(1); s0=(first+.02*torch.randn(d,generator=rng))[keep]; xs=torch.cat([s0,s0])
lay=ansatz(which); np_=sum(l[2] for l in lay)
def f(x,reg=0.):
    a,b=strips(x); psi=torch.outer(a,b); i=2*m
    for kind,arg,k in lay:
        v=x[i:i+k]; i+=k; psi=plaq(psi,v,arg) if kind=='plaq' else T.long(psi,theta_matrix(T,v,arg))
    return T.energy(psi)/(2*h*L)+reg*(x[2*m:]**2).sum()
g=torch.Generator().manual_seed(3); x0=torch.cat([xs,.01*torch.randn(np_,generator=g)]); x,e,c=minimise(lambda x: f(x,pen),x0,250); e=float(f(x)); print(which,'loss with penalty',pen,(e-ex/(2*h*L))*2*h)
nm=even_gens(4)[1]; i=2*m; out={}
for kind,arg,k in lay:
    v=x[i:i+k]; i+=k
    if kind=='plaq': s=sorted(zip(v.tolist(),nm),key=lambda q:-abs(q[0])); print('plaq',arg,[(n.replace('J','Y'),round(a,3)) for a,n in s[:20]]); out[arg]=v
    else: print({q:round(float(a),3) for q,a in zip(arg,v)}); out['J']=dict(zip(arg,v.tolist()))
pickle.dump(out,open(f'toy_{which}_{pen:g}.pkl','wb'))
