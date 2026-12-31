"""The error bounds, tested in single precision: every value of the proof code at 24 bits must lie within its bound of the value at 53 bits. rounding.py D"""
from common import *; import numpy as np, math
a,b=load(name='a'),load(name='b'); b.DT=np.float32; b.EPS=2.0**-24; b.growth.cache_clear(); D=int(sys.argv[1])
th,st,A,C=a.unpack(); s=a.Half(a.strip_hamiltonian(st,.03),28); s.start(A,C); s.middle(12)
for x in ((D//2,D//4,2),(D,D//2,2)): s.cycle(*x)
P=b.Proof(s.A,s.C,28,lambda *a:None); Q=a.Proof(P.A,P.C,28,lambda *a:None); print('states',s.size(16),'isometries %.1e %.1e'%(max(P.iso),max(Q.iso)),'types',{v.dtype for v in P.A[9].values()},flush=True)
def compare(name,x,y):
    r=[]; big=0.
    for p in y: d=abs(x.get(p,(0.,0.))[0]-y[p][0]); e=x.get(p,(0.,0.))[1]+y[p][1]; assert d<=e or (d==0),(name,p,x.get(p),y[p]); r.append(d/e if e else 0.); big=max(big,d)
    print(name,len(r),'values, largest error %.1e, largest bound %.1e, largest ratio %.2e, median ratio %.1e'%(big,max(v[1] for v in x.values()),max(r),np.median(r)),flush=True)
x,y=P.rows(),Q.rows(); print('rows %.6f %.6f difference %.1e bound %.1e'%(x[0],y[0],x[0]-y[0],x[1])); assert abs(x[0]-y[0])<=x[1]+y[1]
for k in (15,12,8,5): compare('trace %d'%k,{0:(float(sum(np.trace(v[:,0]) for v in P.R[k][a.O0][1].values())),float(P.R[k][a.O0][2][0]))},{0:(float(sum(np.trace(v[:,0]) for v in Q.R[k][a.O0][1].values())),0.)})
for c in ((0,1,2,3),(2,3,4,5),(4,5,6,7),(0,1,6,7)): compare('cluster %s'%(c,),P.cluster(c),Q.cluster(c))
v,w=P.vertical(),Q.vertical()
for c in v: compare('vertical %s'%(c,),v[c],w[c])
keep={}; po=b.orthogonal
def og(g): r=po(g); keep.setdefault('g',[]).append(r[0].a); return r
b.orthogonal=og; G=[a.gate(t) for t in th]; x=b.seam_energy(G,P); y=a.seam_energy(keep['g'],Q); print('seam %.6f %.6f difference %.1e bound %.1e, bound at double precision %.1e'%(x[0],y[0],x[0]-y[0],x[1],y[1])); assert abs(x[0]-y[0])<=x[1]+y[1]
# derivatives against finite differences
rng=np.random.default_rng(1); cl={c:Q.cluster(c) for c in ((0,1,2,3),(2,3,4,5),(4,5,6,7),(0,1,6,7))}; ve=Q.vertical(); dv={c:{p:rng.normal() for p in v} for c,v in {**cl,**ve}.items()}
class Moved:
    def __init__(S,t): S.t=t; S.memo={}
    def cluster(S,c): return {p:(v+S.t*dv[c][p],0.) for p,(v,_) in cl[c].items()}
    def vertical(S): return {c:{p:(v+S.t*dv[c][p],0.) for p,(v,_) in x.items()} for c,x in ve.items()}
t=1e-4; e0,_,g=a.seam_energy(G,Moved(0.)); up,dn=a.seam_energy(G,Moved(t))[0],a.seam_energy(G,Moved(-t))[0]; print('derivative along a random direction %.8f, from differences %.8f'%(sum(2*g[c][p]*dv[c][p]*(1 if len(c)==4 else 2) for c in g for p in g[c]),(up-dn)/(2*t)))
