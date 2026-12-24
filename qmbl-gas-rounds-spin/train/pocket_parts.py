# what holds a walker in a pocket: parts of ln psi with groups of numbers set to zero, pocket walkers against the rest
import sys; sys.path.insert(0,'.'); from train import *
s,i,p=load(sys.argv[1]); x=s['x']; E=Engine(i,p,'double'); n=E.n; e=E.energy(p,x)[0]/n*1e6; m=np.median(e); w=10*np.median(abs(e-m)); o=abs(e-m)>w; r=np.where(~o)[0][:64]; o=np.where(o)[0]; X=np.concatenate([x[o],x[r]]); k=len(o)
f=E.run(p,X,0)[0]
print(e[o].round());
for g in ('u0 u1','c','cs','H0','V0','W0','H1','V1','W1','cq','e0','E0','B0','C0','A0','L0','e1','E1','B1','C1','A1','L1','b bs'):
    q=dict(p); [q.__setitem__(a,0*p[a]) for a in g.split()]; d=f-E.run(q,X,0)[0]; print('%-6s rest %7.2f sd %5.2f   pocket minus rest, in sd:'%(g,d[k:].mean(),d[k:].std()),((d[:k]-d[k:].mean())/(d[k:].std()+1e-9)).round(1)[:12])
print('cq',p['cq'].round(2).tolist())
y=x[o]; 
for t in range(4):
    e=E.energy(p,y)[0]/n*1e6; print('after',t*20,'moves: off',(abs(e-m)>w).sum(),'of',len(y),'low',(e<m-w).sum(),flush=True); y=E.sample(p,y,float(s['tau']),20,t)[0]
y=x[o]
for t in range(3):
    y=E.sample(p,y,float(s['tau'])/8,20,t,drift=0)[0]; e=E.energy(p,y)[0]/n*1e6; print('plain after',20*t+20,'off',(abs(e-m)>w).sum(),flush=True)
