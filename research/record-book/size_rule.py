"""Lattice models: smallest room that makes the listed upper bounds of one coupling lie on a common size law.
Periodic magnets: e(N) = e_inf - c/N^1.5 (c>=0, spin waves). Doped Hubbard: e = e_inf + lam*(T0-t0), lam between 0 and 1. Open edges: e = e_inf + a/L + b/L^2, a>=0."""
import sys
from audit2 import *
from hub_shell import T0,bulk
import re
def best(i):
    I=INF[i]; r0=byid[i][0]; N=r0['N']
    b=I['ex'] or I['va']; o=ours_total(i) if (I['va'] or I['ub']) else None
    if b is None and not o: return None
    E,s,src=(b['E'],b['s'] or 0,'exact' if I['ex'] else b['method']) if b else (1e99,0,'')
    if o and o[0]<E: E,s,src=o[0],o[1],'ours'
    return E/N,s/N,src
def fitline(X,y,lo,hi):
    """min sum slack: y - X c >= 0"""
    n,k=X.shape; r=linprog(-X.sum(0),A_ub=X,b_ub=y,bounds=list(zip(lo,hi))); return r.x
G=collections.defaultdict(list)
for i,rr in byid.items():
    r0=rr[0]; m=r0['model']; p=r0['params'] or {}; b=None
    if m in('J1J2','Heisenberg','ShastrySutherland','TFIsing') and r0['bc'] in('P','O') and 'chain' not in r0['lattice']:
        lat=re.sub(r'-\d.*','',r0['lattice']); G[(m if m!='Heisenberg' or lat not in('square','triangular') else 'J1J2',lat,r0['bc'],p.get('J2',p.get('J',p.get('h',0.0))))].append(i)
    if m=='Hubbard' and r0['bc']=='P' and r0['lattice']!='chain' and p.get('V1') is None and p['U']>0: G[(m,'cells','P',(p['U'],p.get('t2') or 0,None))].append(i)
def dims(r0):
    l=r0['lattice']; N=r0['N']; q=re.search(r'(\d+)x(\d+)',l)
    if q: return int(q[1]),int(q[2])
    L=round(math.sqrt(N)); return (L,L) if L*L==N else None
if __name__=='__main__':
    for k in sorted(G,key=str):
        m,lat,bc,c=k; pts=[]
        for i in G[k]:
            r0=byid[i][0]; N=r0['N']; b=best(i)
            if b is None: continue
            f=0.25 if m in('J1J2','Heisenberg','ShastrySutherland') else 1
            if m=='Hubbard':
                nf=r0['params'].get('Nf'); 
                if not isinstance(nf,(int,float)): continue
                d=dims(r0)
                if d is None or min(d)<6: continue
                pts.append((round(2*nf/N,4),N,b[0],b[2],i,T0(*d,int(nf),int(nf),t2=r0['params'].get('t2') or 0)[0]-bulk(2*nf/N,r0['params'].get('t2') or 0,600)))
            else: 
                if (bc=='P' and N>=64) or (bc=='O' and N>=64): pts.append((0,N,b[0]*f,b[2],i,None))
        for n in sorted({p[0] for p in pts}):
            P1=sorted([p for p in pts if p[0]==n],key=lambda p:p[1])
            if len(P1)<3: continue
            y=np.array([p[2] for p in P1]); N=np.array([p[1] for p in P1],float)
            if m=='Hubbard': 
                x=np.array([p[5] for p in P1]); X=np.array([np.ones(len(y)),x]).T; co=fitline(X,y,(-5,0),(5,1))
            elif bc=='P': X=np.array([np.ones(len(y)),-N**-1.5]).T; co=fitline(X,y,(-5,0),(5,None))
            else: X=np.array([np.ones(len(y)),N**-.5,1/N]).T; co=fitline(X,y,(-5,0,None),(5,None,None))
            if co is None: continue
            sl=y-X@co
            print(k,'n=%s'%n if n else '','coefficients',np.round(co,4))
            for p,s in zip(P1,sl): print('     N %-5d e %.6f  room >= %.5f = %.2f%%  %-14s %s'%(p[1],p[2],s,100*s/abs(p[2]),p[3],p[4]))
