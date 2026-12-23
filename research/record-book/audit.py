"""Concavity audit with our own best energies merged in. Prints, for every group, the minimal excess (LP) that makes the upper bounds consistent."""
import sys
from concave import *
from ours import load_ours
from scipy.optimize import linprog
O=load_ours()
def best_point(i,sc,use_ours=True):
    I=INF[i]; r=I['ub']; E=sc*r['E']; s=sc*(r['s'] or 0); src=r['method']
    if use_ours and i in O and byid[i][0]['model'] in('HEG2D','HEG3D'):
        N=byid[i][0]['N']; e,se,_=O[i]; e*=1e-6*N; se*=1e-6*N
        if e<r['E']: E,s,src=sc*e,sc*se,'ours'
    return E,s,src
def lp(pts,k=3.0):
    """pts: sorted list (lam,E,s). minimal sum of excess x_j>=0 with E_j - x_j concave, allowing k-sigma statistical slack per triple."""
    n=len(pts); A=[];b=[]
    for a in range(n):
        for c in range(a+2,n):
            for m in range(a+1,c):
                w3=(pts[m][0]-pts[a][0])/(pts[c][0]-pts[a][0]); w1=1-w3
                D=w1*pts[a][1]+w3*pts[c][1]-pts[m][1]
                s=math.sqrt((w1*pts[a][2])**2+(w3*pts[c][2])**2+pts[m][2]**2)
                if D-k*s>0:
                    row=np.zeros(n); row[a]=-w1; row[c]=-w3; row[m]=1
                    A.append(row); b.append(-(D-0*s))
    if not A: return None
    r=linprog(np.ones(n),A_ub=np.array(A),b_ub=np.array(b),bounds=[(0,None)]*n)
    return r.x,len(A)
if __name__=='__main__':
    G=fam(); out=[]
    for k,L in G.items():
        d={}
        for lam,sc,i in L:
            E,s,src=best_point(i,sc)
            if lam not in d or E<d[lam][1]: d[lam]=(lam,E,s,i,src,sc)
        pts=[d[x] for x in sorted(d)]
        if len(pts)<3: continue
        r=lp(pts)
        if r is None: continue
        x,nv=r
        rel=max(x)/max(1e-12,abs(np.mean([p[1] for p in pts])))
        out.append((rel,k,pts,x,nv))
    for rel,k,pts,x,nv in sorted(out,key=lambda t:-t[0]):
        print(k,'triples',nv)
        for p,xx in zip(pts,x):
            i=p[3]; r=byid[i][0]
            unit=1/p[5]/ (r['N'])  # scaled-> energy per site/electron
            sc2=1e6 if r['model'].startswith('HEG') else (0.25 if r['model'] in('J1J2','Heisenberg','ShastrySutherland') else 1)
            if xx>0: print('     lam %-8g E %.7g +- %.2g (%s %s) needs %.3g per particle/site'%(p[0],p[1],p[2],p[4],i,xx*unit*sc2))
