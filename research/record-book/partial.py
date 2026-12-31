"""Shell factor of the partly polarized fcc fluids (open shells at Gamma): is the listed VMC a Gamma energy, and what is the Gamma target?"""
import sys
from groups import *
from heg import hf
from heg_table import bulk
from smooth import smooth
import numpy as np
D=collections.defaultdict(list)
for i,rr in byid.items():
    r0=rr[0]
    if r0['model']!='HEG3D' or r0['lattice']!='fcc': continue
    p=r0['params']; N=r0['N']; z=(p['N_up']-p['N_dn'])/N
    if str(p.get('twist')) not in('Gamma','None') or N>300: continue
    T0,Vx,cl=hf(3,'fcc',N,p['N_up'],p['N_dn']); b=bulk(3,p['rs'],z)
    for r in rr:
        if 'Azadi' not in str(r['ref']): continue
        D[(p['rs'],r['method']+' '+str(r['ansatz']))].append((N,p['N_up'],p['N_dn'],round(z,3),r['E']/N*1e6,(r['s'] or 0)/N*1e6,1e6*(T0/p['rs']**2-b[0]),b,cl,i))
SMc={}
def sm(N,z,rs):
    k=(N,round(z,4))
    if k not in SMc:
        q=smooth(3,'fcc',N,round(z,4),(30.,40.,50.,60.,70.,80.,100.)); SMc[k]={r:1e6*(q['dx']/r+float(q['dc'][j])) for j,r in enumerate((30.,40.,50.,60.,70.,80.,100.))}
    return SMc[k][float(rs)]
if __name__=='__main__':
    sizes=sorted({(q[1],q[2],q[8]) for v in D.values() for q in v}); print('cells',sizes)
    for k in sorted(D):
        L=[q for q in D[k] if 0.01<q[3]<0.99]
        if len(L)<4: continue
        groups=collections.defaultdict(list)
        for q in L: groups[round(q[3]*4)/4].append(q)
        # common shell factor, one offset per polarization group: e(z) smooth -> remove local slope using bulk
        y=[];X=[];lab=[]
        gs=[g for g in sorted(groups) if len(groups[g])>1]
        for j,g in enumerate(gs):
            for q in groups[g]:
                y.append(q[4]-1e6*sum(q[7])-sm(q[0],q[3],k[0])); X.append([1.0*(jj==j) for jj in range(len(gs))]+[q[6]]); lab.append((g,q[0],q[1],q[2],q[8]))
        if len(y)<=len(gs)+1: continue
        y=np.array(y);X=np.array(X); c,res,_,_=np.linalg.lstsq(X,y,rcond=None); f=y-X@c; dof=len(y)-X.shape[1]; s=np.sqrt((f**2).sum()/dof); cov=np.linalg.inv(X.T@X)*s*s
        print('rs %g %-10s common shell factor %.2f(%.2f) scatter %.1f  before %.1f  offsets %s'%(k[0],k[1],c[-1],cov[-1,-1]**.5,s,np.std(y-np.array([np.mean([y[m] for m in range(len(y)) if lab[m][0]==l[0]]) for l in lab])),dict(zip(gs,np.round(c[:-1],1)))))
