"""Size series of one method: how constant is E_N - D_N, for several size formulas D_N?"""
import sys
from groups import *
import pickle, numpy as np
from heg import hf
from heg_table import bulk
from rpa import rpa_cell,rpa_bulk
C=pickle.load(open('data/rpa_cache.pkl','rb'))
def series():
    data=collections.defaultdict(dict)
    for i,rr in byid.items():
        r0=rr[0]
        if r0['model'] not in('HEG3D','HEG2D'): continue
        dim=3 if r0['model']=='HEG3D' else 2
        p=r0['params']; N=r0['N']; z=round((p['N_up']-p['N_dn'])/N,4)
        if str(p.get('twist')) not in('Gamma','None'): continue
        g=('cell',dim,r0['lattice'],N,p['N_up'],p['N_dn'])
        if g not in C: continue
        T0,Vx,cl=hf(dim,r0['lattice'],N,p['N_up'],p['N_dn'])
        if not cl: continue
        rs=p['rs']; b=bulk(dim,rs,z)
        for r in rr:
            if r['bt'] not in('variational','projected'): continue
            k=(dim,r0['lattice'],z,rs,r['method']+' '+str(r['ansatz'])+' '+str(r['detail'])[:18],str(r['ref'])[:34])
            q=dict(N=N,E=r['E']/N*1e6-1e6*sum(b[:2])-1e6*b[2],s=(r['s'] or 0)/N*1e6,dT=1e6*(T0/rs**2-b[0]),dX=1e6*(Vx/rs-b[1]),dR=1e6*(C[g][rs]-C[('bulk',dim,z)][rs]),dim=dim,rs=rs,z=z)
            if N not in data[k] or q['E']<data[k][N]['E']: data[k][N]=q
    return data
if __name__=='__main__':
    S=series(); tot=collections.defaultdict(list)
    for k in sorted(S):
        d=S[k]
        if len(d)<4: continue
        L=[d[n] for n in sorted(d)]
        f=lambda g:np.array([q['E']-g(q) for q in L])
        raw=f(lambda q:0); hfT=f(lambda q:q['dT']); rp=f(lambda q:q['dT']+q['dX']+q['dR'])
        sg=np.sqrt(np.mean([q['s']**2 for q in L]))
        print('%dD %s z%.2f rs%-4g %-32s %-20s N=%s'%(k[0],k[1],k[2],k[3],k[4],k[5][:20],[q['N'] for q in L]))
        print('       raw %s sd %.1f'%(np.round(raw,1),raw.std())); print('       minus RPA formula %s sd %.1f   (stat %.1f)'%(np.round(rp,1),rp.std(),sg))
