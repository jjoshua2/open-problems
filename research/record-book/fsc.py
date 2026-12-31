import sys
import pickle,collections,numpy as np
from rpa import rpa_cell,rpa_bulk
T=pickle.load(open('data/heg_table.pkl','rb'))
import os
cache='data/rpa_cache.pkl'
C=pickle.load(open(cache,'rb')) if os.path.exists(cache) else {}
groups=collections.defaultdict(set)
for t in T: groups[(t['dim'],t['lat'],t['N'],t['nu'],t['nd'])].add(t['rs'])
rsall={d:sorted({t['rs'] for t in T if t['dim']==d}) for d in (2,3)}
Q={3:6.0,2:8.0}
def key(*a): return a
for d in (2,3):
    for z in sorted({round(t['z'],4) for t in T if t['dim']==d}):
        k=('bulk',d,z)
        if k not in C: C[k]=rpa_bulk(d,z,rsall[d],qmax=Q[d],nq=160,nf=40)
for g in sorted(groups,key=lambda g:g[2]):
    if ('cell',)+g in C or g[2]>300: continue
    C[('cell',)+g]=rpa_cell(g[0],g[1],g[2],g[3],g[4],rsall[g[0]],qmax=Q[g[0]],nf=28)
    pickle.dump(C,open(cache,'wb'))
pickle.dump(C,open(cache,'wb'))
for t in T:
    g=('cell',t['dim'],t['lat'],t['N'],t['nu'],t['nd'])
    if g not in C: continue
    t['drpa']=1e6*(C[g][t['rs']]-C[('bulk',t['dim'],round(t['z'],4))][t['rs']])
    t['dT']=1e6*(t['T0']-t['t'])/t['rs']**2; t['dX']=1e6*(t['Vx']-t['x'])/t['rs']
    t['bulk']=1e6*(t['t']/t['rs']**2+t['x']/t['rs'])+t['c']
    t['D']=t['dT']+t['dX']+t['drpa']; t['res']=t['E']-t['bulk']-t['D']
pickle.dump(T,open('data/heg_fsc.pkl','wb'))
if __name__=='__main__':
    for d in (2,3):
        for rs in rsall[d]:
            L=[t for t in T if t['dim']==d and t['rs']==rs and 'D' in t]
            if len(L)<3: continue
            print('%dD rs %g'%(d,rs))
            for t in sorted(L,key=lambda t:(t['z'],t['N'])):
                print('   z%.2f N%-4d %-10s E-bulk %9.1f  formula %9.1f (dT %8.1f dX %8.1f dRPA %8.1f)  rest %8.1f +-%-6.1f %s%s'%(t['z'],t['N'],t['lat'],t['E']-t['bulk'],t['D'],t['dT'],t['dX'],t['drpa'],t['res'],t['s'],t['src'],'' if t['closed'] else ' OPEN'))
