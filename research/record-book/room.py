"""Room left in every closed-shell Gamma cell of the electron gas, from the size formula and the best state at the same density and spin.
rest = E - e_bulk - smooth_N - lam*dT_N; line = lowest rest among cells with >=18 electrons per spin class at that (dim, rs, z); room = rest - line."""
import sys
import csv,pickle,json,numpy as np,collections
from lam import sm
from heg import hf
from heg_table import bulk
def lam(dim,rs,z):
    if dim==3: l0=np.interp(np.log(rs),np.log([.5,1,5,10,30]),[1.05,1.084,1.063,1.1,1.15]); l1=np.interp(np.log(rs),np.log([1,5,10,30,100]),[1.12,1.3,1.4,1.6,2.0])
    else: l0=np.interp(np.log(rs),np.log([0.1,1,5,10]),[1.01,1.047,1.0,1.0]); l1=np.interp(np.log(rs),np.log([1,5,10,30,75]),[1.175,1.35,1.43,1.7,2.0])
    return l0+(l1-l0)*z*z
P={r['instance_id']:r for r in csv.DictReader(open('data/progress.csv'))}
C={r['instance_id']:r for r in csv.DictReader(open('data/cells.csv'))}
# energies of states whose three-body factor has no upper limit: no bounds, but good estimates of what a trained state reaches
EST={r['instance_id']:float(r['energy'])*1e6 for r in csv.DictReader(open('estimates.csv'))}
from smooth import smooth
need=collections.defaultdict(set)
for i,c in C.items():
    if c['model'] in('HEG2D','HEG3D'):
        p=json.loads(c['params']); N=int(c['n_sites'])
        if N<=300 and str(p.get('twist')) in('Gamma','None'): need[(2 if c['model']=='HEG2D' else 3,c['lattice'],N,round((p['N_up']-p['N_dn'])/N,4))].add(p['rs'])
allrs={d:tuple(sorted({float(r) for k,v in need.items() if k[0]==d for r in v})) for d in (2,3)}
SM={}
for k in need:
    try: q=smooth(*k,allrs[k[0]])
    except Exception as e: print('no smooth',k,e); continue
    SM[k]={r:1e6*(q['dx']/r+float(q['dc'][j])) for j,r in enumerate(allrs[k[0]])}
rows=[]
for i,c in C.items():
    if c['model'] not in('HEG2D','HEG3D'): continue
    p=json.loads(c['params']); 
    if str(p.get('twist')) not in('Gamma','None'): continue
    dim=2 if c['model']=='HEG2D' else 3; N=int(c['n_sites']); nu,nd,rs=p['N_up'],p['N_dn'],p['rs']; z=(nu-nd)/N
    if N>300: continue
    try: T0,Vx,closed=hf(dim,c['lattice'],N,nu,nd)
    except Exception: continue
    if not closed or N>300: continue
    cand=[]
    if c['best_variational']: cand.append((float(c['best_variational'])/N,float(c['bv_sigma'] or 0)/N,'listed '+c['bv_method'][:18]))
    q=P.get(i)
    if q and q['our_energy']: cand.append((float(q['our_energy']),float(q['our_sigma'] or 0),'ours '+q['stage']))
    t,x,co=bulk(dim,rs,z); dT=1e6*(T0/rs**2-t); s=SM[(dim,c['lattice'],N,round(z,4))][rs]; L=lam(dim,rs,z); base=1e6*(t+x+co)+s+L*dT
    pr=(float(c['best_projected'])/N*1e6-base,float(c['bp_sigma'] or 0)/N*1e6,c['bp_method'][:16]) if c['best_projected'] else None
    b=min(cand) if cand else None
    rows.append(dict(id=i,dim=dim,lat=c['lattice'],N=N,z=round(z,3),rs=rs,E=b and b[0]*1e6,s=b and b[1]*1e6,src=b and b[2],rest=b and b[0]*1e6-base,est=EST[i]-base if i in EST else None,proj=pr,dT=dT,L=L,base=base,ec=1e6*co,open=c['solved']!='True'))
G=collections.defaultdict(list)
for r in rows: G[(r['dim'],r['rs'],r['z'])].append(r)
for k,L in G.items():
    big=[min(v for v in (r['rest'],r['est']) if v is not None) for r in L if (r['rest'],r['est'])!=(None,None) and r['N']>=(26 if r['z']<.99 else 19)]
    line=min(big) if big else None
    for r in L: r['line']=line; r['room']=None if (line is None or r['rest'] is None) else r['rest']-line; r['ncell']=len(big)
pickle.dump(rows,open('data/room.pkl','wb'))
if __name__=='__main__':
    for k in sorted(G):
        L=sorted(G[k],key=lambda r:r['N']); 
        if not any(r['rest'] is not None for r in L): continue
        print('%dD rs %g z %.2f   ec %.0f  line %s'%(*k,L[0]['ec'],None if L[0]['line'] is None else round(L[0]['line'],1)))
        for r in L:
            print('    N%-4d %-6s %s'%(r['N'],r['lat'][:6],'no value' if r['rest'] is None else 'E %11.1f(%5.1f) rest %8.1f room %8s = %5s%% of Ec  %-22s'%(r['E'],r['s'],r['rest'],'' if r['room'] is None else '%.1f'%r['room'],'' if r['room'] is None else '%.1f'%(100*r['room']/-r['ec']),r['src'])),'' if not r['proj'] else 'projected rest %.1f %s'%(r['proj'][0],r['proj'][2]),'' if r['open'] else 'SOLVED')
