"""One-point rule: room per dof = (Var/N)/Delta with one energy scale per family, against the V-score line. Leave-one-paper-out."""
import sys
from groups import *
import numpy as np, pickle
rows=[]
for i,rr in byid.items():
    I=INF[i]; r0=rr[0]
    if I['ex'] is None or r0['model'] in('HEG2D','HEG3D'): continue
    N=r0['N']; e0=I['ex']['E']/N; s0=(I['ex']['s'] or 0)/N; p=r0['params']
    for r in rr:
        if r['bt']!='variational' or not r['var'] or r['var']<=0: continue
        e=r['E']/N; room=e-e0; err=np.hypot((r['s'] or 0)/N,s0)
        if room<=3*err or room<=0: continue
        m=r0['model']
        if m in('Heisenberg','J1J2','ShastrySutherland','Kitaev'): scale=1.0; unit='J(Pauli)'; eref=0.0
        elif m=='Hubbard': 
            scale=1.0; eref=p['U']*p.get('N_up',N/2)*p.get('N_dn',N/2)/N**2 if 'U' in p else 0
        else: scale=1.0; eref=0.0
        rows.append(dict(id=i,model=m,lat=r0['lattice'],N=N,room=room,v=r['var']/N,D=(r['var']/N)/room,rel=room/abs(e0-eref),V=r['var']/(N*(e-eref)**2)*1.0,ref=str(r['ref'])[:40],method=r['method']+' '+str(r['ansatz'])[:20],U=p.get('U')))
for r in rows: r['V']=r['v']/ (r['room']/r['rel'])**2     # N Var/(E-Eref)^2 = (Var/N)/(e-eref)^2
print(len(rows),'rows', collections.Counter(r['model'] for r in rows))
# rule A: one Delta per family (log mean) ; rule B: V-score line rel = a*V^b for all families ; rule C: rel=a*V per family. leave one reference out
def rms(x): return np.sqrt(np.mean(np.square(x)))
fam=lambda r:(r['model'],r['U'] if r['model']=='Hubbard' else None)
res=collections.defaultdict(list)
for ref in {r['ref'] for r in rows}:
    te=[r for r in rows if r['ref']==ref]; tr=[r for r in rows if r['ref']!=ref]
    A=np.array([[1,np.log(r['V'])] for r in tr]); c=np.linalg.lstsq(A,np.array([np.log(r['rel']) for r in tr]),rcond=None)[0]
    for r in te:
        same=[np.log(q['D']) for q in tr if fam(q)==fam(r)]
        samev=[np.log(q['rel']/q['V']) for q in tr if fam(q)==fam(r)]
        if len(same)<3: continue
        res['Delta per family'].append((r['model'],np.log(r['v'])-np.mean(same)-np.log(r['room'])))
        res['V-score, all families'].append((r['model'],c[0]+c[1]*np.log(r['V'])-np.log(r['rel'])))
        res['V-score per family, linear'].append((r['model'],np.log(r['V'])+np.mean(samev)-np.log(r['rel'])))
        # power law per family
        qq=[q for q in tr if fam(q)==fam(r)]; 
        if len(qq)>5:
            B=np.array([[1,np.log(q['v'])] for q in qq]); b=np.linalg.lstsq(B,np.array([np.log(q['room']) for q in qq]),rcond=None)[0]; res['power law per family'].append((r['model'],b[0]+b[1]*np.log(r['v'])-np.log(r['room'])))
for k,v in res.items():
    print('%-30s typical miss factor %.2f (n=%d)'%(k,np.exp(rms([x[1] for x in v])),len(v)),{m:round(float(np.exp(rms([x[1] for x in v if x[0]==m]))),2) for m in sorted({x[0] for x in v})})
for f in sorted({fam(r) for r in rows},key=str):
    d=np.array([r['D'] for r in rows if fam(r)==f]); print(f,'n',len(d),'Delta median %.2f  10-90%% %.2f..%.2f'%(np.median(d),*np.quantile(d,[.1,.9])))
pickle.dump(rows,open('data/var_lat.pkl','wb'))
