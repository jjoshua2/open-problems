"""Held-out check of both locked rules."""
import json,glob,numpy as np,collections
R=[json.load(open(f)) for f in sorted(glob.glob('out/*.json'))]; held={'aniso','hc-j2j3','sq-j3'}; seen16={.2,.4,.6,.7,.8}
rows=[]; D=collections.defaultdict(dict)
for r in R:
    if r['family'] not in held: continue
    if r.get('S') and r['S']['omega']==r['S']['omega']: D[r['family'],r['N']][r['param']]=r
    for ch in 'TS':
        q=r.get(ch)
        if q and not(r['family']=='aniso' and r['N']==16 and r['param'] in seen16): rows.append((ch,q['omega'],q['sigma'],q['gap'],-r['e'],r['family'],r['N'],r['param']))
for ch in 'TS':
    a=np.array([x[1:5] for x in rows if x[0]==ch]); 
    if not len(a): continue
    w,s,g,e=a.T; p=w-s*s/(3.1*e); rm=lambda q:np.sqrt(np.mean((q-g)**2)); print(ch,f'n={len(a)} rms: plain bound {rm(w):.3f}, w-0.33s {rm(w-.33*s):.3f}, formula {rm(p):.3f}; median error {np.median(abs(p-g)):.3f}, largest',[(x[5],x[6],x[7],round(float(q),3),round(x[3],3)) for q,x in sorted(zip(p,[x for x in rows if x[0]==ch]),key=lambda t:-abs(t[0]-t[1][3]))[:3]])
for k in sorted(D):
    p=sorted(D[k]); o=[np.log(D[k][q]['S']['omega']/D[k][q]['T']['omega']) for q in p]; h=[D[k][q]['S']['gap']-D[k][q]['gap1'] for q in p]
    c=lambda y:[round(float(p[i]-y[i]*(p[i+1]-p[i])/(y[i+1]-y[i])),3) for i in range(len(p)-1) if y[i]*y[i+1]<0]
    print(k,'boundary from the ground state',c(o),' from excited states',c(h),' run',p)
