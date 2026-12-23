import json,glob,numpy as np
# both baselines and the formula: coefficients fitted on the training families only, then all other data
tr={'chain','ladder','dimchain','square'}; held={'aniso','hc-j2j3','sq-j3'}
rows=[]
for f in glob.glob('out/*.json'):
    r=json.load(open(f))
    if r['family']=='aniso' and r['N']==16 and r['param'] in (.2,.4,.6,.7,.8): continue   # on screen before the rule was fixed
    for ch in 'TS':
        q=r.get(ch)
        if q and q['omega']>1e-3: rows.append((r['family'],ch,q['omega'],q['sigma'],q['gap'],-r['e'],r['N'],r['param']))
F=np.array([a[0] for a in rows]);C=np.array([a[1] for a in rows]);w,s,g,e=np.array([a[2:6] for a in rows]).T
for lab,sel in (('train',np.isin(F,list(tr))),('seen',~np.isin(F,list(tr|held))),('held',np.isin(F,list(held)))):
    for ch in 'TS':
        m=sel&(C==ch); b={'T':.33,'S':.35}[ch]
        for nm,p in (('bound',w),('w-bs',w-b*s),('formula',w-s*s/3.1/e),('formula, floor 0',np.maximum(w-s*s/3.1/e,0)),('c=8/3',np.maximum(w-s*s/(8/3)/e,0))): d=abs(p-g)[m]; print(lab,ch,m.sum(),f'{nm:17s} rms {np.sqrt((d**2).mean()):.3f} median {np.median(d):.3f} within 0.1: {(d<.1).mean():.0%}')
