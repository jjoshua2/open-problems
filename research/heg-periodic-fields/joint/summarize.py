"""Standalone numerical audit. Report conditional SEs and diagnostics regardless of outcome."""
from pathlib import Path
import json,numpy as np
d=Path('joint/data')
def get(s):return json.loads((d/(s+'.json')).read_text())
def avg(a,b):
    x=np.array([a,b]);return [x[:,0].mean(),np.linalg.norm(x[:,1])/2]
def flags(z):
    a=z['stats'];return [a['groups'],a['time'],a['balance'][0]/a['balance'][1]]
def combine(prefix):
    out={}
    for key in ['10','11','01']:
        names=sorted(d.glob('twist'+key+'_*.json'))
        if len(names)<2:continue
        names=names[:2]
        records=[get(q.stem) for q in names]
        z={k:avg(*(r[k]['value'] for r in records)) for k in ['spinRe','spinIm','chargeRe','chargeIm','bragg']}
        z['free']=records[0]['free'];z['warnings']=[[q.stem,k,s,r[k][s]] for q,r in zip(names,records) for k in ['spinRe','spinIm','chargeRe','chargeIm','bragg'] for s in ['start','time'] if abs(r[k][s])>2]
        out[key]=z
    return out
def summarize():
    out={};bench={};flagsall={}
    for p in d.glob('*.json'):
        if p.stem=='summary':continue
        t=get(p.stem)
        if type(t)==dict and 'stats' in t:
            f=flags(t)
            if max(abs(x) for x in f)>2:flagsall[p.stem]=f
    for id in ['F30','F32','C30','C32','S74','S114','B90','X90']:
        b=get('bridge'+id);q=get('q'+id);assert np.allclose(q['stats']['E'],q['oldE'],rtol=0,atol=1.e-7)
        steps=get('steps'+id);assert len(steps)==3
        bench[id]=dict(gain=b['vsAlt'],half=b['half'],overlap=b['overlap'],norm2=[s['info']['coupling2'] for s in steps],gain1=steps[0]['info']['vsAlt1'])
    out['optimizer']=bench;out['repeatF30']=get('repeatBridgeF30')['vsAlt']
    out['transfer']={}
    for id in ['S74','S114','B90']:
        u=get('transfer'+id);v=get('reverse'+id);z=get('direct'+id)
        out['transfer'][id]=dict(forward=u['transport']['gain'],reverse=v['gain'],avg=avg(u['transport']['gain'],v['gain']),energy=z['stats']['E'],directDiagnostics=flags(z))
    out['phase']={}
    for r in range(30,34):
        a=get('defC'+str(r));b=get('modesF'+str(r));f=get('fF'+str(r))['stats']['E']
        def gap(e):return [e[0]-f[0],np.hypot(e[1],f[1])]
        out['phase'][r]=dict(odd=b['oddplain']['vsAA'],oddPlus=b['oddall']['vsAA'],evenPlus=b['evenall']['vsAA'],crystalAdvantageNegative=gap(a['parent']['E']),anisotropy=a['(0.0, -0.09)']['gain'],anisotropicGap=gap(a['(0.0, -0.09)']['E']))
    out['twists']=combine('twist');out['groupTimeKineticWarnings']=flagsall
    (d/'summary.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n')
    return out
if __name__=='__main__':
    a=summarize()
    for k in ['transfer','phase','twists','groupTimeKineticWarnings']:print(k,a[k])
