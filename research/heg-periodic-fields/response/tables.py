"""Aggregate only like observables. Keep every warning rather than selecting by energy."""
import numpy as np,json
from pathlib import Path
out=Path(__file__).resolve().parent/'data'
def read(key):return json.loads((out/(key+'.json')).read_text())
def minus(a,b):return [a[0]-b[0],np.hypot(a[1],b[1])]
def pool(v):return [np.mean([x[0] for x in v]),np.linalg.norm([x[1] for x in v])/len(v)]
def scan(s):
    z={}
    for k in ['groups','time','balance','rhat']:
        if k not in s:continue
        v=s[k] if k!='balance' else s[k][0]/s[k][1]
        if abs(v)>(1.05 if k=='rhat' else 2.):z[k]=v
    return z
def compute():
    obj=dict(amplitude={},alternate={},phase={},validation={},warnings={})
    for f in sorted(out.glob('*.json')):
        if f.stem=='summary':continue
        z=read(f.stem)
        rows=z if isinstance(z,list) else [z]
        for i,item in enumerate(rows):
            if 'stats' in item:
                flags=scan(item['stats'])
                if flags:obj['warnings'][f.stem+('_'+str(i+1) if len(rows)>1 else '')]=flags
        if f.stem.startswith('screen'):obj['amplitude'][f.stem[6:]]={k:z[k]['extra'] for k in ['chargeQuad','both','full']}
        if f.stem.startswith('validate'):
            obj['validation'][f.stem[8:]]={k:[v['validation'][0]/z['full']['validation'][0],v['ess'],*v['validation'],*v['gain']] for k,v in z.items()}
        if f.stem.startswith('alt'):
            v=rows[-1];name=f.stem[3:]
            a=dict(steps=len(rows),energy=v['stats']['E'],std=v['stats']['std'],flags=scan(v['stats']))
            if 'projection' in v:a['projection']=v['projection']['energy']
            if (out/('paired'+name+'.json')).exists():a['paired']=read('paired'+name)
            obj['alternate'][name]=a
    for k in ('rule','scalar'):
        a=np.array([x[k][0] for x in obj['validation'].values()])
        print(k,len(a),np.round([a.min(),np.median(a),a.max()],5))
    for name,a in obj['alternate'].items():
        print(name,a['steps'],np.round(a['energy'],3),a['flags'],[np.round(a['paired'][k],3).tolist() for k in ('total','quadBlock','alternations')] if 'paired' in a else '')
    for r,fl,cr in [(30,'dipbf64_30','dipcrystal64_30'),(32,'interpfluid64_32','interpcrystal64_32'),(90,'dipfollow90','dipcrystal54_90')]:
        if min(obj['alternate'].get(k,{}).get('steps',0) for k in [fl,cr])<3:continue
        a=obj['alternate'][fl];b=obj['alternate'][cr]
        f=a['energy'];c=b['projection']
        if r==30 and (out/'auditaltdipbf64_30.json').exists():
            obj['first30']=minus(c,f)
            f=pool([f,read('auditaltdipbf64_30')['stats']['E']])
        if r==32 and (out/'repeatinterpfluid64_32.json').exists():
            obj['first32']=minus(c,f)
            f=pool([f,read('repeatinterpfluid64_32')['stats']['E']])
        obj['phase'][r]=dict(fluid=f,crystal=c,gap=minus(c,f))
    for r in [31,33,34]:
        if not (out/f'localC{r}.json').exists():continue
        f=read('localF'+str(r))['stats']['E'];c=read('localC'+str(r))['projection']['energy']
        if r==33 and (out/'auditlocalC33.json').exists():
            obj['first33']=minus(c,f)
            c=pool([c,read('auditlocalC33')['projection']['energy']])
        obj['phase'][r]=dict(fluid=f,crystal=c,gap=minus(c,f))
    obj['square']={}
    previous=json.loads((out.parents[1]/'exchange'/'data'/'summary.json').read_text())
    for n in [74,114]:
        tag='softbare%d_30'%n
        if not (out/('repeat'+tag+'.json')).exists():continue
        z=[obj['alternate'][tag]['energy'],read('repeat'+tag)['stats']['E']]
        e=pool(z);base=previous['square'+str(n)]['energy']
        pr=[-31826.58,9.48] if n==114 else [-31873.5,8.6]
        obj['square'][n]=dict(runs=z,energy=e,vsPrevious=minus(base,e),vsEntrant=minus(pr,e))
    print('square',obj['square'])
    obj['order']={}
    obj['distance']={}
    for r,keys in [(31,['localF31']),(32,['alt2interpfluid64_32','repeatinterpfluid64_32']),(33,['localF33']),(34,['localF34'])]:
        stats=[read('order'+k) for k in keys]
        rows=[read('bins'+k) for k in keys]
        obj['distance'][r]=[{k:pool([v[i][k] for v in rows]) for k in rows[0][i]} for i in range(5)]
        obj['order'][r]={k:pool([a[k] for a in stats]) for k in stats[0]}
    for r,v in sorted(obj['phase'].items()):print('gap',r,np.round(v['gap'],4))
    print('flags',obj['warnings'])
    (out/'summary.json').write_text(json.dumps(obj,indent=1,allow_nan=False))
if __name__=='__main__':compute()
