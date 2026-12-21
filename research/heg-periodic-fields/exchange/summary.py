from pathlib import Path
import numpy as np,json
out=Path('exchange/data')
def read(k):return json.loads((out/(k+'.json')).read_text())
def pool(args):
    a=np.array(args);return [np.mean(a[:,0]),np.linalg.norm(a[:,1])/len(a)]
def minus(a,b):return [a[0]-b[0],np.hypot(a[1],b[1])]
def grouped(keys):
    rows=[read(tag) for tag in keys]
    a=pool([r['stats']['E'] for r in rows]);b=rows[0]['baseline']
    return dict(keys=keys,energy=a,gain=minus(b,a))
def phase(c,f):return dict(projected=c,fluid=f,gap=minus(c,f))
def gather():
    ans={}
    for tag in ['bare114_30','bare74_30','bf64_30','bf64_37','crystal64_30','crystal64_37','follow60','follow90','crystal54_60','crystal54_90','star74']:
        keys=['dip'+tag]+(['check'+tag] if tag in ['bare74_30','bf64_30','crystal64_30','follow60'] else [])
        ans[tag]=grouped(keys)
    labels=['softbare114_30','repeat114','long114']
    ans['square114']=grouped(labels)
    ans['square114']['starts']={}
    for key in labels:
        a=np.load(Path('../banks')/(key+'.npy'),mmap_mode='r')[:,:,5].mean(1)
        ans['square114']['starts'][key]=[[z.mean(),z.std(ddof=1)/np.sqrt(len(z))] for z in (a[::2],a[1::2])]
    def stat(x):return [x.mean(),x.std(ddof=1)/np.sqrt(len(x))]
    runs={}
    for key in labels:
        y=np.load(Path('../banks')/(key+'.npy'),mmap_mode='r')
        e=y[:,:,5];x,z=np.split(e,2,axis=1)
        a=e.mean(1)
        runs[key]=dict(starts=stat(a[::2]-a[1::2]),time=stat((x-z).mean(1)),balance=stat((y[:,:,2]-y[:,:,3]).mean(1)))
    ans['square114']['diagnostics']=runs
    ans['square114']['pooled']={k:pool([z[k] for z in runs.values()]) for k in ('starts','time','balance')}
    print('pooled checks',ans['square114']['pooled'])
    ans['square74']=grouped(['softbare74_30'])
    ans['frozen']={t:grouped(['frozen'+t]) for t in ['bf64_34','follow75','bare114_34','bare74_30','follow100']}
    ans['phase']={}
    for n,r in [(64,30),(64,37),(54,60),(54,90)]:
        f=('bf64_' if n==64 else 'follow')+str(r)
        c=ans[f'crystal{n}_{r}']
        ans['phase'][str(r)]=phase(pool([read(k)['projection']['energy'] for k in c['keys']]),ans[f]['energy'])
    for r,keys in [(32,['interp32','interprep32','focusfluid64_32']),(34,['interp34'])]:
        c=pool([read(k)['crystal']['projection']['energy'] for k in keys if k.startswith('interp')])
        f=pool([read(k)['fluid']['stats']['E'] if k.startswith('interp') else read(k)['stats']['E'] for k in keys])
        ans['phase'][str(r)]=phase(c,f)
    original={str(r):ans['phase'][str(r)]['gap'] for r in (30,32,34)}
    a=ans['phase']['34']
    ans['phase']['34']=phase(a['projected'],pool([a['fluid'],read('auditfluid64_34')['stats']['E']]))
    for r in (31,33):
        key='bracket'+str(r)
        f=pool([read(t+'fluid64_'+str(r))['stats']['E'] for t in ('focus','audit')])
        v=phase(read(key)['projection']['energy'],f)
        v['forecast']=pool([original[str(q)] for q in (r-1,r+1)])
        v['first']=read(key)['gap']
        v['error']=minus(v['gap'],v['forecast'])
        ans['phase'][str(r)]=v
    ans['local']={}
    six=read('six')
    for r,keys in [(30,['dipbf64_30','checkbf64_30']),(31,['focusfluid64_31','auditfluid64_31']),(32,['interpfluid64_32','interprepfluid64_32','focusfluid64_32']),(33,['focusfluid64_33','auditfluid64_33']),(34,['interpfluid64_34','auditfluid64_34']),(37,['dipbf64_37'])]:
        row={q:pool([read('texture'+k)[q] for k in keys]) for q in ('gap','hex','adjusted','excess2','excess4')}
        row['keys']=keys
        row['sixConnected']=pool([six[k]['connected'] for k in keys])
        ans['local'][str(r)]=row
    transfer=[]

    for path in sorted(out.glob('predict*.json')):
        tag=path.stem[7:]
        if tag.startswith(('crystal','star','compact','direct')):continue
        a=read(path.stem);transfer.append([tag,a['optimum']/a['strength'],a['pure']['gain'][0],a['step']['gain'][0]-a['tuned']['gain'][0]])
    ans['response']=transfer
    for k,v in ans.items():
        if 'energy' in v:print(k,np.round(v['energy']+v['gain'],3))
    for k,v in ans['phase'].items():print('phase',k,np.round(v['gap'],3))
    for k,v in ans['local'].items():print('local',k,np.round(np.array(v['gap'])*100,3),np.round(v['hex'],6))
    print('relative fit',len(transfer),np.percentile([abs(x[1]-1) for x in transfer],[50,100]),'max difference',max(abs(x[-1]) for x in transfer))
    (out/'summary.json').write_text(json.dumps(ans,indent=1))
if __name__=='__main__':gather()
