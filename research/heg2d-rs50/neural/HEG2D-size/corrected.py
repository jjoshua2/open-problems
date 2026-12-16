# SPDX-License-Identifier: Apache-2.0
"""Fresh capped reference and prespecified repeat, both at double schedule."""
from holdout import *
from prepare import replace
import os,hashlib

def prepare_cap():
    code=Path('_sampler.py').read_text()
    code=replace(code,'    J += 0.5 * p[16] * np.sum((y - x) ** 2)','''    for i in range(N):
        level=.5*p[16]*((y[i,0]-x[i,0])**2+(y[i,1]-x[i,1])**2)
        tail=max(0.,level-4.)
        J+=level-tail+tail/np.sqrt(1+(tail/4.)**2)''')
    code=replace(code,'gj += w3 * (JF.T @ F); lj += w3 * (np.sum(JF * JF) + np.dot(F, ly))','''
    for i in range(N):
        j=2*i
        level=.5*w3*(F[j]**2+F[j+1]**2)
        tail=max(0.,level-4.)
        h=1.+(tail/4.)**2
        first=h**(-1.5)
        second=-3.*tail/16*h**(-2.5)
        d=w3*(F[j]*JF[j]+F[j+1]*JF[j+1])
        gj+=first*d
        lapw=w3*(np.sum(JF[j:j+2]**2)+F[j]*ly[j]+F[j+1]*ly[j+1])
        lj+=first*lapw+second*np.dot(d,d)''')
    code=code.replace('2400','4800').replace('n*32','n*64').replace('%32','%64').replace('//32','//64').replace('n*8.','n*16.')
    Path('_safe.py').write_text(code)
    p=dict(np.load('../HEG2D-transfer/states/square_37_P_37_0_40/params.npz'))
    p['cutoff']=np.array(box(rare40)[3]/2)
    Path('capped').mkdir(exist_ok=True)
    np.savez(weight('capped'),**p)
    Path('long29').mkdir(exist_ok=True)
    np.savez(weight('long29'),**transfer_half(unseen))

cases={'capped':rare40,'long29':unseen}
def draw_new(folder):
    k=cases[folder]
    os.environ['HEG_INSTANCE']='instances/'+k+'.json'
    import _safe as core
    seed=1765100+list(cases).index(folder)*100
    p=dict(np.load(weight(folder)))
    par=core.from_patunz(p)
    ratio=core.L/(2*p['cutoff'])
    assert (par[2][16]>0)==(folder=='capped')
    x=np.random.default_rng(seed+77).random((24,core.N,2))
    x[1::2]=.5+.14*(x[1::2]-.5)
    a,rates=core.draw(seed,x,*par,80,ratio)
    assert np.isfinite(a).all()
    np.savez_compressed(Path(folder,k+'.npz'),rows=a,rates=rates,seed=seed,sha=hashlib.sha256(weight(folder).read_bytes()).hexdigest())
    print(k,seed,rates.mean(0),a[:,:,0].mean(),time.process_time(),flush=True)

def summarize():
    d={}
    for folder,k in cases.items():
        z=np.load(Path(folder,k+'_arms.npz'))['z']
        d[folder]=measure(k,z,folder,weight(folder))
        if folder=='capped':d[folder].pop('forecast_z')
    d['difference']={}
    for a,b,k in [('long40','capped',rare40),('half','capped',rare40),('charge','capped',rare40),
                  ('from26','from21',unseen),('long29','from21',unseen)]:
        x,y=[np.load(Path(j,k+'_arms.npz'))['z'] for j in (a,b)]
        def diff(i,j):
            e,s=contrast([x[i]],[1])
            f,t=contrast([y[j]],[1])
            return [e-f,np.hypot(s,t)]
        d['difference'][a+'-'+b]=dict(base=diff(0,0),rec_fix=diff(7,7),rec_fix_vs_base=diff(7,0))
    return d
if __name__=='__main__':
    arg=sys.argv[1]
    if arg=='setup':prepare_cap()
    elif arg=='report':
        for folder,k in cases.items():run(k,folder,weight(folder))
        save('corrected.json',summarize())
    elif arg=='check':
        from size_checks import checks
        save('corrected_checks.json',{folder:checks(k,weight(folder),folder,dict(primary=np.load(weight(folder))['p'])) for folder,k in cases.items()})
    else:draw_new(arg)
