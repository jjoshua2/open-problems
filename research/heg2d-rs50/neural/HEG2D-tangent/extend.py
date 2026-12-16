# SPDX-License-Identifier: Apache-2.0
"""Direct 30 confirmation with independent draws and two larger closed shells."""
from kernel35 import *
import hashlib
from data import archived,evaluate
import forecast_new as fw
from audit import diag,terms

cells=new[2:]+['37_P_37_0_30','42_P_21_21_30']
def model(k):return Path('models',k+'_close','params.npz')
def setup():
    for k in cells:
        n,r,up,L=box(k)
        if k not in new:
            def scaled(t):
                z=params(k[:-2]+str(t))
                assert set(z)=={'p','eta_anti','eta_par','u_anti','u_par'}
                def norm(j,v):
                    if j=='p':return v
                    a=np.arange(len(v))+3
                    if j.startswith('u'):a[1:]+=1
                    return v*(t/15)**a
                return {j:norm(j,v) for j,v in z.items()}
            a,b=scaled(10),scaled(20)
            src=Path('models',anchor(k),'params.npz')
            src.parent.mkdir(exist_ok=True,parents=True)
            np.savez(src,**{j:(a[j]+b[j])/2 for j in a})
            save('instances/'+k+'.json',dict(instance_id='HEG2D/square_'+k,model='HEG2D',
                 lattice='square',boundary='P',n_sites=n,params=dict(rs=r,N_up=up,N_dn=n-up,twist='Gamma')))
        p=model(k)
        p.parent.mkdir(exist_ok=True,parents=True)
        np.savez(p,**build_model(k))

def sample_cell(label):
    k=label.removesuffix('_close')
    assert k in cells and model(k).exists()
    from sample import draw,N,RS,state,from_patunz
    assert state==model(k)
    par=from_patunz(np.load(state))
    assert par[2][-1]==0.
    np.testing.assert_allclose(2*(3*par[0][:,0]-par[0][:,1])/(RS*np.sqrt(N*np.pi)),[1/3,1.])
    seed=1630100+cells.index(k)*100
    x=np.random.default_rng(seed+77).random((24,N,2))
    x[1::2]=.5+.14*(x[1::2]-.5)
    raw,rates=draw(seed,x,*par,80)
    assert np.isfinite(raw).all()
    Path('repeat').mkdir(exist_ok=True)
    np.savez_compressed('repeat/'+k+'.npz',rows=raw,rates=rates,seed=seed,
                        sha=hashlib.sha256(state.read_bytes()).hexdigest())
    print(k,seed,rates.mean(0),time.process_time(),flush=True)

def process(k):
    raw=raw_data(k,'repeat')['rows']
    f=raw.reshape(-1,raw.shape[-1])
    z=np.vstack([fw.batch(k,f[i:i+32]) for i in range(0,len(f),32)])
    z=z.reshape(*raw.shape[:2],8,2).transpose(2,0,1,3)
    np.savez_compressed('repeat/'+k+'_arms.npz',z=z)
    return summary(k,z)

def summary(k,z):
    n,r,up,L=box(k)
    x=raw_data(k,'repeat')
    assert str(x['sha'])==hashlib.sha256(model(k).read_bytes()).hexdigest()
    pos=x['rows'][:,:,2:2+2*n].copy().reshape(24,80,n,2)
    mode=(abs(np.exp(2j*np.pi*pos).mean(2))**2).mean(2)
    d=fw.report(z)
    d.update(min_move=x['rates'][:,0].min(),acceptance=x['rates'].mean(0),mode_rhat=rhat(mode))
    d['diag']={j:diag(z,c) for j,c in dict(terms,rec={5:1},rec_fix={7:1}).items()}
    def diff(a,b):
        m,s=contrast([a],[1])
        n,t=contrast([b],[1])
        return [m-n,np.hypot(s,t)]
    a,rows=archived(k)
    y=evaluate(rows[-1],reciprocal(30))
    d['minus_fitted']=dict(base=diff(z[0],a),rec=diff(z[5],y),rec_fix_vs_base=diff(z[7],a))
    d['fitted']={j:dict(value=contrast([v],[1]),ess=stats(v)[3],peak=stats(v)[5]) for j,v in [('base',a),('rec',y)]}
    if k in new:
        prev=np.load('observations/'+k+'.npz')['z']
        d['original_minus_minimal']={j:diff(prev[i],z[i]) for i,j in [(0,'base'),(5,'rec'),(7,'rec_fix')]}
    # Locked forecast from the smaller spin-matched cell. No 30 compact draws.
    pred=json.loads(Path('matched.json').read_text())[cells[int(up<n)]]
    d['forecast_z']={j:(d[j][0]-pred[j][0])/np.hypot(d[j][1],pred[j][1])
                     for j in ['map','amplitude','interaction','both']}
    d['prediction_source']=cells[int(up<n)]
    d['worst']=[min(v['ess'] for v in d['arms'].values()),max(v['peak'] for v in d['arms'].values()),
                max(v['rhat'] for v in d['diag'].values()),max(max(v['split_z']) for v in d['diag'].values())]
    print(k,d['minus_fitted'],d['worst'],d['forecast_z'],flush=True)
    return d

def stress():
    import pressure
    pressure.params=lambda k:dict(np.load(model(k)))
    pressure.raw_data=lambda k:raw_data(k,'repeat')
    pressure.new=[]
    save('repeat_pressure.json',{k:pressure.test_pressure(k) for k in cells})

if __name__=='__main__':
    arg=sys.argv[1]
    if arg=='setup':setup()
    elif arg=='report':save('repeat.json',{k:process(k) for k in cells})
    elif arg=='stress':stress()
    else:sample_cell(arg)
