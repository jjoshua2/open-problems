# SPDX-License-Identifier: Apache-2.0
"""Retain half the finite-range spin contrast, at fixed projected low modes."""
from tail import *
from size_eval import stats,contrast

keys=experiments[:2]+[pol[:-2]+'20']
def model(k):return Path('half',k+'_model.npz')

def transfer_half(k):
    p=construct(k)
    d,opts=spin_models(k)
    a,p['p']=opts['half']
    j=np.r_[0,2:9]
    p['u_par']+=a*d[j]/p['cutoff']**(j+3)
    return p

def setup_half():
    Path('half').mkdir(exist_ok=True)
    for k in keys:
        n,r,up,L=box(k)
        np.savez(model(k),**transfer_half(k))
        if k not in experiments:
            save('instances/'+k+'.json',dict(instance_id='HEG2D/square_'+k,model='HEG2D',
                 lattice='square',boundary='P',n_sites=n,params=dict(rs=r,N_up=up,N_dn=n-up,twist='Gamma')))

def report_half(k,z):
    d=measure(k,z,'half',model(k))
    if k!=pol:
        d.pop('forecast_z')
        a=np.load(Path('../HEG2D-hierarchy' if k.endswith('40') else '../HEG2D-repair','archive',k+'.npz'))['base']
        b,u=contrast([a],[1])
        d['fitted']=[b,u]
        d['minus_fitted']={}
        for j,i in [('base',0),('rec_fix_vs_base',7)]:
            x,t=contrast([z[i]],[1])
            d['minus_fitted'][j]=[x-b,np.hypot(t,u)]
    if k in experiments:
        v=np.load('charge/'+k+'_arms.npz')['z']
        d['vs_charge']={}
        for j,i in [('base',0),('rec_fix',7)]:
            m,s=contrast([v[i]],[1])
            x,t=contrast([z[i]],[1])
            d['vs_charge'][j]=[m-x,np.hypot(s,t)]
    print(k,d['minus_fitted'],d.get('vs_charge'),flush=True)
    return d

def test_tail():
    import pressure,_state
    from size_checks import build_base
    pressure.build=build_base
    pressure.raw_data=lambda key:np.load('charge/'+key+'.npz')
    pressure.params=lambda key:dict(np.load(path(key)))
    pressure.new=[]
    save('tail_checks.json',{k:pressure.test_pressure(k,shifts(k)) for k in keys[:2]})

if __name__=='__main__':
    arg=sys.argv[1]
    if arg=='setup':setup_half()
    elif arg=='report':
        results={}
        for k in keys:
            run(k,'half',model(k))
            results[k]=report_half(k,np.load('half/'+k+'_arms.npz')['z'])
            save('half.json',results)
    elif arg=='check':
        from size_checks import checks
        test_tail()
        save('half_checks.json',{k:checks(k,model(k),'half',dict(primary=transfer_half(k)['p'])) for k in keys})
    else:sample(arg,1763100+keys.index(arg)*100,'half',model(arg))
