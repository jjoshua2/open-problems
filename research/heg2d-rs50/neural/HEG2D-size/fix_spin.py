# SPDX-License-Identifier: Apache-2.0
"""Keep backflow's charge-channel displacement, then apply the composable density rule."""
from common_seed import *
from kernel35 import poly
experiments=[pol,pol[:-2]+'40',bal[:-2]+'20']
def path(k):return Path('charge',k+'_model.npz')
def construct(k):
    n,r,up,L=box(k)
    p,_=single(k[:-2]+'30')
    if up==n:p['eta_par']=.5*(p['eta_par']+p['eta_anti'])
    t=r/30
    h=p['cutoff']
    a=np.sqrt(t)
    p['p']*=a
    for j,gamma in [('par',1/3),('anti',1.)]:
        p['eta_'+j]*=t**(-np.arange(3,11,dtype=float))
        deg=np.r_[0,2:9]
        c=gamma*h*poly.coef[deg]
        p['u_'+j]=(a*p['u_'+j]*h**(deg+3)+(t-a)*c)/(h*t)**(deg+3)
    p['cutoff']=h*t
    return p
def make_charge():
    Path('charge').mkdir(exist_ok=True)
    for k in experiments:
        n,r,up,L=box(k)
        np.savez(path(k),**construct(k))
        if k not in cells:
            save('instances/'+k+'.json',dict(instance_id='HEG2D/square_'+k,model='HEG2D',
                 lattice='square',boundary='P',n_sites=n,params=dict(rs=r,N_up=up,N_dn=n-up,twist='Gamma')))

def summary(k,z):
    from data import archived,evaluate
    from base import stats,contrast
    d=measure(k,z,'charge',path(k))
    if k==pol:
        v=np.load('common/'+pol+'_arms.npz')['z']
        d['vs_unchanged_spin']={}
        for j,i in [('base',0),('rec_fix',7)]:
            m,s=contrast([v[i]],[1])
            x,t=contrast([z[i]],[1])
            d['vs_unchanged_spin'][j]=[m-x,np.hypot(s,t)]
    else:
        d.pop('forecast_z')
        a=np.load(Path('../HEG2D-hierarchy' if k.endswith('40') else '../HEG2D-repair','archive',k+'.npz'))['base']
        b,u=contrast([a],[1])
        d['fitted']=[b,u]
        d['minus_fitted']={}
        for j,i in [('base',0),('rec_fix_vs_base',7)]:
            x,t=contrast([z[i]],[1])
            d['minus_fitted'][j]=[x-b,np.hypot(t,u)]
    return d

if __name__=='__main__':
    arg=sys.argv[1]
    if arg=='setup':make_charge()
    elif arg=='report':
        result={}
        for k in experiments:
            run(k,'charge',path(k))
            result[k]=summary(k,np.load('charge/'+k+'_arms.npz')['z'])
            save('charge.json',result)
    elif arg=='check':
        from size_checks import checks
        save('charge_checks.json',{k:checks(k,path(k),'charge',dict(primary=construct(k)['p'])) for k in experiments})
    else:
        sample(arg,1762100+experiments.index(arg)*100,'charge',path(arg))
