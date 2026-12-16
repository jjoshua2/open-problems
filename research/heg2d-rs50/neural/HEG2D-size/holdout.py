# SPDX-License-Identifier: Apache-2.0
"""New shell at N=29 and a fixed long-schedule repeat at 37/40."""
from half_spin import *
from size_rule import checkpoint
from size_eval import measure
from draw_size import sample

unseen='29_P_29_0_30'
rare40=keys[1]
runs={'from26':unseen,'from21':unseen,'long40':rare40}

def weight(folder):
    return Path(folder,'parameters.npz')

def setup_test():
    n,r,up,L=box(unseen)
    save('instances/'+unseen+'.json',dict(instance_id='HEG2D/square_'+unseen,model='HEG2D',
         lattice='square',boundary='P',n_sites=n,params=dict(rs=r,N_up=up,N_dn=n-up,twist='Gamma')))
    for folder,k in runs.items():
        Path(folder).mkdir(exist_ok=True)
        p=checkpoint(k) if folder=='from21' else transfer_half(k)
        np.savez(weight(folder),**p)

def long_run():
    # Only replace the schedule constants inside the already generated sampler.
    import os
    os.environ['HEG_INSTANCE']='instances/'+rare40+'.json'
    import _sampler as core
    code=Path('_sampler.py').read_text().split('@njit(parallel=True)')[-1]
    assert code.count('2400')==7 and code.count('32')==4
    code=code.replace('2400','4800').replace('32','64').replace('n*8.','n*16.')
    Path('_long.py').write_text('from _sampler import *\n@njit(parallel=True)'+code)
    from _long import draw
    core.draw=draw

def report_one(folder):
    k=runs[folder]
    z=np.load(Path(folder,k+'_arms.npz'))['z']
    d=measure(k,z,folder,weight(folder))
    if k==rare40:
        d.pop('forecast_z')
        a=np.load(Path('../HEG2D-hierarchy','archive',k+'.npz'))['base']
        b,u=contrast([a],[1])
        d['minus_fitted']={}
        for j,i in [('base',0),('rec_fix_vs_base',7)]:
            x,t=contrast([z[i]],[1])
            d['minus_fitted'][j]=[x-b,np.hypot(t,u)]
    return d

if __name__=='__main__':
    arg=sys.argv[1]
    if arg=='setup':setup_test()
    elif arg=='report':
        reports={}
        for folder,k in runs.items():
            run(k,folder,weight(folder))
            reports[folder]=report_one(folder)
            save('held.json',reports)
    elif arg=='check':
        from size_checks import checks
        save('held_checks.json',{folder:checks(k,weight(folder),folder,dict(primary=np.load(weight(folder))['p']))
                                 for folder,k in runs.items()})
    else:
        if arg=='long40':long_run()
        sample(runs[arg],1764100+list(runs).index(arg)*100,arg,weight(arg))
