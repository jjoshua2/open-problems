# SPDX-License-Identifier: Apache-2.0
"""One new partial spin split with an existing balanced control and identical majority disk to 45."""
from spin_extend import *
import spin_run as run
import sys
name='outer'
k='50_P_45_5_22'
bal='50_P_25_25_22'
root=run.folder
def generate():
    inst,p,_=wf.trial(bal)
    inst['instance_id']='HEG2D/square_'+k
    inst['params'].update(N_up=45,N_dn=5)
    return inst,p
def plan():
    inst,p=generate()
    d=calculate(k,bal,p)
    ref=read('wave_results/test50b')['direct']
    anchor=np.array([ref[j][0] for j in dp.labels])
    f=anchor+d['half']
    f[2]=d['I']
    f[3]=sum(f[:3])
    zeta=.8
    m=-1/8-.75*zeta**2
    a=-5/8+.75*zeta**2
    return dict(details=d,anchor=anchor,absolute=f,imposed=d['imposed_mid'],
        simple=d['I']*np.array([m,a,1.,m+a+1]),correction=-d['B']/50)
def activate():
    inst,p=generate()
    d=read('spin50_forecast')
    run.cells[name]=k
    run.mb.cases[run.key(name)]=(str(root),k)
    wf.folder=str(root)
    wf.keys={run.key(name):k}
    delta=np.array(d['correction'])
    wf.trial=lambda k:(inst,p,-delta)
    run.mb.norm_change=lambda j:delta
if __name__=='__main__':
    cmd=sys.argv[1]
    if cmd=='setup':
        inst,p=generate()
        save('instances/'+k+'.json',inst)
        np.savez(root/(k+'_model.npz'),**p)
        d=plan()
        save('spin50_forecast.json',d)
        print(d)
    elif cmd=='sample':
        import holdout
        holdout.rare40=k
        holdout.long_run()
        holdout.sample(k,1780800,str(root),root/(k+'_model.npz'))
    elif cmd=='bank':
        activate()
        run.bank(name)
    elif cmd=='check':
        activate()
        run.checks(name)
