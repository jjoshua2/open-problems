# SPDX-License-Identifier: Apache-2.0
"""Freeze the local cost-ratio derivative against constant spin fractions at radius 14."""
from spin_extend import *
import spin_run as run
import spin_modes as sm
import spin_response as sr
import sys
name='dense'
k='26_P_25_1_14'
bal='26_P_13_13_14'
root=run.folder
cases={'r08':('wave_data','29_P_29_0_08'),'r10':('wave_data','37_P_37_0_10'),
       'r12':('challenge','29_P_29_0_12'),'r25a':('forecast25','29_P_29_0_25'),
       'r25b':('forecast25','37_P_37_0_25'),'dense':('spin26',k)}
def generate():
    inst,p,_=wf.trial(bal)
    inst['instance_id']='HEG2D/square_'+k
    inst['params'].update(N_up=25,N_dn=1)
    return inst,p
def plan():
    d=calculate(k,bal,generate()[1])
    t=read('spin26/outcomes')['high']['tangent']
    c,s,a=[np.array(t[j])[:,0] for j in ('cost','slope','alpha')]
    f=d['I']/c[2]*(c+np.log(14/22)*(s+a[-1]*c))
    v=.75*(12/13)**2
    return dict(details=d,absolute=f,imposed=d['imposed_mid'],
        simple=d['I']*np.array([-.125-v,-.625+v,1.,.25]),correction=-d['B']/26)
def register():
    orig=sm.inputs
    sm.inputs=lambda j:cases[j] if j in cases else orig(j)
def activate():
    inst,p=generate()
    d=read('spin14_forecast')
    run.cells[name]=k
    run.mb.cases[run.key(name)]=(str(root),k)
    wf.folder=str(root)
    wf.keys={run.key(name):k}
    delta=np.array(d['correction'])
    wf.trial=lambda k:(inst,p,-delta)
    run.mb.norm_change=lambda j:delta
def matrix_predictions():
    out={}
    for j,(_,s) in cases.items():
        m=sr.theory(s)['exact'][0]
        out[j]=np.array([m,-m,np.zeros(8)])
    return out
if __name__=='__main__':
    cmd=sys.argv[1]
    if cmd=='setup':
        inst,p=generate()
        save('instances/'+k+'.json',inst)
        np.savez(root/(k+'_model.npz'),**p)
        d=plan()
        save('spin14_forecast.json',d)
        save('shell_forecast.json',matrix_predictions())
        print(d)
    elif cmd=='sample':
        import holdout
        holdout.rare40=k
        holdout.long_run()
        holdout.sample(k,1780900,str(root),root/(k+'_model.npz'))
    elif cmd=='bank':
        activate()
        run.bank(name)
    elif cmd=='check':
        activate()
        run.checks(name)
    elif cmd=='modes':
        register()
        for j in sys.argv[2:] or cases:sm.make(j)
