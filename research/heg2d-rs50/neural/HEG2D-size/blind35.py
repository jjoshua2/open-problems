# SPDX-License-Identifier: Apache-2.0
"""New density at 29. Direct normalized base and paired full Fourier ablation."""
from base import *
import action,plasma,breadth,portable,holdout,size_checks,size_eval as ev,check_action
from size_rule import source,cells,wave,load_source,rpa_charge
import sys
k='29_P_29_0_35'
name='blind'
root=Path('blind')
file=root/(k+'_model.npz')
plasma.cases[name]=(str(root),k)
def trial():
    inst,p=portable.generate(29,35,True)
    n=29
    m=26
    src=source(cells[1])
    a=m*np.pad(load_source(cells[1])['p'],(0,4))
    modes=rpa_charge(k[:-2]+'30')*np.interp(wave(n),wave(m),a/rpa_charge(src))*np.sqrt(35/30)/n
    old=p['p'].copy()
    p['p']=.5*(old+modes)
    return inst,p,old
def setup():
    root.mkdir(exist_ok=True)
    inst,p,_=trial()
    save('instances/'+k+'.json',inst)
    np.savez(file,**p)
def draw():
    holdout.rare40=k
    holdout.long_run()
    breadth.sample(k,1769100,str(root),file)
names=['normalized','time','long3','filter','doubled','doubled_filter']
def shifts(x,key):
    assert key==k
    _,p,old=trial()
    phi=ev.delta_fn(dict(doubled=old),p['p'])(x,k)
    def add(a,b):return np.concatenate([a[...,:4],b,b+a[...,3:4]],axis=-1)
    return tuple(add(a,b) for a,b in zip(action.variation(x,k),phi))
def report(generate=False):
    if generate:ev.run(k,str(root),file)
    z=np.load(root/(k+'_arms.npz'))['z']
    d=ev.measure(k,z,str(root),file)
    d.pop('forecast_z')
    d['comparison']=plasma.compare(name,generate,shifts,names,'blind')
    v=np.load(root/'blind.npz')['z'].transpose(2,0,1,3)
    d['on_doubled']=plasma.record(v[5],v[4])
    d['synergy']=plasma.diag(v,{0:1,3:-1,4:-1,5:1})
    d['vs_base']=plasma.record(v[3],z[0])
    print(d['interaction'],d['on_doubled']['value'],d['synergy']['value'],d['vs_base']['value'],flush=True)
    return d
def check():
    base=size_checks.checks(k,file,str(root),dict(primary=trial()[1]['p']))
    before=action.shifts,action.which
    try:
        action.shifts=shifts
        action.which=lambda key:names
        return dict(base=base,outer=check_action.screen(name))
    finally:action.shifts,action.which=before
if __name__=='__main__':
    arg=sys.argv[1]
    if arg=='setup':setup()
    elif arg=='draw':draw()
    elif arg=='report':save('blind.json',report(True))
    elif arg=='check':save('blind_checks.json',check())
