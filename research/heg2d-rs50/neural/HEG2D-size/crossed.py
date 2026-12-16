# SPDX-License-Identifier: Apache-2.0
"""Separate polarization from the source of the transferred state."""
from base import *
import plasma,action,check_action,breadth,holdout,size_eval as ev,size_checks
import sys,shutil
k18=breadth.keys[0]
k26=plasma.cases['26'][1]
cases={'29pol':('from21',plasma.cases['29'][1]),'37pol':('draws',plasma.cases['37'][1]),
       '42local':('../HEG2D-tangent/follow',plasma.cases['42'][1]),
       '18new':('crossed',k18),'26new':('crossed',k26)}
plasma.cases.update(cases)
rep=['18new','26new']
def model(k):return Path('crossed',k+'_model.npz')
def setup():
    Path('crossed').mkdir(exist_ok=True)
    shutil.copyfile(breadth.file(k18),model(k18))
    inst,p,_=check_action.load('26')
    save('instances/'+k26+'.json',inst)
    np.savez(model(k26),**p)
def draw(name):
    folder,k=cases[name]
    holdout.rare40=k
    holdout.long_run()
    breadth.sample(k,1768100+rep.index(name)*100,folder,model(k))
def check(name):
    folder,k=cases[name]
    if name=='18new':
        prev=breadth.folder
        try:
            breadth.folder=folder
            return breadth.check(k)
        finally:breadth.folder=prev
    # The local 26 trial has four mode shells. Pad only for the eight-shell
    # pressure helper. The checkpoint and measured wavefunction are unchanged.
    old=size_checks.delta_fn
    def pad(x):return np.pad(x,(0,8-len(x)))
    try:
        size_checks.delta_fn=lambda cand,ref:old({j:pad(v) for j,v in cand.items()},pad(ref))
        return size_checks.checks(k,model(k),folder,dict(primary=np.load(model(k))['p']))
    finally:size_checks.delta_fn=old
def measure(name,generate=False):
    folder,k=cases[name]
    if generate:ev.run(k,folder,model(k))
    return ev.measure(k,np.load(Path(folder,k+'_arms.npz'))['z'],folder,model(k))
def load(name):
    folder,k=cases[name]
    pth={'29pol':Path(folder,'parameters.npz'),'37pol':Path('models',k,'params.npz'),
         '42local':Path('../HEG2D-tangent/models',k+'_close','params.npz')}.get(name,model(k))
    p=dict(np.load(pth))
    p.setdefault('cutoff',np.array(box(k)[3]/2))
    return json.loads(Path('instances',k+'.json').read_text()),p,np.load(Path(folder,k+'.npz'))['rows']
def screen(name):
    orig=check_action.load
    try:
        check_action.load=load
        return check_action.screen(name)
    finally:check_action.load=orig
if __name__=='__main__':
    arg=sys.argv[1]
    if arg=='setup':setup()
    elif arg in rep:draw(arg)
    elif arg=='report':save('crossed.json',{name:measure(name,True) for name in rep})
    elif arg=='check':
        save('crossed_checks.json',{name:check(name) for name in rep})
        save('cross_filter_checks.json',{name:screen(name) for name in cases})
    elif arg=='score':
        for name in list(cases)+['26','21']:
            save('action/'+name+'.json',action.score(name,True))
