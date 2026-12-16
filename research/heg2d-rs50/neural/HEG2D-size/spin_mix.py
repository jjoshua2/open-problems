# SPDX-License-Identifier: Apache-2.0
"""Matched charge and width controls on the same positions."""
import spin_run as run
from spin_run import *
from base import weights
def probe(n):
    j=key(n)
    a=mb.read(j)
    ref=mb.evaluate(a,np.array(profiles()['flat']))
    out={}
    for tag in ['flat','normal','neutral','third']:
        z=np.array(profiles()[tag])
        out[tag]={}
        for c in [-.5,-.25,0,.25,.5,.75,1.]:
            z[2]=c
            b=mb.evaluate(a,z)
            pair=diag([ref,b],{0:1,1:-1}) if tag!='flat' or c else {}
            arm=pj.describe(b)
            out[tag][str(c)]=dict(arm=arm,gain=pair,ok=bool(arm['ok'] and pj.describe(ref)['ok'] and (not pair or pj.valid(pair))))
        print(n,tag,np.round([t['gain'].get('value',[0,0]) for t in out[tag].values()],2).T,[c for c,t in out[tag].items() if not t['ok']])
    return out
if __name__=='__main__':
    activate()
    save(folder/'mix.json',{n:probe(n) for n in labels[1:]})
