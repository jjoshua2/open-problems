# SPDX-License-Identifier: Apache-2.0
"""Compression stress test of the projections and the entire optimization interval."""
import numpy as np
import mode_bank as mb, predict25 as ft, projected as pj, check_action as ca, size_checks
from base import save
from replay import read

def screen(name):
    d=read('projected/'+name)
    vec=dict(origin=np.zeros(5),core=np.eye(5)[0],wave=np.eye(5)[1]/3,check=np.array([1,1/3,0,0,0]))
    vec.update(pj.params(name,d['predicted']['shift'],d['optimum']))
    for j in ('normal','doubled'):
        for t in [-1,1]:vec[j+str(t)]=vec[j+'_W']+t*np.eye(5)[1]
    m=np.stack(list(vec.values()))
    def shifts(x,k):
        f,g,_=mb.changes(x,k,mb.norm_change(name))
        return f@m.T,g@m.T
    act=ca.act
    old=act.dev,act.which,act.shifts,ca.load
    try:
        if name in pj.crossed.cases:ca.load=pj.crossed.load
        act.dev={}
        act.which=lambda k:list(vec)
        act.shifts=shifts
        return ca.screen(name)
    finally:
        act.dev,act.which,act.shifts,ca.load=old

if __name__=='__main__':
    save('state25_checks.json',{name:size_checks.checks(k,ft.file(k),ft.folder,dict(primary=np.load(ft.file(k))['p'])) for name,k in ft.tests.items()})
    save('projection_checks.json',{name:screen(name) for name in reversed(pj.allrows)})
