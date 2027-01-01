# SPDX-License-Identifier: Apache-2.0
"""Attribution sensitivity for every chain deletion on fixed group labels."""
from pathlib import Path
import argparse
import numpy as np
from audit11 import OUT,read,sha,close,write,compare
from groups import CENTER,component,se
from drift import jack,KEYS

def controls(a):
    card=read(a['card'])
    assert sha(Path(a['card']))==a['sha']
    u=np.array(a['sums'])
    m=np.array(card['block']['chunks'])
    halves=[]
    for g,b in zip(np.split(u,2,axis=1),np.split(m,2,axis=1)):
        x=g.sum(1)
        expected=np.vstack(jack(b))
        v=component(x)
        for k in ('B','gain','gainPrice','price'):
            close(v[k].sum(1),expected[:,KEYS.index(k)])
        # Substitute a second fixed center, -29210 instead of -29220.
        z=x.copy()
        z[:,:,2:4]-=10*x[:,:,:2]
        alt=component(z)
        old=x[:,:,1].sum(0)
        v['oldMass']=np.vstack((old,old-x[:,:,1]))
        v['oldMass']/=v['oldMass'].sum(1,keepdims=True)
        v['alt']=alt['gainPrice']
        close(v['alt'],v['gainPrice']-10*(v['oldMass']-v['mass']))
        close(v['alt'].sum(1),expected[:,KEYS.index('gainPrice')])
        halves.append(v)
    return halves


def summarize(samples):
    def part(label,idx,k):
        u=[]
        for L,R in samples:
            z=L[k]-R[k] if label=='time' else (L[k] if label=='early' else R[k])
            u.append(z[:,idx].sum(1))
        return [np.mean([z[0] for z in u]),np.linalg.norm([se(z[1:]) for z in u])/len(u)]
    return {name:{side:{k:part(side,idx,k) for k in ('mass','oldMass','count','gainPrice','alt','B')}
                  for side in ('early','late','time')}
            for name,idx in [('ordinary',[0]),('negative',[1,3]),('hard',[2,3]),('other',[1,2,3])]}


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--write',action='store_true')
    args=ap.parse_args()
    src=read(OUT/'parts2.json')
    assert src['center']==CENTER==-29220. and len(src['inputs'])==5
    a=[controls(r) for r in src['inputs']]
    out={k:summarize(g) for k,g in [('original',a[:2]),('strong',a[2:3]),('new',a[3:])]}
    path=OUT/'centers.json'
    if args.write:
        write(path,out)
    else:
        compare(out,read(path))
    for name,z in out.items():
        print(name,'other rows, gainPrice time contribution at both centers',
              z['other']['time']['gainPrice'],z['other']['time']['alt'])
