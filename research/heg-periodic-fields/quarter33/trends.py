# SPDX-License-Identifier: Apache-2.0
"""Exploratory common time contrasts, with identical-duration checks."""
from pathlib import Path
import numpy as np
import argparse
from audit11 import OUT,read,write,compare,prior
from drift import aggregate,contrast,to_dict,close,audit
from check import keep,receipt,sha


def run():
    _,seen=prior()
    for j in (1,2):
        keep(read(OUT/f'batch{j}/C11.json'),seen)
    src=[Path(k) for k in ('shape33/batch1','shape33/batch2','pulse33/fresh',
                          'quarter33/batch1','quarter33/batch2')]
    for folder in src:
        for f,h in receipt(folder/'manifest.sha256').items():
            assert sha(Path(f))==h
    cells={}
    for name in ('G10','G11','C10','C11'):
        rows=[]
        for s in (src if name=='C11' else src[:3]):
            r=read(s/(name+'.json'))
            audit(r['block'],r)
            rows.append(np.array(r['block']['chunks']))
        cells[name]=rows
    def group(jobs):
        def panel(transform):
            return to_dict(aggregate([(a,contrast(transform(m),'time')) for a,m in jobs]))
        return dict(full=panel(lambda x:x),first8192=panel(lambda x:x[:,:16]),
                    last8192=panel(lambda x:x[:,-16:]),
                    firstLastQuarter=panel(lambda x:np.concatenate((x[:,:x.shape[1]//4],x[:,-(x.shape[1]//4):]),1)))
    def mean(rows):
        return [(1/len(rows),r) for r in rows]
    a={k:group(mean(m[:3])) for k,m in cells.items()}
    a['allC11']=group(mean(cells['C11']))
    a['freshC11']=group(mean(cells['C11'][3:]))
    a['C11vsPeers']=group(mean(cells['C11'][:3])+[(-1/9,r) for k,m in cells.items() if k!='C11' for r in m])
    w=read(OUT/'weak.json')
    for k,v in [('weak0','weak'),('gain','raw'),('gainPrice','price')]:
        close(a['allC11']['full'][k][:2],np.array(w['all']['time'][v])*(-1 if k=='weak0' else 1,1))
    for name,x in a.items():
        print(name,*[np.round(x['full'][k][:3],6).tolist() for k in ('gain','gainPrice','weak0','B')])
    return a

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--write',action='store_true')
    args=ap.parse_args()
    result=run()
    if args.write:
        write(OUT/'trends.json',result)
    else:
        compare(result,read(OUT/'trends.json'))
