import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import argparse,time, csv
import numpy as np
from models import Model, gutz
from cases import train,test,targets
from paths import benchmark
from controls import intervention,control

def run_one(graph,dir_,part,overwrite=False):
    tag=graph.label()
    dst=Path(dir_)/part
    dst.mkdir(exist_ok=True,parents=True)
    result=dst/(tag+'.csv')
    if result.exists() and not overwrite: return tag+' cached'
    start=time.time()
    m=Model(graph)
    w2,q2,r2=m.solve(2)
    s,shell=m.slater()
    rows=[]
    for u in targets:
        w,v,res=m.solve(u)
        H=m.H(u)
        gvec=v[:,w-w[0]<1e-8]
        base=dict(part=part,graph=tag,N=m.N,per_spin=graph.n,dimension=len(m.d),U=u,exact=w[0],
            gap01=w[1]-w[0],ed_res=res,u2_res=r2,u2_gap=w2[1]-w2[0],free_gap=shell)
        for row in intervention(m,u,w2[0],q2[:,0],w,v):
            rows.append(dict(**base,**row))
        p,g=gutz(H,m.d,s)
        z=control(H,m,p,gvec)
        b=benchmark(m,H,p,save=dst/f'{tag}_{u}.npz')
        assert abs(z['K2']-b['K2'])<2e-8
        z.update(b)
        rows.append(dict(**base,host='SlaterG',g=g,**z))
        for row in rows[-3:]:
            for key in ['parent','K1','K2','K2F','K2G','path2','end2']:
                if key in row: assert row[key]>=w[0]-1e-7,(tag,key,row[key],w[0])
    with result.with_suffix('.writing').open('w') as f:
        writer=csv.DictWriter(f,fieldnames=list(dict.fromkeys(key for row in rows for key in row)))
        writer.writeheader();writer.writerows(rows)
    result.with_suffix('.writing').replace(result)
    return f'{tag} {time.time()-start:.2f} sec'
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('part',choices=['train','test'])
    ap.add_argument('--destination',default='work')
    ap.add_argument('--jobs',type=int,default=3)
    ap.add_argument('--overwrite',action='store_true')
    a=ap.parse_args()
    graphs=train if a.part=='train' else test
    with ProcessPoolExecutor(max_workers=a.jobs) as pool:
        futures=[pool.submit(run_one,s,a.destination,a.part,a.overwrite) for s in graphs]
        for task in as_completed(futures):
            print(task.result(),flush=True)
