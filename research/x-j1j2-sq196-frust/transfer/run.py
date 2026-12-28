"""Independent chains with matching host preparation. Run in a fresh directory."""
import argparse
import ctypes as ct
import hashlib
import json
import os
from pathlib import Path
import sys
import time

import numpy as np

here=Path(__file__).resolve().parent
sys.path.insert(0,os.environ.get('SQ_CODE',str(here)))
import pair, geometry as cells, second


def sample(args):
    raw=np.load(args.state,allow_pickle=False)
    l,m,b,j=cells.cell(str(raw["name"]))
    cell=pair.Cell(l*m,b,j,raw['f'])
    assert 4<=cell.N<=384 and len(b)==len(j) and args.scale>=0
    tw=raw["tw"].copy()
    assert tw[6]==0
    C,n,h=args.chains,args.steps,args.chains//2
    assert C%2==0 and h<=len(raw['x']) and 0<=args.mix<=1
    seed=args.seed
    fn=ct.CDLL(str(here/('reference.so' if args.reference else 'mix.so'))).mixed
    i,ip,dp,d=ct.c_int,pair.ip,pair.dp,ct.c_double
    fn.argtypes=[i,i,ip,ip,dp,dp,ip,ip,dp,i,ct.c_long,i,i,i,ip,dp,ip,dp,dp,d,d,d]
    fn.restype=None
    shape=(C,n)
    o=np.full((*shape,6),np.nan)
    xs=np.empty((*shape,cell.N),np.int32)
    basis=np.full(shape,np.nan)
    a=np.zeros((C,7))
    nr=second.near(cell,-1)
    wall,cpu=time.monotonic(),time.process_time()
    x=np.concatenate((raw['x'][:h],cell.start(h,seed))).astype(np.int32)
    x,*_=cell.run(x,pair.factor(.2,tw[1],tw[2]),700+seed,200,1,1,0)
    host=time.process_time()-cpu
    if args.trap:
        spin=json.loads(Path(args.trap).read_text())['draws']['1']['spins']
        x[:]=[1 if c=='+' else -1 for c in spin]
    fn(cell.N,len(b),cell.bi,cell.bj,cell.J,cell.f,*nr,tw,C,900+seed,args.burn,n,
       args.thin,x,o,xs,a,basis,args.mix,args.scale,args.quadratic)
    info=dict(vars(args),sha256=hashlib.sha256(Path(args.state).read_bytes()).hexdigest(),
              cpu=time.process_time()-cpu,wall=time.monotonic()-wall,host=host)
    if a[:,5].any() or not np.isfinite(o).all() or not np.isfinite(basis).all():
        raise ValueError("non-finite sample or singular host")
    with open(args.out,'xb') as f:
        np.savez_compressed(f,info=json.dumps(info),o=o,xs=xs.astype(np.int8),a=a,basis=basis)
    assert not a[:,5].any() and np.isfinite(o).all() and (xs.sum(2)==0).all()
    e=o[...,4]/cell.N
    y=np.sort(abs(e.ravel()-np.median(e.ravel())))[::-1]
    print(args.out, 'E,SE',pair.mean_se(e),'varN',e.var()*cell.N,
          'alpha',[round(1/np.log(y[:k]/y[k]).mean(),3) for k in [int(np.sqrt(e.size)),e.size//100] if k],
          'accepted',a[:,2:4].sum()/C/n/cell.N/args.thin,'cpu',round(info['cpu'],2),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('state')
    p.add_argument('out')
    p.add_argument('seed',type=int)
    p.add_argument('mix',type=float)
    for key,default in dict(chains=32,steps=200,burn=40,thin=2,scale=.8,quadratic=.64).items():
        p.add_argument('--'+key,type=type(default),default=default)
    p.add_argument('--reference',action='store_true')
    p.add_argument('--trap')
    sample(p.parse_args())
