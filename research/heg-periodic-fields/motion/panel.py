"""Run one fixed training family on separate direct streams."""
import argparse
import json
from pathlib import Path
from direct import settings,run
from readout import summary

CELLS=[(64,r) for r in range(30,34)]+[(128,r) for r in range(30,34)]


def sweep(stages,n,r,pattern,count):
    for i in stages:
        for p in "GC":
            for t in range(2):
                model=pattern.format(p=p,n=n,r=r)
                d=settings(p,n,r,i,t,model,count=count)
                k=d['name']
                path=Path('motion/data',k+'.json')
                if (path.exists() and Path('work/day',k+'.npz').exists()
                        and json.loads(path.read_text()).get('status')=='complete'
                        and (p=='G' or Path('work/grid','shift'+k+'.npz').exists())):
                    assert all(json.loads(path.read_text())['cfg'][f]==v for f,v in d.items())
                    continue
                run(d)
    summary(n,r,stages,True)


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('stages',nargs='+')
    a.add_argument('--count',type=int,default=8192)
    a.add_argument('--cell',nargs=2,type=int,action='append')
    a.add_argument('--model',default='mx{p}{n}r{r}Refit')
    args=a.parse_args()
    assert len(set(args.stages))==len(args.stages) and args.count>=1024
    assert all(z[0]!='X' and len(z)==2 for z in args.stages)
    for n,r in args.cell or CELLS:
        sweep(args.stages,n,r,args.model,args.count)
