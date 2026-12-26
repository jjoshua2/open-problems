"""Historical out-of-fit comparisons of the linear rule across sizes and densities."""
import sys
import numpy as np
from stats31 import write
from transfer import arm,table


def run(n,r):
    if (n,r)!=(128,31):
        for stage in ('U','V'):
            for phase in 'GC':
                for t in range(2):
                    arm(phase,stage,t,n,r)
    return table(['U','V'],n,r)


def summary(cells):
    ans={}
    for n,r in cells:
        v=run(n,r)
        a={k:{p:v['all'][k][p]['value'] for p in ('G','C')} for k in
           ('SmoothGain','PoolGain','AwayGain','PoolOverSmooth','AwayOverSmooth')}
        a.update(minSigned=v['minSigned'],minDelete=v['minDelete'],minOverlap=v['minOverlap'])
        ans[f'{n}r{r}']=a
        print(n,r,*(np.round(a['PoolOverSmooth'][k],4) for k in 'GC'),flush=True)
        write('panel',ans)


if __name__=='__main__':
    summary([(n,r) for n in map(int,sys.argv[1:]) for r in (31,32,30,33)])
