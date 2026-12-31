"""Collect the finished runs of jobs*.txt into results.csv: instance_id, exact energy per site, error, bins."""
import collections,csv,glob,os
from fitse import energy
here=os.path.dirname(os.path.abspath(__file__)); runs=collections.defaultdict(list)
for jobs in sorted(glob.glob(here+'/jobs*.txt')):
    for l in open(jobs):
        model,LX,LY,edge,h,beta,warm,sweeps,bins,seed,name=l.split(); out=here+'/out_%s.txt'%name
        if not os.path.exists(out) or sum(1 for _ in open(out))<int(bins): continue          # not finished
        N=int(LX)*int(LY)
        i={'ising':'TFIsing/square_%d_%s_%s'%(N,edge,h),'afm':'Heisenberg/square_%d_%s'%(N,edge),'honey':'Heisenberg/honeycomb-%sx%s_%d_%s'%(LX,LY,2*N,edge)}[model]; runs[i].append(out)
with open(here+'/results.csv','w',newline='') as f:
    w=csv.writer(f); w.writerow(['instance_id','energy_per_site','sigma','bins','runs'])
    for i in sorted(runs):
        # runs of one cell differ in temperature, so fit each alone and average them by their errors
        e=[energy([o]) for o in runs[i]]; v=[x['low noise'] for x in e]; W=sum(1/s**2 for _,s in v); E=sum(a/s**2 for a,s in v)/W
        w.writerow([i,'%.7f'%E,'%.7f'%W**-.5,sum(x['bins'] for x in e),len(v)]); print('%-32s %.6f(%.0f)  runs %d  chi2 %.1f'%(i,E,W**-.5*1e6,len(v),sum((a-E)**2/s**2 for a,s in v)))
