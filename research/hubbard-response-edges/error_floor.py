"""Use competing variational energies as a lower bound on a solver's error."""
from pathlib import Path
import numpy as np
from collections import defaultdict
import csv,sys
from analyze import save

def read(path):
    with open(path) as f:return list(csv.DictReader(f))
def key(r):return r['graph'],int(r['U'])
def run(old):
    gaps={key(r):r for r in read('gap_cases.csv')}
    cases=read('new_solutions.csv')+read(old/'data'/'predictions.csv')
    trials=defaultdict(list)
    for r in read('spin_trials.csv'):trials[key(r)].append(r)
    assert len(cases)==len(trials)==len({key(r) for r in cases})==273
    out=[]
    for r in cases:
        g,u=key(r);v=trials[g,u]
        k=float(r['K2']);n=int(r['N'])
        assert sum(t['S']=='0' for t in v)==1
        assert abs(float(next(t['K2'] for t in v if t['S']=='0'))-k)<1.e-8
        tag=r.get('part','new')
        raw=float(r['start'] if tag=='new' else gaps[g,u]['start_only'])
        pred={'raw':raw}
        for name,label in [('parent','parent'),('scan','K2')]:
            best=min(float(t[label]) for t in v)
            pred[name]=max(raw,(k-best)/n)
        err=(k-float(r['exact']))/n
        assert err>0 and (k-min(float(t['K2']) for t in v))/n<=err+1.e-10
        assert min(abs(p-err) for p in pred.values())<=abs(raw-err)+1.e-10
        assert all(abs(p-err)<=abs(raw-err)+1.e-10 for p in pred.values())
        out.append(dict(group=tag,graph=g,U=u,actual=err,**pred))
    save('error_floor.csv',out)
    report=[]
    for group in ['train','test','new','test+new']:
        z=[r for r in out if r['group'] in group.split('+')]
        col=lambda k:np.array([r[k] for r in z])
        y=col('actual')
        for k in ['raw','parent','scan']:
            p=col(k);q=np.maximum(y/p,p/y)
            r=dict(group=group,method=k,N=len(z),changed=int((p>col('raw')+1.e-10).sum()),
                   catch=int((p>2*col('raw')).sum()),within_two=int((q<=2).sum()),
                   mae=abs(y-p).mean(),worst_factor=q.max(),max_under=(y/p).max())
            print(group,k,*list(r.values())[2:],flush=True)
            report.append(r)
    save('error_floor_summary.csv',report)
if __name__=='__main__':run(Path(sys.argv[1]) if len(sys.argv)>1 else Path('../hubbard-shell-sectors'))
