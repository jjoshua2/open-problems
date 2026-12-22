"""Move the cap ahead of shrinkage and test on saved trajectories, without recomputing curvature."""
from base import *
from coupled import *
def compare(id,j):
    a=readout('svd'+id+str(j));m=Parent(id);probe(m)
    y=bank(('q' if j==0 else 'j'+str(j-1))+id);test=y[3*len(y)//4:]
    p=m.p if j==0 else np.array(getj('steps'+id)[j-1]['params'])
    b=a['models'];ratio=b['shrink']['scale']/b['joint']['scale']
    cap=min(1.,1./ratio);v=p+cap*(np.array(b['shrink']['params'])-p)
    row=pair(m,v,test)
    if cap<1:
        row['vsShrink']=difference(m,test,np.array(b['shrink']['params']),v)
        row['vsJoint']=difference(m,test,np.array(b['joint']['params']),v)
    else:
        row['vsShrink']=[0.,0.];row['vsJoint']=b['shrink']['vsjoint']
    row['rateRatio']=ratio;row['params']=v
    save('cap'+id+str(j),row)
    print(id,j,round(ratio,3),np.round(row['gain'],3),np.round(row['vsShrink'],3),flush=True)
if __name__=='__main__':
    for id in sys.argv[1:]:
        for j in (2,0,1):compare(id,j)
