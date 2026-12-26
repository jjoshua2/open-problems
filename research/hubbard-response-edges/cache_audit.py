"""Recompute all archived baseline and translated energies used for window/edge tests."""
import csv
import numpy as np
from sampler import State,load
from joint import data

def inputs(ly,seed):
    x,y,rows,m=data(ly,seed)
    if seed in (701,735,791):
        with np.load('runs.npz') as z:
            key=f'{ly}_{seed}_'
            X=z[key+'x_X']
            if seed==701: x=z[key+'o']
    else:
        with np.load(f'{ly}_{seed}_fresh.npz') as z: X=z['X']
    Y=X[rows,np.arange(X.shape[1])].copy()
    for h in (2,3):
        Y[(*np.indices(rows.shape),m[...,h].astype(int))]^=m[...,4].astype(np.int8)
    return (X,x),(Y,y)

def main():
    with open('cache-audit.csv','w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(['ly','seed','side','shift','count','different','max_log','max_sign','max_energy'])
        failures=0
        for ly in (32,16):
            st=State(load(ly))
            for seed in (1613 if ly==32 else 1619,933,735,791,701):
                (X,x),(Y,y)=inputs(ly,seed)
                for b in range(x.shape[-2]):
                    both=b<y.shape[-2]
                    Q=np.concatenate([X,Y]) if both else X
                    v=st.shift(Q,b,True)
                    for side,a,g in [('x',v[:len(X)],x),('y',v[len(X):],y)]:
                        if len(a)==0:continue
                        d=abs(a-g[...,b,:]).reshape(-1,3)
                        n=int(np.any(d!=0,axis=1).sum())
                        failures+=int(np.any(d>[1e-8,0,1e-9]))
                        line=[ly,seed,side,b,len(d),n,*map(float,d.max(0))]
                        out.writerow(line)
                        print(*line,flush=True)
                    f.flush()
    assert failures==0, failures
if __name__=='__main__':main()
