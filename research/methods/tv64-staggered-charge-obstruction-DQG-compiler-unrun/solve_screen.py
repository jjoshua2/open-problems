"""Optional unrun numerical screen; never a certified lower. Requires existing numpy/scipy/cvxpy/SCS."""
import argparse,json,math
from collections import defaultdict
import numpy as np
from scipy.sparse import coo_matrix
import cvxpy as cp
p=argparse.ArgumentParser();p.add_argument('system');p.add_argument('output');p.add_argument('--seconds',type=int,default=480);a=p.parse_args()
if not 1<=a.seconds<=480: raise ValueError("bounded numerical pilot")
with open(a.system,encoding='utf8') as f:
    h=json.loads(next(f)); dims=h['summary']['Ddimensions']
    keys=['g:'+str(i) for i in range(64)]+[f'D:{K}:{i}:{j}' for K,d in enumerate(dims) for i in range(d) for j in range(i,d)]
    idx={k:i for i,k in enumerate(keys)}; n=len(keys); x=cp.Variable(n)
    blocks=defaultdict(list)
    def append(name,K,i,j,terms):
        d=dims[K] if name!='G' else 64
        for k,v in terms:
            blocks[(name,K)].append((i+j*d,idx[k] if k!='1' else n,v))
            if i!=j: blocks[(name,K)].append((j+i*d,idx[k] if k!='1' else n,v))
    for line in f:
        q=json.loads(line); K,i,j=q['K'],q['x'],q['y']
        if q['type']=='D/Q':
            append('D',K,i,j,q['D']);append('Q',K,i,j,q['Q'])
        else: append('G',K,i,j,q['G'])
    assert len(blocks)==192
z=cp.hstack([x,1]); constraints=[]; psd=[]
for (name,K),terms in sorted(blocks.items()):
    d=dims[K] if name!='G' else 64
    r,c,v=zip(*terms); A=coo_matrix((v,(r,c)),shape=(d*d,n+1)).tocsr()
    C=cp.reshape(A@z,(d,d),order='F')>>0
    psd.append((name,K,C));constraints.append(C)
lo=x[:64]>=0; hi=1-x[:64]>=0
number=cp.sum(x[:64])-32==0
r=[];c=[];v=[]
for i,terms in enumerate(h['contractions']):
    for k,val in terms:r.append(i);c.append(idx[k]);v.append(val)
contract=coo_matrix((v,(r,c)),shape=(64,n)).tocsr()@x==0
constraints += [lo,hi,number,contract]
f=np.zeros(n)
for k,(a0,b0) in h['energy']['kinetic']:f[idx[k]]+=(a0+b0*math.sqrt(2))
for k,(a0,b0) in h['energy']['interactionNumerator']:f[idx[k]]+=(a0+b0*math.sqrt(2))/64
prob=cp.Problem(cp.Minimize(f@x),constraints)
prob.solve(solver=cp.SCS,eps_abs=1e-6,eps_rel=1e-6,max_iters=5000,time_limit_secs=a.seconds,verbose=True)
out={'status':str(prob.status),'reported_total':float(prob.value) if prob.value is not None and np.isfinite(prob.value) else None,'scope':'NUMERICAL ONLY'}
if x.value is not None and all(C.dual_value is not None for _,_,C in psd) and all(C.dual_value is not None for C in [lo,hi,number,contract]):
    arrays={f'{name}_{K}':C.dual_value for name,K,C in psd}
    arrays.update(x=x.value,lo=lo.dual_value,hi=hi.dual_value,number=np.array(number.dual_value),contract=contract.dual_value)
    np.savez_compressed(a.output+'.npz',**arrays)
with open(a.output+'.json','x') as f:json.dump(out,f,indent=2)
print(out)
