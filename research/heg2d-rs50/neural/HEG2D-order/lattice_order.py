# SPDX-License-Identifier: Apache-2.0
"""All Bravais lattices of index 26 on the unit square torus."""
import numpy as np
from pathlib import Path
from nodebase import potential,N,L
import json
root=Path('order')
def lattices():
    for a in [1,2,13,26]:
        d=N//a
        for b in range(a):
            Q=np.array([[a,0],[b,d]])
            y=np.array([[i,j] for i in range(a) for j in range(d)])@np.linalg.inv(Q.T)
            yield Q,np.ascontiguousarray(y%1.)
def reduce_basis(Q):
    a,b=Q
    while True:
        if a@a>b@b:a,b=b,a
        n=int(np.rint((a@b)/(a@a)))
        if n==0:break
        b=b-n*a
    return np.array([a,b if a@b>=0 else -b])
def generate():
    rows=[]
    for q,x in lattices():
        a,b=reduce_basis(q)
        assert abs(round(np.linalg.det([a,b])))==26
        val=potential(x)*1.e6/(N*L)
        rows.append(dict(energy=val,short=[a@a,b@b,(a-b)@(a-b)],H=q.tolist(),Q=[a.tolist(),b.tolist()]))
    return sorted(rows,key=lambda d:d['energy'])
if __name__=='__main__':
    rows=generate()
    (root/'lattices.json').write_text(json.dumps(rows,indent=2,default=int))
    for r in rows[:14]:print(round(r['energy'],4),np.array(r['short']).tolist(),r['Q'],r['H'])
