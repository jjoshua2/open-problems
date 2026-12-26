"""Affine witness checks away from the two-dimensional strip containing the first crossing."""
from first_nodes import reduced,Trial
from fractions import Fraction as R
import sys,csv
import numpy as np
from analyze import save

def outer(make=False):
    if not __debug__:raise RuntimeError('Assertions required')
    data=list(reduced())
    v=Trial(data[0])
    if make:
        best={}
        for t,u,key in [(.5,1.8,'early'),(.65,3.4,'left')]:
            v.low(t,u)
            best[key]=v.integer()
        np.savez_compressed('first_outer.npz',**best)
    w=np.load('first_outer.npz')
    with open('sat_six.csv') as f:r=list(csv.DictReader(f))
    assert np.array_equal(data[1][1],[int(a['leader']) for a in r])
    six=np.array([int(a['integer']) for a in r],np.int64)
    cases=[
      ('early',0,w['early'],[(0,0,-1290),(1,0,-1320),(0,2,-1200),(1,3,-1200)]),
      ('left',0,w['left'],[(0,2,-1200),(1,3,-1200),(1,4,-1175)]),
      ('wedge',1,six,[(0,6,-1140),(1,7,-1130),(1,9,-1120)]),
      ('right',1,six,[(0,4,-1152),(0,6,-1140),(1,7,-1130)])]
    out=[]
    for key,s,v,knots in cases:
        _,ids,T,Y,W,d=data[s]
        assert v.dtype==np.int64 and max(v)<2**46 and min(v)>-2**46
        dot=lambda x,y:sum(int(a)*int(b) for a,b in zip(x,y))
        n=dot(v,W*v)
        A=R(dot(v,T@v),20*n)
        B=R(dot(v,Y@v),20*n)
        D=R(dot(v,d*W*v),n)
        for t,u,k in knots:
            margin=R(k,100)-A-t*B-u*D
            print(key,t,u,float(margin),flush=True)
            out.append(dict(trial=key,t=t,U=u,floor=R(k,100),margin=margin))
    assert all(row['margin']>0 for row in out)
    save('first_outer.csv',out)
if __name__=='__main__':outer('--generate' in sys.argv)
