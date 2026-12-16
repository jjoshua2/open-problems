# SPDX-License-Identifier: Apache-2.0
"""Fit on one geometry and apply the exact update, without calibration, on another."""
from cell_score import *
from arc_path import move,response
from refine_dev import step
families=dict(radial=range(4,10),flat=range(10,16),spin=range(22,28),low=range(28,34),
              four=range(34,37),six=range(37,40),angular=range(28,40),pairspin=[*range(4,10),*range(22,28)],
              shape=[*range(4,16),*range(22,40)],local=[*range(4,10),*range(22,40)])
def get(name,m,key):
    return move(bank(name,m),vector(source(name)[1],m,key))
def update(t,ix,reg):
    d,H=response(*t)
    v=step(d,H,np.array(ix),reg)
    return v,-d@v-v@H@v
def saving(t,v,ok=True):
    return compare([t[0],cost(*t,v)],{0:1,1:-1},ok)
def study(name,other):
    out={}
    for m,key in [(16,'old'),(16,'fit'),(24,'fit'),(32,'fit')]:
        t=get(name,m,key)
        u=get(other,m,key)
        d,h=response(*t)
        q,k=response(*u)
        results={}
        print(name,m,key,'--> ',other)
        for tag,idx in families.items():
            v,expected=update(t,idx,.1)
            a=saving(t,v)
            b=saving(u,v)
            results[tag]=dict(v=v,expected=expected,source=a,target=b)
            print(tag,np.round([expected,*a['value'],*b['value']],3),a['admit'],b['admit'],flush=True)
        out[str(m)+key]=results
    return out
if __name__=='__main__':save(root/'scan.json',dict(tri=study('tri42','metric'),square=study('metric','tri42')))
