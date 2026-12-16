# SPDX-License-Identifier: Apache-2.0
"""Development sweeps only. Diagnostics on arms do not certify the search."""
from arc_path import *
from refine_dev import step
from response import matrix
def row(t,b,idx,reg):
    d,h=response(*move(t,b))
    v=step(d,h,idx,reg)
    return v,-d@v-v@h@v
def view(source,steps):
    ref=cost(*bank(source,16),vec(16))
    out={}
    for j in steps:
        t=bank(source,j)
        b=vec(j)
        out[j]={}
        for key,ix,reg in [('coef',slice(4),.01),('amps',slice(10),.02),('local',slice(4,28),.2),('all',slice(None),.2),('noSpin',np.r_[0:10,16:25,28:36],.1)]:
            v,est=row(t,b,ix,reg)
            y=cost(*t,b+v)
            arm=describe(y)
            g=compare(ref,y)
            eig=np.linalg.eigvalsh(matrix((b+v)[:4]))
            out[j][key]=dict(v=v,est=est,arm=arm,gain=g,eig=eig)
            print(j,key,np.round([est,*g['value'],arm['ess']],3),g['admit'],np.round((b+v)[:4]*8/j,3),eig.round(2))
    return out
if __name__=='__main__':save(root/'search.json',view('tilt',[12,16,18,20,22,24,28,32]))
