# SPDX-License-Identifier: Apache-2.0
"""Absolute power vs one common normalization and vs per-mesh intercepts."""
from residual_audit import *
def results():
    rows=[]
    for k in ['s14','s22','s30','s42','t14','t22','t30','s9','t19','t31','t19r30','s21']:
        n,tri,r=[int(np.load(root/(k+'.npz'))[f]) for f in ['n','tri','r']]
        if k in ['t31','t19r30','s21']:
            d=readfile(folder/(k+'_polar.json'))['bare']
            if not d['admit']:continue
        else:d=readfile(root/(k+'_results.json'))
        a=d['gains']['interaction']
        if a['admit']:rows.append((k,n,tri,r,*a['value']))
    # Only cells with repeated densities identify a within-geometry slope.
    sets={}
    for k,n,tri,r,y,e in rows:sets.setdefault(k[0]+str(n),[]).append((r,y,e))
    total=weight=0.
    cells={}
    for k,v in sets.items():
        if len(v)<2:continue
        r,y,s=np.array(v).T
        w=(y/s)**2
        x=np.log(30/r)
        u=x-np.average(x,weights=w)
        b=w@(u*np.log(y))
        h=w@(u*u)
        total+=b
        weight+=h
        cells[k]=[b/h,1/np.sqrt(h)]
    return dict(rows={k:[r,y,e,(y-150*(10/r)**(4/3))/e] for k,n,t,r,y,e in rows},
                shared=fit(*zip(*(a[3:] for a in rows))),by_cell=cells,within=[total/weight,1/np.sqrt(weight)])
if __name__=='__main__':
    print(results())
    save(folder/'all.json',results())
