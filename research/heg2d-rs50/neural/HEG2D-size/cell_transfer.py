# SPDX-License-Identifier: Apache-2.0
"""Separate the directional derivative from the price of a copied correction."""
from cell_cross import *
def estimate():
    data=json.loads((root/'scan.json').read_text())['tri']
    out={}
    for m,key in [(16,'old'),(24,'fit')]:
        label=str(m)+key
        t=get('tri42',m,key)
        q=get('metric',m,key)
        d,A=response(*t)
        e,B=response(*q)
        rows={}
        for k in ['radial','low','four','six','angular']:
            v=np.array(data[label][k]['v'])
            a,b=v@A@v,v@B@v
            size=np.sqrt(a/b)
            assert size<=1.5
            y=saving(q,size*v)
            rows[k]=dict(source=[-d@v,a],target=[-e@v,b],matched=size,gain=y)
            print(label,k,np.round([-d@v,a,-e@v,b,size,*y['value']],3),y['admit'])
        out[label]=rows
    return out
if __name__=='__main__':save(root/'transfer.json',estimate())
