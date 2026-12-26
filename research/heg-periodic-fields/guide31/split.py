"""Post-hoc influence check for batch 5 crystal twist 11. Never change the headline."""
import numpy as np
from report31 import load_arm,tag
from order import geometry
from stats31 import read,write,summarize,ratio_rows,combine


def check():
    z=read('C5t11')
    _,_,x,y,_=load_arm('C',5,1)
    w,e=y[:,:,0],y[:,:,1]
    star=geometry(128)[1]['Bragg']
    power=np.array([(abs(np.exp(1j*(q@star.T)).mean(1))**2).mean(1) for q in x])
    vals=dict(E=ratio_rows(e,w),Bragg=ratio_rows(power,w))
    pieces=[]
    for i in range(2):
        h=summarize({k:v[:,4096*i:4096*(i+1)] for k,v in vals.items()})
        pieces.append(h['stats'])
    full=read('gap345')
    out=dict(half=pieces,original=z['stats']['E'],gap=full['all']['E']['gap'])
    for k in vals:
        d=pieces[0][k]['value'][0]-pieces[1][k]['value'][0]
        assert abs(d-z['stats'][k]['time'][0])<1e-7
    def change(stat):
        return combine([((1 if p=='G' else -1)/6,
                        stat if (p,i,t)==('C',5,1) else read(tag(p,i,t))['stats']['E'])
                        for i in (3,4,5) for p in 'GC' for t in (0,1)])
    # Use only the common block sizes. Do not compare these dependent alternatives as independent.
    out['usingHalf']=[change(a['E']) for a in pieces]
    out['withoutBatch5']=read('gap34')['all']['E']['gap']
    print('sensitivity',*[v['value'] for v in out['usingHalf']],out['withoutBatch5']['value'])
    write('sensitivity',out)


if __name__=='__main__':
    check()
