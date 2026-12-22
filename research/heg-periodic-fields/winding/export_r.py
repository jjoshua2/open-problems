from ablate import *
import rtrial,trials
def export(tag):
    h=inputs(tag);a=h.a;rec=trials.record(tag)
    p=np.array(readout('newR'+tag)['p'])
    nodes=p[h.i:h.i+3];assert nodes[0]==nodes[2]==0
    d=-(np.array(h.lin['projection'])@nodes)[:-4]
    data=np.load(cache/('triBase'+tag+'.npz'))
    n=len(data['f'])//2;w=data['base'].ravel()[:n];c=w@data['f'][:n,:-4]/w.sum()
    rec['offset']-=d@c;rec['coeff']=d[:30]+rec['coeff']
    a,b,m,x,y,z=d[30:36]
    rec['W']=np.array(rec['W'])+[[a,x/2,y/2],[x/2,b,z/2],[y/2,z/2,m]]
    rec['charge']=d[36:]+rec['charge'];rec['node']=nodes
    return rec
if __name__=='__main__':
    tags=['mixS74','slopeS114'];store('rweights',{tag:export(tag) for tag in tags})
    for tag in tags:
        y=bank('newR'+tag);f=rtrial.make_square(y.shape[-1]//2-3)
        errlog=max(abs(f(30*v[7:])[1]-v[0]) for v in y[:,17])
        print(tag,errlog);assert errlog<1.e-7
