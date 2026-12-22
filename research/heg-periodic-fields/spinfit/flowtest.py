"""Screen smooth charge displacements using signed local energies on each starting distribution."""
from run import *
def screen(id):
    a=initcase(id);m=model(a);p=pack(a,a.t,a.offset)
    z=bank(a.tag);y=z[:,::10]
    hit=readout('DsoftB90')['params'] if id=='B90' else None
    v=m.evalenergy(p,y[:2,:3])
    assert np.max(abs(v[2]-y[:2,:3,5]))<1.e-5
    out={}
    for name,shape in [('gauss',[-1.,0.,.3]),('damped',[2.5,1.5,.5]),('raw',[2.5,0,.3]),('sharp',[2.5,1.5,.05])]:
        row={};i=len(a.p)+1
        norm=.1 if name=='gauss' else .025 if name!='raw' else .0125
        q=p.copy();q[i:i+4]=[norm,*shape]
        if name in ['damped','gauss']:row['check']=fdcheck(m,q,y[0,0,7:])
        # Small differences and one near Gemini's reported optimum.
        for sc in [1.,-1.,.25,-.25,4. if name=='gauss' else 10.]:
            q[i]=sc*norm
            row[str(sc)]=dict(alpha=q[i],**pair(m,q,y))
        print(id,name,[(k,np.round(v['gain'],3).tolist(),round(v['ess'],3)) for k,v in row.items() if k!='check'],flush=True)
        out[name]=row;put('flow'+id,out)
if __name__=='__main__':
    for id in sys.argv[1:]:screen(id)
