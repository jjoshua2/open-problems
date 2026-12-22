"""Stationarity and conditional uncertainty at the prediction. Projection is frozen on training chains."""
from coeff import *
def independent(a,data,c,v,d,t):
    e,F,Q=split(data,1)
    U=np.stack([a.t,v,d],1)
    x,y,z=np.moveaxis((F-c)@U,2,0);A=U.T@(Q@U)
    old=x+a.offset+a.t@c;u=y+t*z+a.offset+a.t@c
    w=np.exp(2*(np.arcsinh(u)-np.arcsinh(old)))
    r=1/np.hypot(1.,u);j=-u*r**3
    g=np.stack([-1/np.hypot(1.,old),r,r*t],-1)
    q=np.stack([np.zeros_like(r),j*z,j*z*t+r],-1)
    qq=np.stack([np.zeros_like(r),(2*u*u-1)*r**5*z*z,(2*u*u-1)*r**5*z*z*t+2*j*z],-1)
    def dot(a,b):return np.einsum('...i,...ij,...j->...',a,A,b)
    def m(f):return leave(w*f)/leave(w)
    L=e+dot(g,g);O=r*z;P=z*z*j
    b=m(O*L)-m(O)*m(L)+m(dot(g,q))
    h=m(dot(q,q))+m((2*O**2+P)*L)-m(2*O**2+P)*m(L)-4*m(O)*(m(O*L)-m(O)*m(L))
    h+=4*(m(O*dot(g,q))-m(O)*m(dot(g,q)))+m(dot(g,qq))
    return dict(heldRoot=err(t-b/h),heldSlope=err(b),heldH=err(h))
def main():
    out={};rows=[]
    for id in ['S74','S114','B90']:
        a=setup_case(id);data=samples(a);c,G,b,H=geometry(a,data)
        fit=read('fit'+id);rows+=list(fit.values())
        for key in ['P30','big' if id!='B90' else 'coupled']:
            v,d=project(a,c,G,b,'P30',['G'] if key=='P30' else ['G','R','GR','GP','RP'],5.6 if key=='big' else 4.5)
            z=fit[key];t=z['methods']['secondNewton']['t']
            assert abs(z['t']-v-d*z['opt']).max()<1e-8
            rec=independent(a,data,c,v,d,t)
            out[id+key]=dict(pred=t,**rec)
            print(id,key,t,rec,flush=True)
    out['aggregate']={}
    for key in rows[0]['methods']:
        d=[abs(v['methods'][key]['t']-v['opt']) for v in rows]
        out['aggregate'][key]=dict(max=max(d),mae=np.mean(d),median=np.median(d),maxTrainLoss=max(v['methods'][key]['trainLoss'] for v in rows))
    write('accuracy',out)
if __name__=='__main__':main()
