"""New samples at both endpoints. Hold the profile from coeff.py fixed and test its slope."""
from coeff import *
def run(id):
    a=setup_case(id);c,G,b,H=geometry(a,samples(a))
    key='coupled' if a.n==54 else 'big';pool=read('fit'+id)
    tag='profileB90' if a.n==54 else 'P30'+id
    old=get('verify'+tag)['row']
    paths=[]
    for label in ['P30',key]:
        v,d=project(a,c,G,b,'P30',['G'] if label=='P30' else ['G','R','GR','GP','RP'],5.6 if label=='big' else 4.5)
        paths.append((label,d))
    par=np.stack([a.convert(old['t']),pool[key]['t'],pool['P30']['t'],paths[0][1],paths[1][1]])
    off=np.array([old['offset'],pool[key]['offset'],pool['P30']['offset'],-c@paths[0][1],-c@paths[1][1]])
    K=5.e5/a.n/a.r**2;out={}
    for j,source in enumerate(['guideS114' if id=='S114' else 'pilot'+id,'mix'+id]):
        meta=500 if source.startswith('guide') else read(source)['c']
        y=bank(source)[:,::(2 if source.startswith('guide') else 1)];e=y[:,:,5]
        x=y[:,:,7:].reshape(-1,a.n*a.d);F=[];Q=[]
        for i in range(0,len(x),72):
            q=par@a.source(x[i:i+72]);F.append(q[:,:,0]+off);g=q[:,:,1:];Q.append(K*(g@g.transpose(0,2,1)))
        f=np.concatenate(F).reshape(*e.shape,5);A=np.concatenate(Q).reshape(*e.shape,5,5)
        out[source]={}
        for ix,(label,d) in enumerate(paths):
            p=f[:,:,2-ix];z=f[:,:,3+ix];old=f[:,:,j];t=pool[label]['opt']
            def calc(tau):
                u=p+tau*z;r=1/np.hypot(1.,u);J=-u*r**3
                q=np.zeros_like(f);g=np.zeros_like(f);qq=np.zeros_like(f)
                g[:,:,j]=-1/np.hypot(1.,old);g[:,:,2-ix]+=r;g[:,:,3+ix]=tau*r
                q[:,:,2-ix]=J*z;q[:,:,3+ix]=r+tau*J*z
                qq[:,:,2-ix]=(2*u*u-1)*r**5*z*z;qq[:,:,3+ix]=tau*qq[:,:,2-ix]+2*J*z
                w=np.exp(2*(np.arcsinh(u)-np.arcsinh(old)))/(meta+y[:,:,3]);w/=w.mean()
                def dot(a,b):return np.einsum('...i,...ij,...j->...',a,A,b)
                def m(z):return leave(w*z)/leave(w)
                L=e+dot(g,g);O=z*r;P=J*z*z
                b=m(O*L)-m(O)*m(L)+m(dot(g,q))
                h=m(dot(q,q))+m((2*O**2+P)*L)-m(2*O**2+P)*m(L)-4*m(O)*(m(O*L)-m(O)*m(L))
                h+=4*(m(O*dot(g,q))-m(O)*m(dot(g,q)))+m(dot(g,qq))
                return m(L),b,h,1/(w*w).mean()
            val,grad,h,ess=calc(0.)
            train=read('accuracy')[id+label]['heldRoot'][0]
            new=calc(train-t)[0]
            rec=dict(frozen=t,ess=ess,root=err(t-grad/h),slope=err(grad),H=err(h),test= train,gain=err(val-new))
            print(source,label,np.round([t,*rec['root'],*rec['gain']],6),flush=True)
            out[source][label]=rec
    write('station'+id,out)
if __name__=='__main__':
    for k in ['B90','S114','S74']:run(k)
