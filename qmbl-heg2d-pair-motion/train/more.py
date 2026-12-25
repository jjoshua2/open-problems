"""more.py: the pair-motion state with extra terms that are zero at start (which kind of term is missing?), plain JAX.
hm, hv, ht: amplitude, phase and quadrupole factor of every plane wave of the determinants, linear in the features of all stages, by shell of k
pm: the pair-motion functions f0, f2 times a linear function of the last features of both electrons
ml, md: pair factor with messages: sum_j B(r_ij) h_j . w  and  sum_ij B(r_ij) h_i * h_j (same feature), last stage, by spin relation
mx: backflow with messages: sum_j B(r_ij) r_ij (h_j . w), added after the last stage"""
import sys
from shared import *
from model import *
from state import LAW_B,LAW_S,LAW_TOP,law_table
class More(Model):
    def __init__(s,c,dt=jnp.float64):
        super().__init__(c,dt);assert 2*c.nup==c.n
        h=np.asarray(s.k[0]);k=np.concatenate([np.zeros((1,2)),h,-h]);s.kk=jnp.asarray(k,dt);n2=np.round((k**2).sum(1)*(c.L/2/np.pi)**2).astype(int);v=sorted(set(n2));s.sh=jnp.asarray([v.index(q) for q in n2]);s.nsh=len(v);s.lt=law_table(c.nup,c.n-c.nup)
    def zero(s):
        c=s.c;a,l=s.nsh-1,c.layers;return dict(hm=np.zeros((a,l*c.H)),hv=np.zeros((a,l*c.Av)),ht=np.zeros((a,l*c.At)),pm=np.zeros((2,c.K,c.H)),ml=np.zeros((2,c.K,c.H)),md=np.zeros((2,c.K,c.H)),mx=np.zeros((2,c.K,c.H)))
    def logext(s,p,e,x):
        c=s.c;n=c.n;nu=c.nup;x=x.reshape(n,2)/c.rs;X=x;U=0.;hprev=None;keep=[]
        for l in range(c.layers):
            d=X[:,None]-X[None];d=d-c.L*jax.lax.stop_gradient(jnp.round(d/c.L));r2=jnp.where(s.off,jnp.sum(d*d,-1),1.);B=radial0(r2,s.Lc,c.K);Bs=B*s.ms[...,None];Bo=B*s.mo[...,None]
            if l==0:
                r=jnp.sqrt(r2);cu=jnp.maximum(1-r2/s.Lc**2,0.)**3;U=U-.5*jnp.sum(cu*(s.ms*c.rs/3*s.F[0]*jnp.exp(-r/s.F[0])+s.mo*c.rs*s.F[1]*jnp.exp(-r/s.F[1])))
                ph=X@s.G.T;C=jnp.cos(ph);S=jnp.sin(ph);rc=C.sum(0);rs_=S.sum(0);U=U+jnp.sum(p['pw'][s.gi]*(rc**2+rs_**2))/n;xi=(S*rc-C*rs_)@(s.G*(p['pwb'][s.gi]/n)[:,None])
                rc,rs_=(C*s.sz).sum(0),(S*s.sz).sum(0);U=U+jnp.sum(p['sw'][s.gi]*(rc**2+rs_**2))/n;xi=xi+s.sz*((S*rc-C*rs_)@(s.G*(p['swb'][s.gi]/n)[:,None]))
            else: xi=0.
            U=U+.5*jnp.sum(Bs.sum((0,1))*p['u' if l==0 else f'u{l}'][0]+Bo.sum((0,1))*p['u' if l==0 else f'u{l}'][1])
            t1=d[...,0]**2-d[...,1]**2;t2=2*d[...,0]*d[...,1];contr=lambda T:(jnp.einsum('ijk,ij->ik',Bs,T),jnp.einsum('ijk,ij->ik',Bo,T));s0=Bs.sum(1),Bo.sum(1);vx=contr(d[...,0]);vy=contr(d[...,1]);ta=contr(t1);tb=contr(t2)
            app=lambda q,w:q[0]@w[0]+q[1]@w[1];ss=app(s0,p[f'ws{l}']);V=jnp.stack([app(vx,p[f'wv{l}']),app(vy,p[f'wv{l}'])],-1);T=jnp.stack([app(ta,p[f'wt{l}']),app(tb,p[f'wt{l}'])],-1)
            qv=jnp.sum((p[f'P{l}']@V)*(p[f'Q{l}']@V),-1);qt=jnp.sum((p[f'Pt{l}']@T)*(p[f'Qt{l}']@T),-1);a=p[f'X1{l}']@V;b=p[f'X2{l}']@V;t=p[f'X3{l}']@T
            qx=t[...,0]*(a[...,0]*b[...,0]-a[...,1]*b[...,1])+t[...,1]*(a[...,0]*b[...,1]+a[...,1]*b[...,0]);h=jnp.tanh(jnp.concatenate([ss,qv,qt,qx]+([hprev] if l else []),-1)@p[f'W{l}'].T+p[f'b{l}']);U=U+jnp.sum(h@p[f'uh{l}'])
            xi=xi+jnp.stack([app(vx,p[f'eta{l}'][...,None])[:,0],app(vy,p[f'eta{l}'][...,None])[:,0]],-1);g=h@p[f'cv{l}'].T;tt=jnp.einsum('vt,ntb->nvb',p[f'ct{l}'],T);xi=xi+jnp.einsum('nv,nvb->nb',g,V)
            xi=xi+jnp.stack([jnp.sum(tt[...,0]*V[...,0]+tt[...,1]*V[...,1],1),jnp.sum(tt[...,1]*V[...,0]-tt[...,0]*V[...,1],1)],-1)
            if l==c.layers-1:
                BB=jnp.stack([Bs,Bo]);m=jnp.einsum('sijk,jh->sikh',BB,h);U=U+jnp.sum(m*e['ml'][:,None])+jnp.einsum('sikh,ih,skh->',m,h,e['md'])
                w=jnp.einsum('sijk,skh,jh->ij',BB,e['mx'],h);xi=xi+jnp.einsum('ij,ijb->ib',w,d)
            X=X+cap(xi);hprev=h;keep.append((h,V,T))
        H,Vv,Tt=[jnp.concatenate([k[j] for k in keep],1) for j in range(3)];w=lambda a:jnp.concatenate([jnp.zeros((1,a.shape[1]),a.dtype),a])[s.sh];k=s.kk
        A=1+H@w(e['hm']).T+(Tt[...,0]@w(e['ht']).T)*(k[:,0]**2-k[:,1]**2)+(Tt[...,1]@w(e['ht']).T)*2*k[:,0]*k[:,1];P=X@k.T+(Vv[...,0]@w(e['hv']).T)*k[:,0]+(Vv[...,1]@w(e['hv']).T)*k[:,1];M=A*jnp.exp(1j*P)
        la=U;F=[];HH=[];IV=[];Y=(X[:nu],X[nu:]);sl_=(slice(0,nu),slice(nu,n))
        for t in sl_:
            la=la+jnp.linalg.slogdet(M[t])[1];iv=jnp.linalg.inv(M[t]);IV.append(iv);z=M[t]*iv.T;F.append([jnp.real(jnp.sum(1j*k[:,a]*z,1)) for a in(0,1)]);HH.append([-jnp.real(jnp.sum(k[:,a]*k[:,b]*z,1)) for a,b in((0,0),(0,1),(1,1))])
        d=x[:nu,None]-x[None,nu:];d=d-c.L*jax.lax.stop_gradient(jnp.round(d/c.L));r2=jnp.sum(d*d,-1);B=radial0(r2,s.Lc,c.K);q=-jnp.expm1(-r2/.25)/r2
        flat_=F[0][0][:,None]*F[1][0]+F[0][1][:,None]*F[1][1];line=(d[...,0]*F[0][0][:,None]+d[...,1]*F[0][1][:,None])*(d[...,0]*F[1][0]+d[...,1]*F[1][1])*q-.5*q*r2*flat_
        hh=h[:nu,None]+h[None,nu:];O=jnp.sum((B@p['f0']+jnp.einsum('ijk,kh,ijh->ij',B,e['pm'][0],hh))*flat_+(B@p['f2']+jnp.einsum('ijk,kh,ijh->ij',B,e['pm'][1],hh))*line)
        dd=d[...,0]**2,2*d[...,0]*d[...,1],d[...,1]**2;tr=[u[0]+u[2] for u in HH];t=tr[0][:,None]+tr[1];al=sum(a*(p_[:,None]+q_) for a,p_,q_ in zip(dd,HH[0],HH[1]))*q-.5*q*r2*t;O=O+jnp.sum((B@p['e0'])*t+(B@p['e2'])*al)
        t=s.table(p['cl'].size);R=[jnp.exp(1j*(jnp.asarray(K,x.dtype)@y.T))@iv.T for K,y,iv in zip(t['K'],Y,IV)];O=O+jnp.sum(2*p['cl'][t['c']]*jnp.real(R[0][t['a'],t['k']]*R[1][t['b'],t['l']]))
        lt,Q=s.lt;u=4*np.pi/n;past=[]
        for w_,y,iv in zip(lt,Y,IV):
            r=(jnp.exp(1j*(jnp.asarray(w_['K']*2*np.pi/c.L,x.dtype)@y.T))@iv.T)[w_['a'],w_['k']];r=jnp.real(r)+1j*w_['s']*jnp.imag(r);past.append([jax.ops.segment_sum(jnp.exp(-b*u*w_['d']).astype(x.dtype)*r,w_['q'],len(Q)) for b in LAW_B])
        f=p['cq']@jnp.exp(-jnp.outer(jnp.array(LAW_S),u*(Q**2).sum(1))).astype(x.dtype)*2/(np.pi*n);O=O+sum(jnp.sum(f_*jnp.real(a*jnp.conj(b))) for f_,a,b in zip(f,*past))
        return la+jnp.log(jnp.abs(1+O))
