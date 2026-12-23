"""Summaries of banks: python stats.py old74_331000 sym74_1 guide74_1 ..."""
from run import *
cuts=(2,4,8,16,32)
def near(c,x,v,med,lo=1.5,hi=3.):
    """Same identity for the field phi(q) grad log psi, phi=0 below lo*med and 1 above hi*med.
    div(psi^2 phi g)/psi^2 = phi (lap+2q) + 2 q phi'(q) h, h = second derivative of log psi along g.
    Its exact mean is zero too, but only configurations close to a node enter, so it is quiet."""
    K=c.K;q=v[...,3];t=np.clip((q/med-lo)/(hi-lo),0,1);phi=t*t*(3-2*t);dphi=6*t*(1-t)/((hi-lo)*med)
    out=phi*(v[...,4]+2*q);i=np.nonzero(dphi>0)
    X=x[i];step=1e-4/np.sqrt(q[i]/med)
    # log psi along the gradient. g comes from the native evaluator.
    b=c.g.draw(x=X);G=b[:,6:]+layer(c.g,c.c,c.order,X)[:,2:];U=G/np.sqrt((G*G).sum(1))[:,None]
    a=step[:,None]*U
    h=(16*(c.log(X+a)+c.log(X-a))-c.log(X+2*a)-c.log(X-2*a)-30*v[...,0][i])/(12*step**2)
    out[i]+=2*q[i]*dphi[i]*h
    return -K*out
def summary(name):
    n=int(''.join(ch for ch in name.split('_')[0] if ch.isdigit()));K=5e5/n/100
    z=np.load(bank/(name+'.npz'));v=z['v'];q=v[...,3];lap=v[...,4]
    w=1/(float(z['c'])+K*q) if z['c']>0 else np.ones_like(q)
    # local - (V + K q) = -K (lap + 2 q); its exact mean is zero.
    gap=-K*(lap+2*q);med=REF.setdefault(n,float(np.median(q)))
    a=dict(shape=q.shape,energy=ratio(w,v[...,1]),energy_grad=ratio(w,v[...,2]+K*q),gap=ratio(w,gap),q=ratio(w,q),
        q_median=med,log=ratio(w,v[...,0]),rhat_energy=rh(v[...,1]),rhat_log=rh(v[...,0]),
        ess=float(w.mean()**2/(w*w).mean()))
    a['tail']={str(m):ratio(w,q>m*med) for m in cuts}
    # Part of the kinetic mean carried by the tail.
    a['tail_energy']={str(m):ratio(w,K*q*(q>m*med)) for m in cuts}
    nn=near(Cell(n),z['x'],v,med);a['near']=ratio(w,nn);a['rest']=ratio(w,gap-nn)
    same=np.diff(q,axis=1)==0;hi=q[:,:-1]>4*med
    a['repeat_bulk']=float(same[~hi].mean());a['repeat_near']=float(same[hi].mean()) if hi.any() else None
    h=q.shape[1]//2
    a['gap_halves']=[ratio(w[:,:h],gap[:,:h]),ratio(w[:,h:],gap[:,h:])]
    a['gap_starts']=[ratio(w[::2],gap[::2]),ratio(w[1::2],gap[1::2])]
    return a
REF={74:175.,113:291.,114:270.}
if __name__=='__main__':
    for name in sys.argv[1:]:
        a=summary(name);save(name,a)
        f=lambda p:f'{p[0]:.4g}±{p[1]:.2g}'
        print(name,a['shape'],'E %.1f±%.1f'%tuple(a['energy']),'gap',f(a['gap']),'q',f(a['q']),'near',f(a['near']),'rest',f(a['rest']),'repeat %.3f %s'%(a['repeat_bulk'],a['repeat_near']),'rhat',round(a['rhat_energy'],4),round(a['rhat_log'],4),'\n   tail',{k:f(t) for k,t in a['tail'].items()},'\n   halves',*map(f,a['gap_halves']),'starts',*map(f,a['gap_starts']),flush=True)
