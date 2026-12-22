"""Retrospective coefficient transplant with all compensators recomputed in the destination metric.
Keep the old parent at zero and vary only the compensated scalar coefficient."""
from screen import *
def run(tag):
    h=prepare(tag);z=np.load(cache/('triBase'+tag+'.npz'))
    rec=load('project'+tag)['assess']
    amp=lambda q:np.r_[rec[q]['step'],rec[q]['offset']]
    alpha=amp('cage')[-3]
    p=(amp('cage')-amp('pairs'))/alpha
    assert abs(p[-3]-1)<1.e-10
    F=z['f'];n=len(F)//2;F=F[n:]
    w=z['base'].ravel()[n:];E=z['E'].ravel()[n:];Q=bank('triGram'+tag)[n:]
    u=F@h.t+h.offset;v=F@p[:-1]+p[-1];z0,d0,_=gate2(u,0)
    T=np.stack([h.t,p[:-1]],1);A=T.T@(Q@T)
    def score(t):
        z1,d1,_=gate2(u+t*v,0)
        W=w*np.exp(2*(z1-z0));B=np.c_[d1-d0,t*d1]
        g=np.einsum('ni,nij,nj->n',B,A,B)
        return leave((W*(E+g)).reshape(8,-1))/leave(W.reshape(8,-1))
    a,b=[load('project'+s)['assess']['cage']['extraCoeff'][2] for s in ('mixS74','slopeS114')]
    results={}
    for key,t in [('74',a),('114',b),('near',-1/32),('own',alpha)]:
        d=score(0)-score(t)
        results[key]=dict(c=t,gain=err(d),vsOwn=err(score(alpha)-score(t)))
        print(tag,key,t,np.round(err(d),6),np.round(err(score(alpha)-score(t)),6),flush=True)
    save('coefficient'+tag,dict(tangent=p,rows=results))
if __name__=='__main__':
    for k in ['mixS74','slopeS114','slopeB90']:run(k)
