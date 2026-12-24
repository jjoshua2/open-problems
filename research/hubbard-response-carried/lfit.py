"""fits on the local features (loc.cpp). groups: which channels, shells, whether the stripe position matters. held-out energies by chains"""
import sys,glob,re,numpy as np,fit
SH=[(0,0),(1,0),(0,1),(2,0),(1,1),(0,2)]; NC=dict(oo=7,zz=7,xx=7,yy=7,ox=10,oz=6,n=10,x=10,z=6,hop=16,hi=16,hj=16,ph=10); O=np.r_[0,np.cumsum(list(NC.values()))]; NM=list(NC); D9=NM[:9]; T6=NM[:6]; L=96
def groups(nf,ncl,ch=D9,dist=1,iso=True,pos=False,flat=(),filt=None):
    """iso: x and y bonds share numbers; pos: channels (or True) that depend on the place in the stripe; flat: channels with one number instead of a table"""
    lab=-np.ones((nf,ncl,6,128),int); n=0
    for F in range(nf) if filt is None else filt:
        seen={}
        for k,(a,b) in enumerate(SH):
            if a+b>dist: continue
            key=(a+b,min(a,b)) if iso else (a,b)
            for c in ch:
                i=NM.index(c)
                if a+b==0 and i>8: continue
                for y in range(ncl):
                    q=(key,c,y if (pos is True or (pos and c in pos)) else 0)
                    if q not in seen: seen[q]=n; n+=1 if c in flat else NC[c]
                    lab[F,y,k,O[i]:O[i+1]]=seen[q]+(0 if c in flat else np.arange(NC[c]))
    return lab.ravel(),n
if __name__=='__main__':
    F,H,e,ch=fit.load(sys.argv[1]); nf=F.shape[1]//(4*6*128); print('n',len(e),'E0',e.mean()/L,'var/L',e.var()/L); regs=[.003,.01,.03,.1,.3]
    for spec in sys.argv[2:]:
        lab,n=groups(nf,4,**eval(f'dict({spec})')); A,B=fit.reduce(F,lab,n),fit.reduce(H,lab,n); E,s,w=fit.cv(A,B,e,ch,regs); print(f'{spec:40s} K {n:4d} '+' '.join(f'{r}:{a*1e5:+.0f}({b*1e5:.0f},ess{x:.2f})' for r,a,b,x in zip(regs,E,s,w)),flush=True)
