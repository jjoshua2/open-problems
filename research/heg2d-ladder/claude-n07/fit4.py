# python3 fit4.py RS OUT SAMPLED_COEF ESSMIN DIR...  : linear method over linear features + backflow, held-out selection
import sys, os, numpy as np, eg
from ana import load, groups, rew
from scipy.linalg import eig
rs,out,cf,em=float(sys.argv[1]),sys.argv[2],sys.argv[3],float(sys.argv[4]); g=eg.load(rs); g.layer(1.5); z=np.load(cf); c0=np.zeros(eg.NF); c0[:len(z['c'])]=z['c']; eta0=z['eta'] if 'eta' in z else np.array([g.q['eta_par'],g.q['eta_anti']])
A=load(sys.argv[5:]); gi=groups(A['w']); USE=os.environ.get('USE','lin,tri,eta').split(',')
def run(free,ue,q,label):
    c=c0.copy(); c[34]=q; E0,l0=g.energy(A,c0); E,l=g.energy(A,c); w=np.exp(2*(l-l0)-np.max(2*(l-l0))); nf=len(free); n=nf+(16 if ue else 0)
    O=A['h'][:,free]; dE=-.5e6/g.n*(A['l'][:,free]+2*np.einsum('wij,j->wi',A['G'][:,free],c))
    if ue: O=np.c_[O,A['oe']]; dE=np.c_[dE,A['dEe']]
    res=None; RID=np.zeros(nf+16); RID[:nf][np.asarray(free)>=eg.NL]=2e-2*(50/rs)   # keeps weakly determined three-electron strengths small
    K=gi.max()+1
    def solve(s,shifts):
        W=w[s]/w[s].sum(); o=O[s]-W@O[s]; sc=np.sqrt(W@o**2)+1e-300; o=o/sc; d=dE[s]/sc; e=E[s]; e0=W@e; S=np.eye(n+1); S[1:,1:]=(o*W[:,None]).T@o; H=np.zeros((n+1,n+1)); H[0,0]=0; f=(o*W[:,None]).T@(e-e0); H[1:,0]=f; H[0,1:]=f+W@d; H[1:,1:]=(o*(W*(e-e0))[:,None]).T@o+(o*W[:,None]).T@d
        r=[]
        for sh in shifts:
            Hs=H.copy(); Hs[1:,1:]+=sh*1e6/g.n*np.eye(n)+np.diag(RID[:n]/(sc**2+1e-20)); ev,vec=eig(Hs,S+np.diag(np.r_[0,1e-8*np.ones(n)])); ok=(np.abs(ev.imag)<1e-6*np.abs(ev.real)+1e-9)&(np.abs(vec[0])>.05*np.linalg.norm(vec,axis=0))
            if not ok.any(): r.append(None); continue
            k=np.argmin(np.where(ok,ev.real,1e99)); v=vec[:,k].real; r.append(v[1:]/v[0]/sc)
        return r
    def test(te,dc,a):
        c1=c.copy(); c1[free]+=a*dc[:nf]; T={k:A[k][te] for k in ('V','h','l','G')}; Et,lt=g.energy(T,c1)
        if ue: Et=Et+A['dEe'][te]@(a*dc[nf:]); lt=lt+A['oe'][te]@(a*dc[nf:])
        gg=np.unique(gi[te],return_inverse=True)[1]; m0,_,_,j0=rew(A,E0[te],0*Et,gg); m,s,ess,j=rew(A,Et,lt-l0[te],gg); dj=j-j0; return m-m0,((len(j)-1)/len(j)*((dj-dj.mean())**2).sum())**.5,ess
    SH=(1e-1,3e-2,1e-2,3e-3,1e-3,3e-4,1e-4,3e-5,1e-5,1e-6); half=[gi%2==0,gi%2==1]; D=[solve(h,SH) for h in half]
    for i,sh in enumerate(SH):
        if D[0][i] is None or D[1][i] is None: continue
        for a in (1.,.6,.3):
            t=[test(half[1-k],D[k][i],a) for k in (0,1)]; m=.5*(t[0][0]+t[1][0]); s=.5*np.hypot(t[0][1],t[1][1]); ess=min(t[0][2],t[1][2])
            if ess>em and (res is None or m<res[0]): res=(m,s,ess,sh,a)
    if res is None: print(label,'none'); return None
    dc=solve(np.ones(len(gi),bool),[res[3]])[0]*res[4]; c1=c.copy(); c1[free]+=dc[:nf]; e1=np.r_[eta0[0],eta0[1]]+(dc[nf:]*np.tile(eg.etascale(g),2) if ue else 0)
    print(f'{label:18s} Q {q:.2f} held-out gain {res[0]:+.2f} +- {res[1]:.2f} ESS {res[2]:.2f} shift {res[3]:.0e} step {res[4]}',flush=True); return res[0],c1,e1.reshape(2,8)
if __name__=='__main__':
    E0,l0=g.energy(A,c0); m=rew(A,E0,0*l0,gi); print(f'sampled state {m[0]:.2f} +- {m[1]:.2f} sd {E0.std():.1f} n {len(E0)}')
    lin=[33,35]+list(range(37,eg.NL))+list(range(1,33)); tri=list(range(eg.NL,eg.NF)); best=None; q0=c0[34]
    for lab,f,ue in (('linear',lin,0),('linear+eta',lin,1),('linear+tri',lin+tri,0),('all',lin+tri,1)):
        if ('eta' not in USE and ue) or ('tri' not in USE and len(f)>len(lin)): continue
        for q in sorted({q0,0.}):
            r=run(f,ue,q,lab)
            if r and (best is None or r[0]<best[0]): best=r
    np.savez(out,c=best[1],eta=best[2]); print('saved',out,np.round(best[1][33:eg.NL],2).tolist(),'tri',np.abs(best[1][eg.NL:]).max().round(3),'eta0',(best[2]/eg.etascale(g))[:,0].round(4))
