# python3 fit5.py CELL OUT SAMPLED_COEF|pack ESSMIN DIR...  : linear method over the linear features and backflow, step chosen on held-out walkers.
# Same method as fit4.py of N-07, with the quadratic form cached, so a fit takes seconds.
import sys, os, numpy as np, eg
from ana import load, groups, rew
from scipy.linalg import eig
def main(cell,out,cf,em,dirs):
    g=eg.load(cell); c0,eta0=eg.coefs(g,cell,cf); A=load(dirs); gi=groups(A['w']); N=len(gi); G=A['G']; Gf=G.reshape(-1,eg.NF); mv=lambda v:(Gf@v).reshape(N,eg.NF); u=1e6/g.n
    bf0=g.bf.copy(); SP=False; Gc0=mv(c0); E0=u*(A['V']-.5*(A['l']@c0+Gc0@c0)); l0=A['h']@c0
    m=rew(A,E0,0*l0,gi); print(f'sampled state {m[0]:.2f} +- {m[1]:.2f} sd {E0.std():.1f} n {N}',flush=True)
    half=[np.flatnonzero(gi%2==0),np.flatnonzero(gi%2==1)]; hg=[np.unique(gi[h],return_inverse=True)[1] for h in half]; hj=[rew(A,E0[h],0*E0[h],q) for h,q in zip(half,hg)]
    SH=(1e-1,3e-2,1e-2,3e-3,1e-3,3e-4,1e-4,3e-5,1e-5,1e-6); AL=(1.,.6,.3)
    def run(free,ue,q,label):
        xe=list(range(8*g.ns)) if ue else []; ne=len(xe)
        free=np.array(free); c=c0.copy(); c[34]=q; Gc=Gc0+G[:,:,34]*(q-c0[34]); E=u*(A['V']-.5*(A['l']@c+Gc@c)); l=A['h']@c; nf=len(free); n=nf+ne
        w=np.exp(2*(l-l0)-np.max(2*(l-l0))); O=A['h'][:,free]; dE=-.5*u*(A['l'][:,free]+2*Gc[:,free])
        if ue: O=np.c_[O,A['oe'][:,xe]]; dE=np.c_[dE,A['dEe'][:,xe]]
        RID=np.zeros(n); RID[:nf][free>=eg.NL]=2e-2*(50/g.rs)   # keeps weakly determined three-electron strengths small
        def solve(s,shifts):
            W=w[s]/w[s].sum(); o=O[s]-W@O[s]; sc=np.sqrt(W@o**2)+1e-300; o=o/sc; d=dE[s]/sc; e=E[s]-W@E[s]; S=np.eye(n+1); oW=o*W[:,None]; S[1:,1:]=oW.T@o; H=np.zeros((n+1,n+1)); f=oW.T@e; H[1:,0]=f; H[0,1:]=f+W@d; H[1:,1:]=(oW*e[:,None]).T@o+oW.T@d; r=[]
            for sh in shifts:
                Hs=H.copy(); Hs[1:,1:]+=sh*u*np.eye(n)+np.diag(RID/(sc**2+1e-20)); ev,vec=eig(Hs,S+np.diag(np.r_[0,1e-8*np.ones(n)])); ok=(np.abs(ev.imag)<1e-6*np.abs(ev.real)+1e-9)&(np.abs(vec[0])>.05*np.linalg.norm(vec,axis=0))
                if not ok.any(): r.append(None); continue
                k=np.argmin(np.where(ok,ev.real,1e99)); v=vec[:,k].real; r.append(v[1:]/v[0]/sc)
            return r
        D=[solve(h,SH) for h in half]; res=None
        for i,sh in enumerate(SH):
            if D[0][i] is None or D[1][i] is None: continue
            T=[]
            for k in (0,1):   # step from half k, tested on the other half; the energy is quadratic in the step
                h=half[1-k]; d=np.zeros(eg.NF); d[free]=D[k][i][:nf]; Gd=mvh[1-k](d); e1=-.5*u*(A['l'][h]@d+2*Gc[h]@d); e2=-.5*u*(Gd@d); l1=A['h'][h]@d
                if ue: e1=e1+A['dEe'][h][:,xe]@D[k][i][nf:]; l1=l1+A['oe'][h][:,xe]@D[k][i][nf:]
                r=[]
                for a in AL:
                    m1,_,ess,j=rew(A,E[h]+a*e1+a*a*e2,l[h]-l0[h]+a*l1,hg[1-k]); m0,_,_,j0=hj[1-k]; dj=j-j0; r.append((m1-m0,((len(j)-1)/len(j)*((dj-dj.mean())**2).sum())**.5,ess))
                T.append(r)
            for q_,a in enumerate(AL):
                t=[T[0][q_],T[1][q_]]; m=.5*(t[0][0]+t[1][0]); s=.5*np.hypot(t[0][1],t[1][1]); ess=min(t[0][2],t[1][2])
                if ess>em and (res is None or m+s<res[0]+res[1]): res=(m,s,ess,sh,a)
        if res is None: print(label,'none'); return None
        dc=solve(np.arange(N),[res[3]])[0]*res[4]; c1=c.copy(); c1[free]+=dc[:nf]; ex=np.zeros(16); ex[xe]=dc[nf:]; e1=np.r_[eta0[0],eta0[1]]+ex*np.tile(eg.etascale(g),2)
        print(f'{label:18s} Q {q:.2f} held-out gain {res[0]:+.2f} +- {res[1]:.2f} ESS {res[2]:.2f} shift {res[3]:.0e} step {res[4]}',flush=True); return res[0]+res[1],c1,e1.reshape(2,8),bf0   # compared by gain plus one error, so a noisy step does not win
    def mk(h):
        def f(d):   # G d on one half, without copying G
            o=np.empty((len(h),eg.NF)); B=500
            for i in range(0,len(h),B): o[i:i+B]=(G[h[i:i+B]].reshape(-1,eg.NF)@d).reshape(-1,eg.NF)
            return o
        return f
    mvh=[mk(h) for h in half]
    ij=[(a,b) for a in range(12) for b in range(a,12)]; lin=[33,35]+list(range(37,eg.NL))+list(range(1,33)); tri=list(range(eg.NL,eg.NF))
    if g.ns==1: lin=[f for f in lin if not (9<=f<17 or 25<=f<33)]; tri=[eg.NL+k for k,(a,b) in enumerate(ij) if a%2==0 and b%2==0]
    best=None
    for lab,f,ue in (('linear+eta',lin,1),('all',lin+tri,1)):
        for q in (0.,):   # the displacement cost stays at zero: left free it turns negative, which is unsafe under compression
            r=run(f,ue,q,lab)
            if r and (best is None or r[0]<best[0]): best=r
    np.savez(out,ct=g.ct,c=best[1],eta=best[2],bf=best[3]); print('saved',out,np.round(best[1][33:eg.NL],2).tolist(),'tri',np.abs(best[1][eg.NL:]).max().round(3),'eta0',(best[2]/eg.etascale(g))[:,0].round(4))
main(sys.argv[1],sys.argv[2],sys.argv[3],float(sys.argv[4]),sys.argv[5:])