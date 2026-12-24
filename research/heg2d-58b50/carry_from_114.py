# carry the refitted 114-electron rs 50 coefficients to 58 electrons: pair functions of distance, shells as functions of k
import sys; sys.path.insert(0,'/home/user/rf/claude-refits')
import numpy as np
from scipy.special import j0
rs=50.;N0,N1=114,58;A0,A1=[np.pi*n*rs**2 for n in(N0,N1)];L0,L1=A0**.5,A1**.5
z=np.load('/home/user/rf/claude-n07/c50_4.npz');q=dict(np.load('/home/user/rf/claude-n07/refit-114b50/params.npz'));c=z['c'].copy();eta=z['eta'];Lc0=float(q['cutoff']);Lc1=Lc0*L1/L0;print('Lc',Lc0,L0/2,Lc1,L1/2)
def B(r,Lc): x=r/Lc;m=(x<1)*(x-1)**3;return np.stack([m*(1+3*x)]+[m*x**(k+1) for k in range(1,8)],1)   # features 1..8
def cu(r,Lc,g): x=r/Lc;return -g*Lc*(x<1)*(x-1)**3*x
r0=(np.arange(20000)+.5)/20000*Lc0;h0=r0[1]-r0[0]
ft=lambda f,k:2*np.pi*h0*(f*r0*j0(k*r0)).sum()
us=B(r0,Lc0)@c[1:9]+cu(r0,Lc0,1/3);uo=B(r0,Lc0)@c[9:17]+cu(r0,Lc0,1.)
s=np.sqrt([1,2,4,5,8,9,10,13]);k0=2*np.pi/L0*s;k1=2*np.pi/L1*s
m=r0<Lc1;R=r0[m];wt=np.sqrt(R*np.exp(-(R/(.75*Lc1))**8)+1e-6*Lc1)
def fit(f,g):
    y=f[m]-cu(R,Lc1,g);D=np.c_[B(R,Lc1),np.ones(len(R))];a=np.linalg.lstsq(D*wt[:,None],y*wt,rcond=1e-10)[0];print('fit rms',np.sqrt(np.average((D@a-y)**2,weights=wt**2)),'const',a[8]);return a[:8]
a=[fit(us,1/3),fit(uo,1.)];n=[np.where(r0<Lc1,B(r0,Lc1)@a[i]+cu(r0,Lc1,g),0) for i,g in enumerate((1/3,1.))]
c1=c.copy();c1[1:9]=a[0];c1[9:17]=a[1]
for (p,q_,o) in ((17,1,'charge'),(25,-1,'spin')):
    f0=(us+q_*uo)/2;f1=(n[0]+q_*n[1])/2
    t=np.interp(k1,k0,c[p:p+8]*A0,right=0.);new=(t+np.array([ft(f0,k)-ft(f1,k) for k in k1]))/A1;print(o,'shells old',c[p:p+8].round(4),'new',new.round(4));c1[p:p+8]=new
sc0=lambda Lc:Lc**-3*Lc**-np.arange(8.)
def ef(r,Lc,e): x=r/Lc;return (x<1)*(x-1)**3*sum(e[l]*x**l for l in range(8))
E=[]
for i in(0,1):
    y=ef(r0,Lc0,eta[i]/sc0(Lc0))[m];D=np.stack([(R/Lc1-1)**3*(R/Lc1)**l for l in range(8)],1);b=np.linalg.lstsq(D*wt[:,None],y*wt,rcond=1e-10)[0];print('eta at 0',y[0],'max',abs(y).max(),'rms miss',np.sqrt(np.average((D@b-y)**2,weights=wt**2)));E.append(b*sc0(Lc1))
np.savez('/home/user/r58/start.npz',c=c1,eta=np.array(E))
sc=Lc1**3*Lc1**np.r_[0,np.arange(2,9)];np.savez('/home/user/r58/w/ent/58b50/params.npz',u_par=c1[1:9]/sc,u_anti=c1[9:17]/sc,eta_par=E[0],eta_anti=E[1],p=c1[17:25],ps=c1[25:33],cutoff=Lc1)
