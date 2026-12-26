"""Effective mass from near-exact total energies of two closed shells (54 and 114 electrons, same method), against the plain and trained states."""
import sys
from mass import *
AF={0.5:((3220870,20),(3484530,80)),1:((529670,20),(598770,60)),2:((-14290,30),(4870,60))}
D26={0.5:None,1:(0.9495,.0043),2:(0.9521,.0035)}
for rs,(a,b) in AF.items():
    t=bulk(3,rs,0)[0]*rs*rs; x=[(hf(3,'sc',n,n//2,n//2)[0]-t)*1e6/rs**2 for n in(54,114)]; s=[sm(3,'sc',n,0.0,rs) for n in(54,114)]
    l=((b[0]-s[1])-(a[0]-s[0]))/(x[1]-x[0]); e=np.hypot(a[1],b[1])/abs(x[1]-x[0])
    print('rs %-4g AFQMC 54,114: L %.4f(%.4f) -> m*/m %.4f(%.4f)   diagrammatic %s   smooth shifts %.0f %.0f shells %.0f %.0f'%(rs,l,e,1/l,e/l**2,D26[rs],s[0],s[1],x[0],x[1]))
    # sensitivity: 10 % error of the smooth difference
    d=0.1*(s[1]-s[0])/(x[1]-x[0]); print('        a 10%% error in the smooth part would move L by %.4f'%abs(d))
rs=1; print('trained states same pair:',end=' ')
for nm,D in (('plain',SJ),('trained',BF)):
    for rs in(1,5,10):
        if 54 in D[rs] and 114 in D[rs]:
            pass
B={1:{54:(530090,30),114:(599798.2,21.6)},5:{54:(-78961,5),114:(-75802.8,2.7)},10:{54:(-54389,2),114:(-53564.8,1.1)}}
for nm,D in(('plain',SJ),('trained',B)):
    for rs in(1,5,10):
        t=bulk(3,rs,0)[0]*rs*rs; x=[(hf(3,'sc',n,n//2,n//2)[0]-t)*1e6/rs**2 for n in(54,114)]; s=[sm(3,'sc',n,0.0,rs) for n in(54,114)]
        a,b=D[rs][54],D[rs][114]; l=((b[0]-s[1])-(a[0]-s[0]))/(x[1]-x[0]); e=np.hypot(a[1],b[1])/abs(x[1]-x[0]); d=0.1*(s[1]-s[0])/(x[1]-x[0]); print(nm,'rs',rs,'L %.4f(%.4f) m*/m %.4f(%.4f)  10%% smooth: %.4f'%(l,e,1/l,e/l**2,abs(d)))
