"""Model-free part: energy gained by the better state, against the free-electron shell term of the cell."""
import sys
from mass import *
from groups import byid
from audit2 import ours_total
import re
def gain(P,B,rs,Ns,dim,lat='sc'):
    t=bulk(dim,rs,0)[0]*rs*rs
    x=np.array([(hf(dim,lat,n,n//2,n//2)[0]-t)*1e6/rs**2 for n in Ns]); g=np.array([P[n][0]-B[n][0] for n in Ns]); s=np.array([np.hypot(P[n][1],B[n][1]) for n in Ns])
    c,cov,chi=fit(g,np.array([np.ones(len(g)),x]).T,s); return x,g,s,c,cov**.5,chi
if __name__=='__main__':
    BF[10][54]=(-54389,2); BF[5][54]=(-78961,5); BF[1][54]=(530090,30)   # Rios 2006, optimised backflow, variational
    for rs,Ns in ((1,[114,162,246]),(1,[54,114,162,246]),(5,[114,162,246]),(5,[54,114,162,246]),(10,[54,114,246])):
        x,g,s,c,e,chi=gain(SJ[rs],BF[rs],rs,Ns,3); print('3D rs %-3g N %-20s shell %-34s gain %-28s slope %.3f(%.3f) chi2 %.1f/%d'%(rs,Ns,np.round(x).astype(int),np.round(g).astype(int),c[1],e[1,1],chi,len(Ns)-2))
    # 2D: plain states of Kwon 1993 against our states and the best listed ones
    for rs in(1,5,10,20,30,50):
        K,O={}, {}
        for N in(26,42,58,74,90,114):
            i='HEG2D/square_%d_P_%d_%d_%g'%(N,N//2,N//2,rs)
            if i not in byid: continue
            r=[q for q in byid[i] if q['method']=='VMC' and q['ansatz']=='SJ' and ('Kwon' in str(q['ref']) and 'three-body' not in str(q['detail']) or (rs>=30 and 'Tanatar' in str(q['ref'])))]
            if r: K[N]=(r[0]['E']/N*1e6,(r[0]['s'] or 0)/N*1e6)
            o=ours_total(i); 
            if o: O[N]=(o[0]/N*1e6,o[1]/N*1e6)
        Ns=[n for n in K if n in O]
        if len(Ns)<3: print('2D rs',rs,'too few',Ns); continue
        x,g,s,c,e,chi=gain(K,O,rs,Ns,2,'square'); print('2D rs %-3g N %-24s shell %-30s gain %-34s +- %s slope %.3f(%.3f) chi2 %.1f/%d'%(rs,Ns,np.round(x).astype(int),np.round(g).astype(int),np.round(s).astype(int),c[1],e[1,1],chi,len(Ns)-2))
