"""What a trained backflow + three-body state should reach on the 3D cubes: plain 1998 energy minus a gain linear in the shell term.
Fitted on the well trained cells, applied to the others, with leave-one-out."""
import sys
from mass import *
BF[10][54]=(-54389,2); BF[5][54]=(-78961,5); BF[1][54]=(530090,30)
SJ[20]={54:(-31946,3) if False else None,66:(-31515,5),114:(-31390,5),162:(-31350,5),246:(-31375,5)}
SJ[20]={k:v for k,v in SJ[20].items() if v}
OURS={(66,1):(572036,184),(66,5):(-76487,98),(66,10):(-53772.6,15),(162,10):(-53505.7,21),(66,20):(-31656,23),(114,20):(-31526,14),(162,20):(-31514,18)}
sh=lambda n,rs:(hf(3,'sc',n,n//2,n//2)[0]-bulk(3,rs,0)[0]*rs*rs)*1e6/rs**2
for rs,tr in ((1,[54,114,162,246]),(5,[54,114,162,246]),(10,[54,114,246])):
    x=np.array([sh(n,rs) for n in tr]); g=np.array([SJ[rs][n][0]-BF[rs][n][0] for n in tr]); s=np.array([np.hypot(SJ[rs][n][1],BF[rs][n][1]) for n in tr])
    c,cov,chi=fit(g,np.array([np.ones(len(g)),x]).T,s)
    print('rs',rs,'gain = %.0f(%.0f) + %.3f(%.3f)*shell  chi2 %.2f/%d'%(c[0],cov[0,0]**.5,c[1],cov[1,1]**.5,chi,len(tr)-2),'residuals',np.round(g-c[0]-c[1]*x,0))
    c3,cov3,chi3=fit(g,np.array([np.ones(len(g)),x,1/np.array(tr,float)]).T,s); print('   with a smooth 1/N term: slope %.3f(%.3f)  chi2 %.2f/%d'%(c3[1],cov3[1,1]**.5,chi3,len(tr)-3))
    c4,cov4,chi4=fit(g,np.array([np.ones(len(g)),1/np.array(tr,float)]).T,s); print('   1/N term alone: chi2 %.0f/%d'%(chi4,len(tr)-2))
    for i,n in enumerate(tr):
        m=[j for j in range(len(tr)) if j!=i]
        if len(m)<2: continue
        c2,cov2,_=fit(g[m],np.array([np.ones(len(m)),x[m]]).T,s[m]); p=c2[0]+c2[1]*x[i]; sp=np.sqrt(cov2[0,0]+2*x[i]*cov2[0,1]+x[i]**2*cov2[1,1]); print('   leave out %d: predicted energy %.0f(%.0f) found %.0f(%.0f)'%(n,SJ[rs][n][0]-p,np.hypot(sp,SJ[rs][n][1]),*BF[rs][n]))
    for (n,r),o in OURS.items():
        if r==rs:
            X=sh(n,rs); p=c[0]+c[1]*X; sp=np.sqrt(cov[0,0]+2*X*cov[0,1]+X*X*cov[1,1]); e=SJ[rs][n][0]-p; se=np.hypot(sp,SJ[rs][n][1]); print('   -> %d electrons should reach %.0f(%.0f), now %.0f(%.0f): %.0f(%.0f) better, %.2f%%'%(n,e,se,o[0],o[1],o[0]-e,np.hypot(se,o[1]),100*(o[0]-e)/abs(e)))
print('rs 20: 246 e gain',SJ[20][246][0]+31749.9,' 66',SJ[20][66][0]+31656,' 114',SJ[20][114][0]+31526,' 162',SJ[20][162][0]+31514,' shells',[round(sh(n,20),1) for n in (54,66,114,162,246)])
