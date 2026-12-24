import numpy as np
from scipy.optimize import curve_fit
D=[(1,58,.900,.012),(5,26,.736,.017),(5,58,.700,.012),(20,26,.617,.018),(20,42,.667,.018),(20,58,.643,.024),(30,74,.649,.013),(50,26,.539,.012),(50,42,.586,.013),(50,58,.461,.010)]
D=np.array(D)
for lab,d in (('all',D),('without 58/5 and 58/50 (not singlets)',D[~((D[:,1]==58)&((D[:,0]==5)|(D[:,0]==50)))])):
    r,a,s=d[:,0],d[:,2],np.hypot(d[:,3],.02)
    print(lab)
    for n,f,p0 in (('A - B ln rs',lambda r,A,B:A-B*np.log(r),(.9,.08)),('1/(1+c rs^p)',lambda r,c,p:1/(1+c*r**p),(.1,.5)),('A rs^-p',lambda r,A,p:A*r**-p,(.9,.1)),('1/(1+c sqrt rs)',lambda r,c:1/(1+c*r**.5),(.1,)),('constant',lambda r,c:c+0*r,(.6,))):
        p,C=curve_fit(f,r,a,p0,sigma=s,absolute_sigma=True);print('  %-16s'%n,np.round(p,4),np.round(np.sqrt(np.diag(C)),4),'chi2 %.1f/%d'%((((a-f(r,*p))/s)**2).sum(),len(r)-len(p)),'rs10: %.3f rs30: %.3f'%(f(10.,*p),f(30.,*p)))
