"""Shell factor of the Hubbard model: how much of the free-electron finite-size effect survives at coupling U?"""
import numpy as np
def T0(Lx,Ly,nup,ndn,bx=0.0,by=0.0,t2=0.0):
    kx=2*np.pi*(np.arange(Lx)+bx)/Lx; ky=2*np.pi*(np.arange(Ly)+by)/Ly
    e=(-2*np.cos(kx)[:,None]-2*np.cos(ky)[None]-4*t2*np.cos(kx)[:,None]*np.cos(ky)[None]).ravel(); e.sort()
    gap=min((e[n]-e[n-1]) for n in {nup,ndn} if 0<n<len(e))
    return (e[:nup].sum()+e[:ndn].sum())/(Lx*Ly),gap
def bulk(n,t2=0.0,M=1200):
    k=2*np.pi*(np.arange(M)+.5)/M; e=(-2*np.cos(k)[:,None]-2*np.cos(k)[None]-4*t2*np.cos(k)[:,None]*np.cos(k)[None]).ravel(); m=int(round(n/2*M*M)); e.partition(m); return 2*np.sort(e[:m]).sum()/(M*M)
if __name__=='__main__':
    cells={0.875:[('4x4',4,4,-.741803,'exact'),('4x8',4,8,-.768337,'best'),('4x12',4,12,-.7662,''),('4x16',4,16,-.76647,''),('6x16',6,16,-.757810,''),('8x8',8,8,-.7532,''),('8x16',8,16,-.7568,''),('12x12',12,12,-.757472,''),('12x16',12,16,-.7562,''),('14x16',14,16,-.758299,''),('16x16',16,16,-.760115,''),('8x24',8,24,-.7546,''),('8x32',8,32,-.7547,''),('6x32',6,32,-.754454,''),('6x48',6,48,-.754349,''),('6x64',6,64,-.754192,''),('16x32',16,32,-.7547,''),('32x32',32,32,-.758727,'')]}
    for n,L in cells.items():
        b=bulk(n); print('U=8, n',n,'free bulk',b)
        for nm,x,y,E,_ in L:
            ne=int(round(n*x*y/2)); t,g=T0(x,y,ne,ne); print('  %-6s Nf %d  E %.6f  T0-bulk %+.5f  gap %.3f'%(nm,ne,E,t-b,g))
    for U,L in {4:[('8x8',8,8,28,28,-1.013910),('16x16',16,16,112,112,-1.029162)],6:[('16x16',16,16,112,112,-.865923)]}.items():
        for nm,x,y,a,c,E in L:
            t,g=T0(x,y,a,c); print('U',U,nm,E,'T0-bulk %+.5f gap %.3f'%(t-bulk((a+c)/x/y),g))
    # half filling, periodic against antiperiodic (antiperiodic in both or one?)
    for U,D in {2:{4:(-1.1265,-1.257125),6:(-1.151583,-1.208306),8:(-1.163594,-1.192313),10:(-1.169080,-1.185050),12:(-1.171868,-1.181333),14:(-1.173372,-1.179255),16:(-1.174203,-1.177977)},4:{4:(-.85137,-.912125),6:(-.857361,-.873056),8:(-.860359,-.864219),10:(-.8612,-.8620),12:(-.860764,-.861042)},6:{4:(-.659513,-.681375),6:(-.659444,-.662222),8:(-.658750,-.658906)},8:{4:(-.52975,-.540375),6:(-.527778,-.528056)}}.items():
        for L,(p,a) in D.items():
            h=L*L//2; tp=T0(L,L,h,h)[0]; ta=T0(L,L,h,h,.5,0)[0]; tb=T0(L,L,h,h,.5,.5)[0]
            print('U%d L%d  E_P-E_PA %.6f  free: PA(one dir) %.6f  both %.6f   factor %.4f'%(U,L,p-a,tp-ta,tp-tb,(p-a)/(tp-ta)))
