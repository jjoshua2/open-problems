import sys,glob,numpy as np
print('%-44s %-16s %-16s q*rs  rms>1.9 rms<1.9  rms noise'%('state','peak S_s','rule'))
for f in sorted(glob.glob('out/*_sk.npz')):
    r=np.load(f)['res'];q=r[:,0];A,eA,F,eF,D,eD=r[:,4],r[:,5],r[:,6],r[:,7],r[:,8],r[:,9]
    k=np.argmax(np.where(r[:,1]>=4,F,0));w=r[:,1]
    rm=lambda s:np.sqrt(max(0,np.average(D[s]**2-eD[s]**2,weights=w[s])))
    print('%-44s %.3f(%.3f)     %.3f(%.3f)     %.3f  %.3f   %.3f   chi2/shell %.1f'%(f[4:-7][:44],A[k],eA[k],F[k],eF[k],q[k],rm(q>1.9),rm(q<1.9),np.mean((D/eD)**2)))
