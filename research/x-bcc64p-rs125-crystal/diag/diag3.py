import sys; sys.path.insert(0,'.')
import numpy as np, crys64 as c
C=c.Cell(125.); A=C.A; Ai=C.Ainv
z=np.load('vmc/start_A90.npz'); X=z['x'].reshape(-1,64,3)
rng=np.random.default_rng(3)
fresh=C.sites[None]+0.25*125*rng.normal(size=(6,64,3))
def stats(x):
    D=x[:,None]-x[None]; f=D@Ai; D=D-np.round(f)@A; d=np.sqrt((D**2).sum(-1)); d[np.eye(64,dtype=bool)]=1e9
    srt=np.sort(d,1)
    # displacement vectors from assigned sites
    from scipy.optimize import linear_sum_assignment
    D2=x[:,None,:]-C.sites[None]; f2=D2@Ai; D2=D2-np.round(f2)@A; cost=(D2**2).sum(-1); ri,ci=linear_sum_assignment(cost)
    u=D2[ri,ci]
    # correlation of displacements of nearest neighbors
    nn=[]
    S=C.sites; DS=S[:,None]-S[None]; fS=DS@Ai; DS=DS-np.round(fS)@A; dS=np.sqrt((DS**2).sum(-1))
    nnd=np.sort(dS[0])[1]
    for i in range(64):
        for j in range(i+1,64):
            if abs(dS[i,j]-nnd)<1: nn.append(np.dot(u[i],u[j])/np.sqrt(np.dot(u[i],u[i])*np.dot(u[j],u[j])))
    return srt[:,0].min(), srt[:,0].mean(), srt[:,:8].mean(), np.sqrt((u**2).sum(1)).mean(), np.mean(nn), np.linalg.norm(u.mean(0))
print(' cols: min rmin, mean nn dist, mean 8 nearest, mean disp, nn disp corr, |COM disp|')
for i in [10,4,15,12]: print('sampled',i, np.round(stats(X[i]),3))
for i in range(6): print('fresh',i, np.round(stats(fresh[i]),3))
