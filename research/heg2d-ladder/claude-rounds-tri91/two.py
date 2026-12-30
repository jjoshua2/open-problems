import numpy as np,glob
import scipy.linalg as L
d='/home/claude/pm/r/37p40/score1.json.blocks/';ef=sorted(f for f in glob.glob(d+'*.npz') if 'smp' not in f and 'burn' not in f);e=np.concatenate([np.load(f)['e'].ravel() for f in ef]);E=np.zeros((512,128))
for i in range(128): E[i//8*32:(i//8+1)*32,(i%8)*16:(i%8+1)*16]=e[i*512:(i+1)*512].reshape(16,32).T
z=np.load('rounds.npz');y=np.load('iter.npz');e1=E[::2].ravel();e2=z['e'];q=z['l']-z['la'];q-=q.mean();r=np.exp(q)*z['sg']*y['sg'];r*=np.sign(np.median(r))
c=lambda a:np.clip(a,np.median(a)-.003,np.median(a)+.003);print('corr',np.corrcoef(c(e1),c(e2))[0,1],'signs differ',(r<0).sum(),'sd',e1.std()/37e-6,e2.std()/37e-6)
def res(ix):
    a,b,c=e1[ix],e2[ix],r[ix];c=c/c.mean();s=np.array([[1,1],[1,(c*c).mean()]]);m=a.mean();h=(c*(a-m+b-m)/2).mean();H=np.array([[0,h],[h,(c*c*(b-m)).mean()]]);w,v=L.eigh(H,s);return np.r_[m,m+H[1,1]/s[1,1],m+w[0],m+w[1],1-1/s[1,1],v[1,0]/v[0,0]]*np.r_[[1e6/37]*4,1,1]
a=res(np.arange(len(r)));G=np.arange(len(r))%128//4;j=np.array([res(np.where(G!=g)[0]) for g in range(32)]);f=lambda t:np.sqrt(31/32*((t-t.mean(0))**2).sum(0));print(a);print(f(j));print('gain over rounds',a[2]-a[1],f(j[:,2]-j[:,1]),'over iter',a[2]-a[0],f(j[:,2]-j[:,0]))
