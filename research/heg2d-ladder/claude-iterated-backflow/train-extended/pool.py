# tail of the pooled runs, and the share of the variance that sits in the largest samples
import sys,glob,numpy as np
n=int(sys.argv[1]);D=[]
for t in sys.argv[2:]:
    e=np.concatenate([np.load(f)['e'] for f in sorted(glob.glob(f'{t}.json.blocks/[0-9]*_*.npz'))]).ravel();D.append(e-np.median(e))
d=np.concatenate(D);a=np.sort(abs(d))[::-1];print(len(d),'pooled hill',{k:round(k/np.log(a[:k]/a[k]).sum(),2) for k in(20,40,80,160,320,640)},'variance share of the 10, 50, 200 largest',[(round((a[:k]**2).sum()/(d**2).sum(),2)) for k in(10,50,200)]);s=1.4826*np.median(abs(d));print('beyond 20 sd: negative',(d<-20*s).sum(),'positive',(d>20*s).sum(),'beyond 40:',(d<-40*s).sum(),(d>40*s).sum())
