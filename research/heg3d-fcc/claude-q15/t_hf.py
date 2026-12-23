import heg,numpy as np
g=heg.Gas((65,65),30.); g.c0[:]=0; g.set(np.zeros(g.B.shape[1])); X=g.uniform(256,1); heg.warm(g,X,4,3.,1,rounds=12,verbose=False); E=[]
for k in range(60): _,a=g.hmc(X,2,4,3.,100+k); g.kick(X,900+k); m=g.measure(X); E.append(np.stack([m['Kg'],m['V'],m['Kl']]))
E=np.array(E); print('acc',a); 
for i,l in ((0,'Kg'),(2,'Kl'),(1,'V')): print(l,E[:,i].mean(),E[:,i].mean(0).std()/16)
e=E[:,0]+E[:,1]; print('E grad+V',e.mean(),e.mean(0).std()/16,'exact -14747.584, kinetic 1204.843')
