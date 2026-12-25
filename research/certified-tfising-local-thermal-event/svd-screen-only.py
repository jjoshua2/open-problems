import numpy as np
for N in (10,200):
 for h in (.5,1,2):
  B=h*np.eye(N)-np.diag(np.ones(N-1),-1);U,s,V=np.linalg.svd(B)
  print("N,h",N,h)
  for T in (.01,.03,.05,.1,.2,.3,.4,.5,.8,1,2):
   M=(U*np.tanh(s/T))@V
   z=np.exp(-2*s/T);D=(U*(4*s*z/(1+z)**2))@V
   # derivative wrt beta tanh S = S sech², local -offdiag
   c=-np.diag(M,-1);d=-np.diag(D,-1)
   print(T, "p",[(i+1,float((1+c[i])/2),float(d[i]))for i in (0,N//2-1)],"D min/max",float(min(d)),float(max(d)))
