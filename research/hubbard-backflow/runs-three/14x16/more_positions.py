import numpy as np
z=np.load("/home/claude/w14/sh_k14.npz"); l,s,e=z["l"],z["s"],z["e"]; nc=128; L=224; ch=np.arange(len(l))%nc; r=s*s[:,:1]*np.exp(l-l[:,:1])
A=np.stack([e[:,0]]+[(r[:,2*k-1]*e[:,2*k-1]+r[:,2*k]*e[:,2*k])/2 for k in (1,2)]+[(r[:,2*k-1]+r[:,2*k])/2 for k in (1,2)],1); C=np.stack([A[ch==k].mean(0) for k in range(nc)]); J=(C.sum(0)-C)/(nc-1); m=C.mean(0)
def en(m,w):
    w=np.array(w,float); n=len(w); h=sum(w[i]*w[j]*(m[abs(i-j)] if abs(i-j)<3 else 0) for i in range(n) for j in range(n)); o=sum(w[i]*w[j]*([1,m[3],m[4]][abs(i-j)] if abs(i-j)<3 else 0) for i in range(n) for j in range(n)); return h/o/L
from numpy import sqrt
for nm,w in (("three",[1,2**.5,1]),("four",[1,1.62,1.62,1]),("five",[1,1.73,2,1.73,1]),("eight equal, open",[1]*8)):
    j=np.array([en(q,w)-q[0]/L for q in J]); print(nm,round(en(m,w)-m[0]/L,6),"+-",round(sqrt((nc-1)*j.var()),6))
# all eight on the ring of 16 with period sign: uniform infinite sum
f=lambda q:((q[0]+2*q[1]+2*q[2])/(1+2*q[3]+2*q[4])-q[0])/L; j=np.array([f(q) for q in J]); print("all positions",round(f(m),6),"+-",round(sqrt((nc-1)*j.var()),6))
