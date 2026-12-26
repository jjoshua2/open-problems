from fractions import Fraction as F
from math import factorial
import json,hashlib
from itertools import product
import numpy as np
x=json.load(open('rows.json'));h=F(x['h']);q=h.denominator
P=list(product(range(3),range(3)));d=512
E=[(i,j)for i,a in enumerate(P)for j,b in enumerate(P)if i<j and abs(a[0]-b[0])+abs(a[1]-b[1])==1]
z=np.array([[(-1)**((u>>i)&1)for i in range(9)]for u in range(d)],dtype=object);s=z[:,4]
w=z@np.array([4-sum(i in e for e in E)for i in range(9)],dtype=object);ell=z.sum(1)
diag=q*sum(z[:,i]*z[:,j]for i,j in E);flips=[np.arange(d)^(1<<i)for i in range(9)]
def left(A):
 ans=diag[:,None]*A
 for idx in flips:ans+=h.numerator*A[idx,:]
 return ans
A=np.eye(d,dtype=object);B=np.zeros((d,d),dtype=object);C=B.copy()
for k in range(9):
 if k:
  B=left(B)+w[:,None]*A;C=left(C)+ell[:,None]*A;A=left(A)
 den=d*q**k*factorial(k)
 assert F(int(np.diag(A).sum()),den)==F(x['Z'][k])
 assert F(q*int(np.diag(B)@s),den)==F(x['Q'][k])
 assert F(q*int(np.diag(C)@s),den)==F(x['C'][k])
print('full literal Z basis first nine exact trace coefficients Z,Q,L PASS')
for rr in json.load(open('sources.json')):
 raw=rr['data'].encode();bl=hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest();assert bl==rr['pin']==rr['current']
 s=json.loads(raw);assert s['model']=='TFIsing' and s['lattice']=='square' and F(str(s['params']['h']))>=h
 print('source',rr['path'],bl,'PASS')
