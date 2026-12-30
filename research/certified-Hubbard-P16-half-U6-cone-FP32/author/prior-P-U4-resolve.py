import mpmath as mp,numpy as np,json,hashlib
mp.mp.dps=80
raw=open('ab.bin','rb').read()
assert hashlib.sha256(raw).hexdigest()=='aaea82a60e438e74730e2b37f06ee3c5002ddd7c58c1a024c10412cdcb62dfe6'
a=np.frombuffer(raw,dtype='<f8').reshape(160,2)
ell=mp.mpf(-45621854921162)/10**12
d=[mp.mpf(float(v))-ell for v in a[:,0]]
e=[mp.mpf(float(v)) for v in a[:-1,1]]
u=[mp.sqrt(12870)]+[mp.mpf(0)]*159
# fixed positive-pivot tridiagonal LDL/forward elimination
p=d.copy();b=u.copy()
for i in range(1,160):
 assert p[i-1]>0
 m=e[i-1]/p[i-1]
 p[i]-=m*e[i-1];b[i]-=m*b[i-1]
assert p[-1]>0
c=[mp.mpf(0)]*160;c[-1]=b[-1]/p[-1]
for i in range(158,-1,-1):c[i]=(b[i]-e[i]*c[i+1])/p[i]
r=[d[i]*c[i]+(e[i-1]*c[i-1] if i else 0)+(e[i]*c[i+1] if i<159 else 0)-u[i] for i in range(160)]
assert max(map(abs,r))<mp.mpf('1e-60')
np.array([float(x) for x in c],dtype='<f8').tofile('resolve.bin')
print(json.dumps({'ell':str(ell),'min_pivot':mp.nstr(min(p),70),'mp_residual':mp.nstr(max(map(abs,r)),20),'max_coeff':mp.nstr(max(map(abs,c)),30),'last_projected_residual_diagnostic':mp.nstr(abs(mp.mpf(float(a[-1,1]))*c[-1]),30)},indent=2))
