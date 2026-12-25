# Independent check: rebuild the strip state's reduced density matrices with complex physical spin operators in the
# un-rotated frame and add up the energy bond by bond (no shared code with bound.py).
import numpy as np, sys
W,m=int(sys.argv[1]),int(sys.argv[2]); d=np.load(f'b{W}_{m}.npz'); A=[]
for i in range(W):
    a=d[f'A{i}'].astype(float); l,r=a.shape[1:]; q,R=np.linalg.qr(a.reshape(2*l,r)); q=q*np.sign(np.diag(R)); A.append(q.reshape(2,l,r))
P=[np.array([[0,.5],[.5,0]],complex),np.array([[0,-.5j],[.5j,0]]),np.diag([.5+0j,-.5])]
def u(c):  # physical operators seen from the rotating frame: rotation about y by 120*c degrees
    t=2*np.pi*c/3; return [np.cos(t)*P[0]-np.sin(t)*P[2],P[1],np.sin(t)*P[0]+np.cos(t)*P[2]]
# gauge may differ between neighbouring q's sign, so recompute the fixed point here
rho=np.eye(m)/m
for _ in range(400):
    for y in reversed(range(W)): rho=sum(A[y][s]@rho@A[y][s].T for s in(0,1))
def ev(ops,cols=3):  # ops: {site:operator} on sites 0..cols*W-1
    X=np.eye(m,dtype=complex)
    for n in range(cols*W):
        a=A[n%W]; O=ops.get(n,np.eye(2)); X=sum(O[s,t]*a[s].T@X@a[t] for s in(0,1) for t in(0,1))
    return np.trace(X@rho).real
col=lambda x,y:(x-y)%3
E=0
for y in range(W):
    for dx,dy in((1,0),(0,1),(1,-1)):
        X,Y=dx,y+dy
        if 0<=Y<W:
            E+=sum(ev({y:a,X*W+Y:b}) for a,b in zip(u(col(0,y)),u(col(X,Y))))
        else:  # neighbouring strip: strip k holds rows kW..kW+W-1, product state
            for a,b in zip(u(col(0,y)),u(col(X,Y))): E+=ev({y:a})*ev({Y%W:b})
print('energy per site',E/W, 'smallest eigenvalue of rho',np.linalg.eigvalsh(rho)[0])
