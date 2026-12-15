# SPDX-License-Identifier: Apache-2.0
"""Independent input-coordinate accumulation and finite difference of log determinant."""
from trail import np, root, json, par, square, trajectory, DEN, dot
from evolve import kernel
from grid import potential
from design import arms
from score import features
from finite_coupled import widths

def forward(x,h,n):
    J = np.broadcast_to(np.eye(52),(len(x),52,52)).copy()
    F = np.zeros((len(x),6))
    G = np.zeros((len(x),52,6))
    for j in range(n+1):
        K = [kernel(x,np.zeros((len(x),52)),b) for b in widths]
        U,g,H = [np.stack(z) for z in list(zip(*K))[:3]]
        V = np.einsum('i,ind->nd',par[:6],g)
        A = np.einsum('i,indk->ndk',par[:6],H)
        P = par[6:]@(U-2*np.pi+13)
        B = np.einsum('i,ind->nd',192*np.pi**2*widths*par[6:],g)
        C = 2*square*(A@V[...,None])[...,0]
        f = np.column_stack([P,square*dot(V,V)])
        b = J.transpose(0,2,1)@np.stack([B,C],axis=2)
        for k,z in [(0,float(j==0)),(2,h*(j<n)),(4,float(j==n))]:
            F[:,k:k+2] += z*f
            G[:,:,k:k+2] += z*b
        if j<n:
            J = (np.eye(52)+h*A)@J
            x = x+h*V.reshape(x.shape)
    return x,J,F,G,np.linalg.slogdet(J)[1]

def check(s):
    with np.load(root/f'phys{s}.npz') as data:
        row = tuple(data[k][17::1200] for k in ['x','u','v','e','w','log'])
    x,u,v,e,w,log = row
    features(x,u,v,check=True)
    issues = []
    for h,n,key in [(.1,4,'t4n4'),(.05,12,'t6n12')]:
        y,J,F,G,l = forward(x,h,n)
        def derivative(eps):
            return (forward(x+eps*v.reshape(x.shape),h,n)[-1]-
                    forward(x-eps*v.reshape(x.shape),h,n)[-1])/(2*eps)
        dl = (4*derivative(5.e-8)-derivative(1.e-7))/3
        z = next(trajectory(row,h,n,[n]))[1]
        for name,a in arms(key).items():
            a = np.array(a)
            b = G@a
            r = np.linalg.solve(J.transpose(0,2,1),(u+b)[...,None])[...,0]
            E = e+1.e6*((dot(r,r)-dot(u,u)-2*dot(v,b)-dl)/DEN+potential(y)-w)
            E2 = z[:,1]+z[:,8:14]@a+z[:,14:]@np.outer(a,a).ravel()
            err = abs(E-E2).max()
            lw = abs(log+l+2*F@a-z[:,0]-z[:,2:8]@a).max()
            assert err<1.e-5 and lw<1.e-10,(err,lw)
            issues.append([err,lw])
    return np.max(issues,axis=0).tolist()

if __name__=='__main__':
    out = {s:check(s) for s in [646311,646312]}
    print(out)
    (root/'independent.json').write_text(json.dumps(out,indent=2))
