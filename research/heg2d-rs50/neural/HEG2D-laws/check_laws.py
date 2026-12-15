# SPDX-License-Identifier: Apache-2.0
"""Independent directional, change-of-variables and kinetic checks."""
from laws import *
from flow_fit import coulomb
from grid import potential as ewald

def scalar(x,h,n):
    # Accumulate the amplitudes without using any analytic derivatives of V or log J.
    v=np.zeros((len(x),52))
    x0=x.copy()
    g,H,_,a,_=fields(x,v)
    p=potential(x)[0]
    f=np.zeros((len(x),12))
    f[:,:2]=a
    f[:,2:5]=p
    f[:,11]=-.5*np.trace(H,axis1=1,axis2=2)
    jac=np.broadcast_to(np.eye(52),(len(x),52,52)).copy()
    for j in range(n):
        g,H,_,a,_=fields(x,v)
        x=x+h*g.reshape(x.shape)
        jac=(np.eye(52)+h*H)@jac
        f[:,6]+=h*a[:,1]
    f[:,5]=-.5*np.linalg.slogdet(jac)[1]
    f[:,7]=square/(h*n)*((x-x0)**2).sum((1,2))
    f[:,8:11]=potential(x)[0]
    return x,f,jac

def check(s):
    with np.load(f'path/phys{s}.npz') as z:row=tuple(z[k][17::1200] for k in ('x','u','v','e','w','log'))
    x,u,v,e,w,log=row
    f,b=potential(x)
    der=coulomb(x,v[:,:,None])[0][:,0]
    np.testing.assert_allclose(dot(v,b[:,:,0]),-tau*26*der,rtol=1.e-8,atol=1.e-8)
    np.testing.assert_allclose(np.ptp(f[:,0]+tau*26*ewald(x)),0,atol=1.e-10)
    err=[]
    for n,z in metrics(row,keep=(5,8)):
        y,F,J=scalar(x,.2,n)
        v1=np.linalg.solve(J.transpose(0,2,1),u[...,None])[...,0]
        def differentiate(vec):
            def step(d):
                return (scalar(x+d*vec.reshape(x.shape),.2,n)[1]-scalar(x-d*vec.reshape(x.shape),.2,n)[1])/(2*d)
            return (4*step(5.e-8)-step(1.e-7))/3
        # dF along v gives the IBP contribution and derivative of log determinant.
        dv=differentiate(v)
        dr=differentiate(np.linalg.solve(J,v1[...,None])[...,0])
        lin=2.e6*(dr-dv)/DEN
        E=e+1.e6*((dot(v1,v1)-dot(u,u)+2*dv[:,5])/DEN+ewald(y)-w)
        err.append([abs(E-z[:,1]).max(),abs(lin-z[:,14:26]).max(),abs(F-z[:,2:14]*.5).max()])
        # Reconstruct full amplitude gradients by finite differences in input coordinates.
        fd=[]
        for i in range(52):
            offset=np.eye(52)[i].reshape(1,26,2)*2.e-6
            fd.append((scalar(x+offset,.2,n)[1]-scalar(x-offset,.2,n)[1])/4.e-6)
        G=np.linalg.solve(J.transpose(0,2,1),np.stack(fd,1))
        gram=1.e6/DEN*(G.transpose(0,2,1)@G)
        err[-1].append(abs(gram.reshape(len(x),-1)-z[:,26:]).max())
    err=np.max(err,axis=0)
    print(s,err,flush=True)
    assert (err<[1.e-5,1.e-5,1.e-10,1.e-5]).all()
    return err.tolist()

if __name__=='__main__':
    results={s:check(s) for s in dev[:2]}
    (out/'checks.json').write_text(json.dumps(results,indent=2))
