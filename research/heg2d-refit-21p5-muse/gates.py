"""Parity (NumPy reimplementation vs C kernel) + symmetry/crowding gates.
Muse, Muse Spark 1.3. Equations as in state_entry.py docstring."""
import numpy as np, json
from driver import *
N,RS=21,5.0; L=np.sqrt(N*np.pi)*RS; Lc=L/2
MS=(1,2,3,4,6); WS=(1.2,2.0,3.0)
def numpy_logabs_sign(theta,cap,X):
    cu=np.concatenate([[theta[0],(3*Lc**2*theta[0]-1/3)/Lc**3],theta[1:8]])
    ce=theta[8:16]
    kh=[]
    for a in range(-9,10):
        for b in range(-9,10):
            e=a*a+b*b
            if e>5 or e==0: continue
            if a>0 or (a==0 and b>0): kh.append((a,b))
    kh=np.array(kh,float)*2*np.pi/L
    shells=[]
    for s in (1,2,4,5):
        shells.append(np.array([(a,b) for a in range(-3,4) for b in range(-3,4)
                                if a*a+b*b==s],float)*2*np.pi/L)
    out=[]
    for x in X:
        r=x.reshape(N,2)
        d=r[:,None,:]-r[None,:,:]; d=d-L*np.round(d/L)
        r2=(d**2).sum(-1); dist=np.sqrt(np.where(np.eye(N,dtype=bool),1.0,r2))
        def poly(s,c):
            P=np.polyval(c[::-1],s)
            return np.where(s<Lc,(s-Lc)**3*P,0.0)
        u=poly(dist,cu); eta=poly(dist,ce); np.fill_diagonal(eta,0.0)
        iu=np.triu_indices(N,1)
        J=u[iu].sum()
        for s,g in enumerate(shells):
            J+=theta[16+s]*np.cos(d[iu]@g.T).sum()
        y=r+(eta[...,None]*d).sum(1)
        cut=np.where((r2<Lc**2)&~np.eye(N,dtype=bool),(1-r2/Lc**2)**3,0.0)
        z=d[...,0]+1j*d[...,1]; wi=np.zeros(N); c3=theta[20:].reshape(3,5)
        for widx,wrs in enumerate(WS):
            w=wrs*RS; g=np.exp(-r2/(2*w*w))*cut
            for mi,m in enumerate(MS):
                t=g*(z/w)**m; Z=t.sum(1)
                wi-=c3[widx,mi]*(np.abs(Z)**2-(np.abs(t)**2).sum(1))/N
        J+=np.sum(cap*np.tanh(wi/cap))
        ph=y@kh.T
        A=np.concatenate([np.ones((N,1)),np.cos(ph),np.sin(ph)],1)
        sg,la=np.linalg.slogdet(A)
        out.append((sg,J+la))
    return np.array([o[0] for o in out]),np.array([o[1] for o in out])

if __name__=='__main__':
    th,cap=load_params('params-r1.txt')
    X,la,acc=read_X('bank2X.bin'); Xf=X.reshape(-1,42)
    rng=np.random.default_rng(3); idx=rng.choice(len(Xf),128,replace=False)
    write_X('gateX.bin',Xf[idx])
    ev=evaluate('params-r1.txt','gateX.bin','gateEval.bin')
    sg_np,la_np=numpy_logabs_sign(th,cap,Xf[idx])
    res={}
    res['parity_max_abs_dlogabs']=float(np.max(np.abs(la_np-ev[:,1])))
    res['parity_signs_match']=bool(np.all(sg_np==ev[:,2]))
    # periodicity: shift one electron by L in x
    Xp=Xf[idx].copy(); Xp[:,0]+=L
    write_X('gateXp.bin',Xp); evp=evaluate('params-r1.txt','gateXp.bin','gateEvalP.bin')
    res['periodicity_max_dlogabs']=float(np.max(np.abs(evp[:,1]-ev[:,1])))
    # translation all by (0.37L,0.11L) wrapped
    Xt=Xf[idx].reshape(-1,N,2).copy(); Xt[:,:,0]=(Xt[:,:,0]+0.37*L)%L; Xt[:,:,1]=(Xt[:,:,1]+0.11*L)%L
    write_X('gateXt.bin',Xt.reshape(-1,42)); evt=evaluate('params-r1.txt','gateXt.bin','gateEvalT.bin')
    res['translation_max_dlogabs']=float(np.max(np.abs(evt[:,1]-ev[:,1])))
    res['translation_signs_match']=bool(np.all(evt[:,2]==ev[:,2]))
    # exchange electrons 0,1: sign flip, logabs same
    Xe=Xf[idx].reshape(-1,N,2).copy(); Xe[:,[0,1]]=Xe[:,[1,0]]
    write_X('gateXe.bin',Xe.reshape(-1,42)); eve=evaluate('params-r1.txt','gateXe.bin','gateEvalE.bin')
    res['exchange_max_dlogabs']=float(np.max(np.abs(eve[:,1]-ev[:,1])))
    res['exchange_sign_flips']=bool(np.all(eve[:,2]==-ev[:,2]))
    print(json.dumps(res,indent=1)); json.dump(res,open('gates.json','w'),indent=1)
