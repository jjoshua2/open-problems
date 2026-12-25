"""Seams against 24-spin state vectors: random singlets on the edge rows of both strips, all five gates applied to the vector, every bond measured directly"""
import sys,types,time; import numpy as np; PROG=sys.argv[1]; t0=time.time()
src=open(PROG).read(); m=types.ModuleType('prog'); exec(compile(src.replace("if __name__=='__main__': main()",''),PROG,'exec'),m.__dict__); say=lambda *a: print(*a,f'{time.time()-t0:.1f}s',flush=True)
rng=np.random.default_rng(int(sys.argv[2]) if len(sys.argv)>2 else 0)
def singlet(k): v=m.total_spin(k)[0][0]; x=v@rng.standard_normal(v.shape[1]); return x/np.linalg.norm(x)
def apply(psi,G,sp,N): k=len(sp); x=np.moveaxis(psi.reshape([2]*N),sp,range(k)); s=x.shape; x=(G@x.reshape(2**k,-1)).reshape(s); return np.moveaxis(x,range(k),sp).reshape(-1)
def ss(psi,i,j,N): x=psi.reshape([2]*N); return .5*float(np.vdot(x,np.swapaxes(x,i,j)))-.25
def dens(phi,N,keep):      # density of the first `keep` spins, one leg 2 bra + ket per spin
    x=phi.reshape(2**keep,-1); r=x@x.T; k=keep; return r.reshape([2]*(2*k)).transpose([v for i in range(k) for v in (i,k+i)]).reshape([4]*k)
ran=lambda: np.concatenate([.6*rng.standard_normal(len(x)//1) for x in m.GATES[:1]])
for name,(q,g_) in [('fitted gates',m.GATES),('random gates',(ran(),ran()))][int(sys.argv[3]):int(sys.argv[3])+1]:
    Q,G=m.gate(q),m.gate(g_); print(name,'gate errors %.1e %.1e'%(m.gate_error(Q),m.gate_error(G)),'distance from 1: %.2f %.2f'%(np.linalg.norm(Q-np.eye(256),2),np.linalg.norm(G-np.eye(256),2)))
    a,b=singlet(12),singlet(12); L=dens(a,12,12); H=dens(b,12,12); psi=np.kron(a,b); N=24; lo=lambda c: [2*c,2*c+1]; up=lambda c: [12+2*c,12+2*c+1]
    for c in (0,2,4): psi=apply(psi,Q,lo(c)+up(c)+lo(c+1)+up(c+1),N)          # b d b' d' of a column, a c a' c' of the next one
    block=lambda c: [2*c,2*c+2,2*c+1,2*c+3,12+2*c,12+2*c+2,12+2*c+1,12+2*c+3]      # a b c d a' b' c' d'
    for c in (1,3): psi=apply(psi,G,block(c),N)
    x,y=block(1),block(3); g=.68; w=lambda z: g if z=='g' else 1.
    inside=sum(g*(ss(psi,x[i],x[j],N)+ss(psi,x[4+i],x[4+j],N)) for i,j in m.INTRA)+sum(w(z)*ss(psi,x[i],x[4+j],N) for i,j,z in m.ABOVE); side=sum(w(z)*(ss(psi,x[i],y[j],N)+ss(psi,x[4+i],y[4+j],N)) for i,j,z in m.RIGHT); say('state vector: inside a block %.12f, between blocks %.12f'%(inside,side))
    s=m.Seams(Q,G,(L,1e-9),(H,1e-9)); e,d=s.small(g,{},{}); f,h=s.side(g,lambda *a:0); say('program:      inside a block %.12f, between blocks %.12f, error bounds %.1e %.1e'%(e,f,d,h)); assert abs(e-inside)<1e-11 and abs(f-side)<1e-11
    # bonds to the next plaquettes: eight edge spins, the next plaquette's spins and one more to make a singlet with 10 or 12 spins
    for side_,js in (('l',(2,3)),('u',(0,1))):
        inner=singlet(10); other=singlet(8); X=dens(inner,10,9); O=dens(other,8,8); tot=0.
        for j in js:
            psi=np.kron(inner,other) if side_=='l' else np.kron(other,inner); N=18; A,B=(0,10) if side_=='l' else (0,8); l=lambda c: [A+2*c,A+2*c+1]; u=lambda c: [B+2*c,B+2*c+1]; r=(8 if side_=='l' else 16)      # the ninth spin of the inner state stands for spin j
            for c in (0,2): psi=apply(psi,Q,l(c)+u(c)+l(c+1)+u(c+1),N)
            z=[A+2,A+4,A+3,A+5,B+2,B+4,B+3,B+5]; psi=apply(psi,G,z,N); tot+=sum(w(k)*ss(psi,z[p] if side_=='l' else z[4+i],r,N) for i,p,k in m.ABOVE if (i if side_=='l' else p)==j)
        nine={j:(np.tensordot(X,np.array([-.5,0,0,.5]),([8],[0])),1e-9) for j in js}; one=np.multiply.outer(np.eye(2).reshape(-1),1.); s.l8,s.u8=(m.split_density(dens(inner,10,8)),m.split_density(O)) if side_=='l' else (m.split_density(O),m.split_density(dens(inner,10,8)))
        both=s.small(g,nine if side_=='l' else {},nine if side_=='u' else {})[0]-s.small(g,{},{})[0]; say(f'next plaquettes, side {side_}: state vector %.12f, program %.12f'%(tot,both)); assert abs(tot-both)<1e-11
print('all agree')
