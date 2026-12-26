"""How low would the pair state go if its total spin were made exact?  No state is built: with x drawn from psi^2 and g = (P_S psi)/psi, the projected energy is <E_L g> / <g>, because P_S commutes with H.  P_S psi is an integral over spin rotations about y, each one a Pfaffian.
python project.py cell host.npz samples_per_chain angles"""
import sys,time,numpy as np
import pair,cells,second
def pf(A):
    """batched Pfaffian with pivoting -> sign, log"""
    A=A.copy();B,n,_=A.shape;I=np.arange(B);sg=np.ones(B);lg=np.zeros(B)
    for k in range(0,n-1,2):
        p=k+1+np.argmax(abs(A[:,k,k+1:]),1);r=A[I,p].copy();A[I,p]=A[:,k+1];A[:,k+1]=r;r=A[I,:,p].copy();A[I,:,p]=A[:,:,k+1];A[:,:,k+1]=r;sg*=np.where(p!=k+1,-1,1)
        a=A[:,k,k+1];sg*=np.sign(a);lg+=np.log(abs(a))
        if k+2<n:
            u=A[:,k,k+2:]/a[:,None];v=A[:,k+1,k+2:].copy();o=u[:,:,None]*v[:,None];A[:,k+2:,k+2:]+=o.transpose(0,2,1)-o
    return sg,lg
def rot(f,X,b):
    N=len(f);c,s=np.cos(b/2),np.sin(b/2);R=np.array([[c,-s],[s,c]]);A=np.zeros((2,N,2,N));A[0,:,1]=f;A[1,:,0]=-f.T;A=np.einsum('ab,bicj,dc->aidj',R,A,R);t=(X<0).astype(int);i=np.arange(N);return A[t[:,:,None],i[None,:,None],t[:,None,:],i[None,None,:]]
if __name__=="__main__":
    name,host=sys.argv[1:3];C,n=64,int(sys.argv[3]);nb=int(sys.argv[4]);L,M,b,J=cells.cell(name);N=L*M;z=np.load(host);c=pair.Cell(N,b,J,z['f']);x=np.concatenate([z['x']]*(C//len(z['x'])+1))[:C];t0=time.time()
    x,q,_,xs=c.run(x,pair.HOST,1,80,n,6,0,mode=0);X=np.ascontiguousarray(xs.reshape(-1,N));T=second.table2(c,second.near(c,-1),X)[:,-1];E=T[:,0];H2=T[:,2]+E*E
    y,w=np.polynomial.legendre.leggauss(nb);s0,l0=pf(rot(z['f'],X,0.));r=[]
    for yy in y: s,l=pf(rot(z['f'],X,np.arccos(yy)));r.append(s*s0*np.exp(l-l0))
    r=np.array(r);print('sites',N,'overlap by angle',np.round(np.degrees(np.arccos(y))),np.round(r.mean(1),4),f'{time.time()-t0:.0f} s')
    # spin content: <P_S> = (2S+1)/2 sum w P_S(cos b) <R(b)>
    P=[(2*S+1)/2*(w*np.polynomial.legendre.Legendre.basis(S)(y))@r.mean(1) for S in range(min(8,nb))];print('weight of S',np.round(P,3))
    for S in (0,1,2):
        g=(w*np.polynomial.legendre.Legendre.basis(S)(y))@r;G=g.reshape(C,-1).sum(1);A=(E*g).reshape(C,-1).sum(1);e,se=pair.jack(lambda k:A[k].sum()/G[k].sum()/N,C);B=(H2*g).reshape(C,-1).sum(1);print('S',S,'E/N %.6f(%.6f)'%(e,se),'var/N %.4f'%((B.sum()/G.sum()-(e*N)**2)/N))
    print('host',E.mean()/N,'var/N',(H2.mean()-E.mean()**2)/N,f'{time.time()-t0:.0f} s')
