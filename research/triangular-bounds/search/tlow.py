import sys,os; J2=os.environ.get('J2'); from lower import *; from lti_geo import cluster; import lt2
def exact(C,x,D,beq=None):
    beq=C.beq if beq is None else beq
    w=np.round(x*D).astype(int); sz=C.size.astype(int)
    for k in range(len(beq)):
        o=np.nonzero(C.Aeq[k])[0]; t=int(round(beq[k]*D)); o=o[np.argsort(sz[o])]
        r=t-int((w[o]*sz[o]).sum())
        for i in o[::-1]:   # greedy from the largest orbit down
            q=int(r/sz[i]); w[i]+=q; r-=q*sz[i]
        assert r==0,(k,r,sz[o])
    return w
class Dm(lt2.Cl):
    def build(S): S.Q=[];S.eye=[]
def load(name,rmax,four,D=10**6):
    P=cluster(name); C=Dm(P,rmax,four); x=np.load(f'x_{name}_{rmax}_{four}{"_J0.125" if J2 else ""}.npz')['x']; w=exact(C,x,D)
    return P,[(int(w[o]),op) for o in range(C.no) for op in C.orbs[o] if w[o]]
if __name__=='__main__':
    name,rm,fo=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); mu=Fraction(sys.argv[4]); D=10**6
    P,terms=load(name,rm,fo,D); print(len(terms),covers(P,terms,D,{(1,0):1,(1,1):Fraction(1,8)} if J2 else {(1,0):1}))
    t=time.time(); print(certify(P,terms,D,mu),time.time()-t)
