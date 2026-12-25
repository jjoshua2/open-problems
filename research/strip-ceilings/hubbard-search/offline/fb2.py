"""self-consistent strips and gates, resumable: fb2.py in.pkl out.pkl D cycles cut sweeps fitsteps"""
from fb import *
def dens_profile(m):
    ch=Chain(m); N=np.diag([0,1.,1,2]); Dd=np.diag([0,0,0,1.]); return np.array([[expect(ch,(8*y+x,),N) for x in range(8)] for y in range(4)]),np.array([[expect(ch,(8*y+x,),Dd) for x in range(8)] for y in range(4)])
def run(fin,fout,D,cyc,cut,sw=2,fs=15,p=None,tmax=1e9):
    t0=time.time(); d=pickle.load(open(fin,'rb')); s=load(fin); h=s.hop; m=copy_state(s,Mpo(32,bare(h,8.,32))); S=Seams2().measure(m)
    th=torch.tensor(d['th']) if 'th' in d else torch.zeros(4,NPAR); first='th' not in d; HI=Mpo(32,terms_of(h,{}))
    def bulk(m): x=copy_state(m,HI); return vdot(x.heff(0).apply(x.A[0]),x.A[0])
    hist=[]
    for c in range(cyc+1):
        th=fit(S,th,60 if first and c==0 else fs); G=[gate4(t) for t in th]; eb=bulk(m); es=float(S.energy(G)); hist.append((eb+es)/32)
        print(fout,'cycle',c,'E/site %.6f'%hist[-1],'bulk %.4f seam %.4f'%(eb,es),'D',m.dims(16),'%.0fs'%(time.time()-t0),flush=True)
        pickle.dump(dict(A=m.A,N=28,hop=h,U=[8.]*32,mu=None,th=th.numpy(),E=hist[-1]),open(fout,'wb'))
        if c==cyc or time.time()-t0>tmax: break
        e,ops=S.effective(G); H=Mpo(32,terms_of(h,ops),cut); m.setup(H)
        for z in range(sw): x=m.sweep(D,p or max(8,D//6),3)
        S.measure(m)
    n,dd=dens_profile(m); np.set_printoptions(precision=3,suppress=True,linewidth=150); print(n,'\nrow sums',n.sum(1),'column sums',n.sum(0),'\n',dd,flush=True)
if __name__=='__main__': run(sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]),float(sys.argv[5]),*(int(x) for x in sys.argv[6:]))
