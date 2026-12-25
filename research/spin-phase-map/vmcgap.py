"""python vmcgap.py state count: gap forecast for a pair state, with the state's own variance removed from the spread"""
import sys, numpy as np; sys.path.insert(0,'/home/user/pair/research/lattice-energy-factor')
import pair, opt, big, fam, vmc_soft as V
def load(name):
    if name.startswith('dirac'):
        L=int(name[5:]); c=pair.dirac(L,L); return c,(L,L),3
    if name.startswith('pairs/'):
        a=name[6:-4].split('_'); ext=tuple(map(int,a[1].split('x'))); N,b,J,_,nb=fam.cell(a[0],ext,float(a[2])); c=pair.Cell(N,b,1.,np.load(name)['f']); c.J=J; return c,ext,nb
    z=np.load('/home/user/pair2/research/lattice-energy-factor/data/'+name+'.npz'); ext=tuple(int(v) for v in z['ext']); N,b,cells,nb=opt.cluster(str(z['kind']),ext); return pair.Cell(N,b,1.,z['f']),ext,nb
def gaps(name,count=1500,chains=32,seed=9):
    c,ext,nbas=load(name); N,nb=c.N,len(c.bi); f=c.f+1e-7*np.random.default_rng(0).standard_normal(c.f.shape)*np.abs(c.f).max()
    x,G0,G1,G2=V.sample(N,c.bi,c.bj,c.J,f,chains=chains,count=count,thin=2,burn=300,seed=seed,second=True)
    ok=np.isfinite(G2).all((1,2)); G0,G1,G2=G0[ok],G1[ok],G2[ok]; ks,P,nt=big.blocks(N,c.bi,c.bj,ext,nbas); full,out=big.scan(G0,G1,nb,ks,P); e=full[0]/N; r=dict(name=name,N=N,e=e)
    for ch in 'ST':
        o=min((o for o in out if o[0]==ch),key=lambda o:o[2]); kk=[tuple(int(t) for t in k) for k in ks].index(o[1]); v=P(kk,ch).conj().T@o[5]
        def est(i): w,s,V0=V.spread(G0[i].mean(0),G1[i].mean(0),G2[i].mean(0),nb,ch,v); s2=s*s-V0; return np.array([w,np.sqrt(max(s2,0)),w-s2/(3.1*-e),np.sqrt(V0)])
        a=est(np.arange(len(G0))); g=np.array_split(np.arange(len(G0)),8); j=np.array([est(np.concatenate([g[t] for t in range(8) if t!=q])) for q in range(8)]); se=np.sqrt(7/8*((j-j.mean(0))**2).sum(0)); r[ch]=dict(k=o[1],w=a[0],s=a[1],gap=a[2],se=se[2],s0=a[3])
    return r
if __name__=='__main__':
    r=gaps(sys.argv[1],int(sys.argv[2])); print(r['name'],r['N'],f"e={r['e']:.5f}",*(f"{c}{r[c]['k']} w={r[c]['w']:.3f} s={r[c]['s']:.3f} gap={r[c]['gap']:.3f}({r[c]['se']:.3f}) own spread {r[c]['s0']:.2f};" for c in 'ST'),flush=True)
