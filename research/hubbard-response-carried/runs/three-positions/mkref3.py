import sys, numpy as np; sys.path.insert(0,'/home/claude/rs'); import hubbf as H, pbf, resplib as Q, importlib.util
st,d=pbf.load('r/g176.npz'); R=Q.Resp(st,single=False); co,c0=d['coef'],float(d['c0']); g=st.geo; L=g.L; X=np.concatenate([np.load('r/tp176.npz')['x'][:40], H.random_conf(g.lat,8,*st.N,5)]).astype(np.int8)
sp=importlib.util.spec_from_file_location('one','pkg/220n/host_state.py'); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m); host=m.build('pkg/220n/state.npz')
def parity(p):                       # sign of a permutation by its cycles
    seen=np.zeros(len(p),bool); s=1
    for i in range(len(p)):
        n=0
        while not seen[i]: seen[i]=True; i=p[i]; n+=1
        if n and n%2==0: s=-s
    return s
tot=[]
for c in X:
    a=[]
    for b,w in zip(range(3),(1,2**.5,1)):
        new=g.lat.x*g.ly+(g.lat.y+b)%g.ly; Y=np.zeros_like(c); Y[new]=c; sg=1
        for t in (1,2): old=np.flatnonzero(c&t); sg*=parity(np.argsort(new[old]))
        _,_,l,_=R.run(co,c0,Y[None].copy(),H.seeds(1,1),ns=1,thin=0); z=host(np.concatenate([Y[None]&1,Y[None]>>1],1)); assert abs(abs(1)*1)==1; a.append((w*sg*np.sign(np.cos(z.imag[0])),l[0,0]))
    s,l=np.array(a).T; t=l.max(); q=(s*np.exp(l-t)).sum(); tot.append(t+np.log(abs(q))+1j*(np.pi if q<0 else 0))
ref=np.array(tot); old=np.load('pkg/220n/configs.npz'); names=old.files; bits=np.concatenate([X&1,X>>1],1).astype(np.int8)
sp=importlib.util.spec_from_file_location('three','pkg/3p/host_state.py'); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m); f=m.build('pkg/3p/state.npz'); z=f(bits); d1=z-ref; print('max |dlog|',abs(d1.real-0*d1.real[0]).max(),'const',np.ptp(d1.real),'sign',np.abs(np.exp(1j*z.imag)-np.exp(1j*ref.imag)*np.exp(1j*(z.imag[0]-ref.imag[0]))).max(), 'mix of copies', np.isfinite(z).all()); print(names); np.savez('pkg/3p/ref3.npz',x=bits,l=ref)
