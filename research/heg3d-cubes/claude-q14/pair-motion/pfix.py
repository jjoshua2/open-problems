# python pfix.py CELL STATEFILE "RANGES" OUT.npz RUN1.ck.npz [RUN2.ck.npz] : rows for the research verifier's compare-evaluators, with the C++ engine's ln|psi|, sign, kinetic energies and local energy.
# 8 recorded samples of each run and 4 crowded rows (a cluster of 6, 10, 16 or 30 electrons squeezed to 0.08 or 0.16 of the box)
import sys,subprocess; A=sys.argv; sys.argv=['x','/tmp/x',A[1],A[2],A[3],'1']; exec(open('/home/claude/pa3/pvscore.py').read().split("if __name__")[0].replace('__file__','"/home/claude/pa3/pvscore.py"'))
Ls=float(C.cell_from_instance(I).A[0,0]); r=np.random.default_rng(11); X=[]
for f0 in A[5:]:
    z=np.load(f0); Y=np.concatenate(list(z['s_q'])); X+=list(Y[r.choice(len(Y),8 if len(A)>6 else 16,replace=False)])
for k,s in ((6,.08),(10,.16),(16,.08),(30,.16)): y=X[r.integers(8)].reshape(n,3)/Ls; y=y.copy(); q_=r.choice(n,k,replace=False); y[q_]=.5+s*(r.uniform(size=(k,3))-.5); X.append(((y%1)*Ls).ravel())
X=np.array(X); m=measure(X); E=H+'/research/gas-pair-amplitude/engine/value'
v=np.array(subprocess.run([E,lat,u_,d_,rs,*A[3].split(),A[2]],input='\n'.join(' '.join('%.17g'%t for t in y) for y in X/float(rs)),capture_output=True,text=True).stdout.split(),float).reshape(-1,4)
assert np.abs(v[:,0]-m[:,3]).max()<1e-8,(v[:,0],m[:,3])
np.savez(A[4],x=X,logpsi=m[:,3]+1j*np.pi*(v[:,1]<0),kinetic=m[:,1]+0j if False else m[:,1],t_grad=m[:,2],eloc=m[:,0]); print(len(X),'rows, signs -:',int((v[:,1]<0).sum()),'ln|psi| crowded',m[-4:,3].round(1),'ordinary',m[:4,3].round(1))
