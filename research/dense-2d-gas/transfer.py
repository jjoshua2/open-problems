"""python3 transfer.py CELL SOURCE.npz RATIO OUT.npz : carry a state to a denser gas. Every coefficient starts at RATIO (new rs / old rs) times its old value, which is exact
to first order in rs; then one strength per group of terms is fitted, so the noise of a dense cell can't spoil hundreds of coefficients."""
import sys, os, numpy as np, dense, eg
cell,src,ra,out=sys.argv[1:5]; ra=float(ra); g=dense.gas(cell); z=dict(np.load(src)); m=len(dense.FREE)
p=np.r_[z['c'][dense.FREE],(z['eta']/eg.etascale(g)).ravel(),z['bf']]   # eta is stored in powers of the old length
old=dense.gas(cell.split('b')[0]+'b'+str(g.rs/ra)); p[m:m+16]=(z['eta']/eg.etascale(old)).ravel()
G=[range(0,8),range(8,16),range(16,24),range(24,32),range(32,m),range(m,m+8),range(m+8,m+16),range(m+16,m+24),range(m+24,m+32),range(m+32,m+44)]
names='pair same,pair opposite,charge shells,spin shells,three-electron,short backflow same,opposite,wave backflow same,opposite,bounded backflow'.split(',')
T=np.zeros((len(p),len(G)))
for k,i in enumerate(G): T[list(i),k]=p[list(i)]
s=dense.moved(g,dense.start(g),ra*p); W,B=256,int(os.environ.get('B','60')); full=dense.TB
for r in range(2):
    X=dense.warm(g,s,W,90+r,.15,8); A,acc=dense.sample(g,s,X,B,90+r,.15,8,2); E=A['E']; e=dense.stat(E); print(cell,'round',r,'E %.1f +- %.1f sd %.0f'%e,flush=True)
    f=lambda q:q.reshape(-1,*q.shape[2:]); ev=np.arange(W)%2==0; te=A['X'][::max(1,B//30)][:,~ev]
    dense.TB=T; sh=[e[2]*.1]; d=dense.solve(f(E[:,ev]),f(A['O'][:,ev]),f(A['D'][:,ev]),sh,1e-7)[0]; q=dense.corr(g,s,dense.moved(g,s,d),te); print('  group strengths, held-out gain %.1f +- %.1f ess %.2f'%q)
    d=dense.solve(f(E),f(A['O']),f(A['D']),sh,1e-7)[0]
    if q[0]<0: s=dense.moved(g,s,d); np.savez(out,**s)
    print('  change of each strength:',{n:round(float(d[list(i)]@p[list(i)]/(p[list(i)]@p[list(i)])/ra),3) for n,i in zip(names,G)},flush=True)
