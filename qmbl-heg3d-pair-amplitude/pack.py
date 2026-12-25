"""parameter text file of the C++ engine -> npz for state.py. usage: pack.py params.txt out.npz qmax [N_up] [lattice]"""
import sys, numpy as np
rows=[l.split() for l in open(sys.argv[1]) if l[0]!='#']; L=[r for r in rows if r[0]=='L']; M=[r for r in rows if r[0]=='M']; cap=[float(r[3]) for r in rows if r[0]=='3c']; rows=[r for r in rows if r[0] not in ('L','M','3c')]; qmax=int(sys.argv[3])
from state import half, lifts, like_lifts
lat=sys.argv[5] if len(sys.argv)>5 else 'sc'; _,st=half(lat,qmax); ns=st.max()+1; out={}
for name,key in (('U','u'),('Y','y'),('S','s'),('T','t')):
    r=[(int(a),int(b),float(x)) for n,a,b,x in rows if n==name]; m=max([b for _,b,_ in r]+[0])+1; A=np.zeros((2,m))
    for a,b,x in r: A[a,b]=x
    out[key]=A
m=max([int(b) for n,a,b,_ in rows if n=='T' and a=='0']+[-1])+1
if m<out['t'].shape[1]: out['like']=out['t'][0,:m]                                    # t of like spins, when it ends earlier than that of unlike spins
r3=[(n,int(a),int(b),float(x)) for n,a,b,x in rows if n[0]=='3']; m=max([max(a%100,b%100) for _,a,b,_ in r3]+[0])+1; w={n:np.zeros((2*m,2*m)) for n in ('3v','3a','3r','3d','3z')}
for n,a,b,x in r3: w[n][a//100*m+a%100,b//100*m+b%100]=x
if cap: out['cap']=np.array(cap[0])                                                      # cap of the three-electron terms per electron
for n,key in (('3v','v'),('3a','a'),('3z','z')): out[key]=(w[n]+w[n].T)/2
out['r'],out['d']=w['3r'],w['3d']                                                        # motion of three electrons
if not any(out[k].any() for k in 'rdz'): del out['r'],out['d'],out['z']
if L:
    cls=lifts(lat,int(sys.argv[4]))[3]; m=[cls.index(tuple(map(int,r[1:7]))) for r in L]; out['l']=np.zeros(max(m)+1); out['l'][m]=[float(r[7]) for r in L]
if M:
    cls=like_lifts(lat,int(sys.argv[4]))[3]; m=[cls.index(tuple(map(int,r[1:7]))) for r in M]; out['m']=np.zeros(max(m)+1); out['m'][m]=[float(r[7]) for r in M]
bad={n for n,*_ in rows}-{'U','Y','S','T','3v','3a','3r','3d','3z'}
if bad: raise SystemExit('groups not in state.py: %s'%bad)
np.savez(sys.argv[2],**out); print({k:np.shape(v) for k,v in out.items()})
