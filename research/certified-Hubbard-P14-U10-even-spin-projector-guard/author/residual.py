from pathlib import Path
from fractions import Fraction as F
import json,time,os,hashlib
import numpy as np
from scipy.linalg import cholesky
T=2**20;Q=2**40;Qr=2**100;Qc=2**48;eta=F(1,1024);deadline=float(os.environ['DEADLINE_MONOTONIC'])
labels,attempted,passed,rows,margin=map(int,Path('factor-complete.txt').read_text().split());assert labels==attempted==passed==73 and rows==73073 and margin>0
props=json.load(open('proposals.json'));assert len(props)==73
raw=np.fromfile('u-vectors.i64',dtype='<i8').reshape(73,1001)
ad=np.loadtxt('adj.tsv',dtype=np.int64);adj=[[] for _ in range(1001)]
for a,b,s in ad:adj[a].append((int(b),int(s)))
lines=[l.split() for l in open('base-diags.tsv')][:73073]
gamma=[];beta=[];records=[]
with open('angle-rows.tsv','w') as out:
 for k,p in enumerate(props):
  v=list(map(int,raw[k]));r0=F(sum(x*x for x in v),Q*Q);assert r0>0
  mu=F(p['p'],T);e=F(p['e_tick'],Q);assert mu>e and mu>0
  total=0
  for a in range(1001):
   s,b,i,N,D=map(int,lines[k*1001+a]);assert (s,b,i)==(0,p['rep'],a)
   z=(F(N,D)-e)*F(v[a],Q)+F(sum(sg*v[j] for j,sg in adj[a]),Q)
   x=z*z*Qr;ceil=x.__ceil__();assert F(ceil-1)<x<=ceil
   total+=ceil;out.write(f"{b}\t{a}\t{ceil}\n")
  R=F(total,Qr);delta=R/(r0*(mu-e)**2)
  ga=mu*(1-(1+1/eta)*delta);be=mu*(1+eta)/r0;assert be>0
  gamma.append(ga);beta.append(be);records.append(dict(rep=p['rep'],norm2=str(r0),R=str(R),mu=str(mu),e=str(e),delta2=str(delta),gamma=str(ga),beta=str(be)))
  assert time.monotonic()<deadline
Path('angle-receipt.json').write_text(json.dumps(records,indent=2)+'\n')
sm=np.loadtxt('spectator-map.tsv',dtype=np.int64);reps=sorted(set(sm[:,2]));assert [p['rep'] for p in props]==reps
ix=np.searchsorted(reps,sm[:,2]);rot=np.fromfile('rotations.i64',dtype='<i8').reshape(1001,14);sh=sm[:,3];masks=sm[:,1]
# Physical moving-spin wedge sign for rotation g.
sign=np.empty((1001,14),dtype=np.int64)
for a,m in enumerate(masks):
 occ=[j for j in range(14) if int(m)>>j&1];assert len(occ)==4
 for g in range(14):
  new=[(j+g)%14 for j in occ];sign[a,g]=(-1)**sum(new[i]>new[j] for i in range(4) for j in range(i+1,4))
uv=np.empty((1001,1001),dtype='<i8') # indexed spectator b, moving a
for b in range(1001):uv[b]=sign[:,sh[b]]*raw[ix[b],rot[:,sh[b]]]
uv.tofile('translated-u.i64')
ga=[gamma[i] for i in ix];be=[beta[i] for i in ix];g=F(json.load(open('target.json'))['g'])
h=hashlib.sha256();minD=None;lim=None;bad=0
for b in range(1001):
 for a in range(1001):
  d=ga[a]+ga[b]-g
  if minD is None or d<minD:minD=d;lim=(a,b)
  if d<=0:bad+=1
  h.update(f'{a}\t{b}\t{d}\n'.encode())
 assert time.monotonic()<deadline
Path('D-gate.json').write_text(json.dumps(dict(rows=1002001,nonpositive=bad,min_D=str(minD),limiting=lim,sha=h.hexdigest(),target=str(g)),indent=2)+'\n')
if bad:print('D POSITIVITY GATE NONWIN',bad,minD,lim,flush=True);raise SystemExit(7)
# Exact integer directed J, row receipts. Symmetry constructed one lower triangle.
J=np.empty((1001,1001),dtype=object);st0=time.monotonic()
with open('overlap-diagonal-receipt.tsv','w') as out:
 for b in range(1001):
  st=time.monotonic();t=F(Qc,1)/be[b];fl=t.__floor__();assert fl<=t<fl+1
  sumceil=0
  for a in range(1001):
   t=F(Qc*int(uv[b,a])**2,Q*Q)/(ga[a]+ga[b]-g);ce=t.__ceil__();assert ce-1<t<=ce;sumceil+=ce
  t=F(Qc*int(uv[b,b])**2,Q*Q)/(2*ga[b]-g);selfceil=t.__ceil__();assert selfceil-1<t<=selfceil
  J[b,b]=fl-sumceil-selfceil-1000;out.write(f'{b}\t{fl}\t{sumceil}\t{selfceil}\t{J[b,b]}\n')
  for a in range(b):
   t=-F(Qc*int(uv[b,a])*int(uv[a,b]),Q*Q)/(ga[a]+ga[b]-g);z=int(t);assert abs(t-z)<1 and (z==0 or (z>0)==(t>0));J[b,a]=J[a,b]=z
  if b==0:
   dt=time.monotonic()-st;forecast=2*dt*1001+120;print('first overlap row',dt,forecast,'remaining',deadline-time.monotonic(),flush=True);assert forecast<deadline-time.monotonic()
  assert time.monotonic()<deadline
assert max(abs(int(x)) for x in J.ravel())<2**82
with open('overlap-J.tsv','w') as out:
 for b in range(1001):
  for a in range(b+1):out.write(f'{b}\t{a}\t{J[b,a]}\n')
mat=np.asarray([float(F(int(x),Qc)) for x in J.ravel()]).reshape(1001,1001);assert np.isfinite(mat).all() and np.array_equal(mat,mat.T)
mat[np.diag_indices(1001)]-=2.**-20
try:Z=cholesky(mat,lower=True,check_finite=True)
except np.linalg.LinAlgError as e:
 print('DENSE FACTOR NONWIN',str(e),flush=True);raise SystemExit(8)
assert np.isfinite(Z).all();scaled=np.ldexp(Z,40);assert np.max(np.abs(scaled))<2**52
z=np.copysign(np.floor(np.abs(scaled)+.5),scaled).astype('<i8');assert np.max(np.abs(z))<2**52
z[np.tril_indices(1001)].tofile('dense-Z.i64')
