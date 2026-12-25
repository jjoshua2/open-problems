import json,numpy as np
from pathlib import Path
from itertools import product,combinations
from functools import lru_cache
from scipy.linalg import eigh
from fractions import Fraction as F
p=Path('qmbl_shastry_tdl');frozen=json.loads("{\"T\":{\"0\":[[182444,343095,0,296385,-69794,-159497,26225,117584,748458,252809,-1124063,-962881],[-161734,-290345,-65225,-259104,-362515,-33186,-592728,-461046,512030,245380,-744734,-658176],[186682,43014,265852,-165853,441614,659683,-82561,-514346,-287867,699341,-11289,-692466],[-182444,0,-343095,296385,-69794,26225,159497,-117584,-748458,1124063,252809,-962881],[-186682,-265852,43014,-165853,441614,82561,659683,514346,287867,-11289,-699341,-692466],[161734,-65225,290345,-259104,-362515,-592728,33186,461046,-512030,744734,245380,-658176],[161734,65225,-290345,-259104,-362515,592728,-33186,461046,-512030,-744734,-245380,-658176],[-186682,265852,-43014,-165853,441614,-82561,-659683,514346,287867,11289,699341,-692466],[-182444,0,343095,296385,-69794,-26225,-159497,-117584,-748458,-1124063,-252809,-962881],[186682,-43014,-265852,-165853,441614,-659683,82561,-514346,-287867,-699341,11289,-692466],[-161734,290345,65225,-259104,-362515,33186,592728,-461046,512030,-245380,744734,-658176],[182444,-343095,0,296385,-69794,159497,-26225,117584,748458,-252809,1124063,-962881]],\"1\":[[258015,0,-485211,-419152,-98708,-31300,-226438,166288,1058481,1613500,-226864,1361718],[-228726,92243,410609,366431,-512669,-814608,203152,-652020,724118,1107901,-47259,930802],[264009,-375972,-60831,234548,624537,164462,925714,-727395,-407107,364187,919661,979295],[-258015,485211,0,-419152,-98708,226438,-31300,-166288,-1058481,226864,1613500,1361718],[-264009,-60831,375972,234548,624537,925714,-164462,727395,407107,919661,-364187,979295],[228726,-410609,92243,366431,-512669,-203152,-814608,652020,-724118,47259,1107901,930802],[228726,410609,-92243,366431,-512669,203152,814608,652020,-724118,-47259,-1107901,930802],[-264009,60831,-375972,234548,624537,-925714,164462,727395,407107,-919661,364187,979295],[-258015,-485211,0,-419152,-98708,-226438,31300,-166288,-1058481,-226864,-1613500,1361718],[264009,375972,60831,234548,624537,-164462,-925714,-727395,-407107,-364187,-919661,979295],[-228726,-92243,-410609,366431,-512669,814608,-203152,-652020,724118,-1107901,47259,930802],[258015,0,485211,-419152,-98708,31300,226438,166288,1058481,-1613500,226864,1361718]]},\"C0\":[[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,137424,-103134,-76356,2358,41902,35504,-15602,40112,16210,-26586,-42394,-30318],[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,103134,-31738,-100032,-57220,41620,46502,-8212,27326,-6964,-5530,-5068,-3090],[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,76356,-100032,1776,63304,12042,-8438,1942,10876,35512,-11750,-45192,-25982],[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,2358,57220,-63304,-82752,7574,31062,-16926,16794,-21990,6604,23326,16348],[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,41902,-41620,-12042,7574,42316,29560,21570,-1550,-19114,-12358,5730,-4358],[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-35504,46502,-8438,-31062,-29560,-6370,-33096,20198,7372,3226,-3740,2320],[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,15602,-8212,1942,16926,-21570,-33096,9192,-20972,26008,21478,-6630,6760],[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,40112,-27326,-10876,16794,-1550,-20198,20972,-23082,21544,20436,-5322,6598],[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,16210,6964,-35512,-21990,-19114,-7372,-26008,21544,33560,14524,-25094,-960],[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,26586,-5530,-11750,-6604,12358,3226,21478,-20436,-14524,10266,23170,15452],[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,42394,-5068,-45192,-23326,-5730,-3740,-6630,5322,25094,23170,-10350,9972],[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-30318,3090,25982,16348,-4358,-2320,-6760,6598,-960,-15452,-9972,-14186],[0,0,0,0,0,0,0,0,0,0,0,0,1982854,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,0,137424,76358,103134,-2360,41902,-4400,38530,40112,16210,-49050,9904,30318,0,0,0,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,0,-76358,1776,-100032,63304,-12040,640,8634,-10876,-35512,46430,4966,-25982,0,0,0,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,0,-103134,-100032,-31738,-57220,-41622,-5912,-46850,-27326,6964,6696,-3384,-3090,0,0,0,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,0,-2360,-63304,57220,-82752,-7576,6980,-34680,-16794,21990,-24156,-2058,16348,0,0,0,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,0,41902,12040,41622,-7576,42316,29350,21854,-1550,-19112,996,13586,4358,0,0,0,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,0,4400,640,-5912,-6980,-29350,-10876,-31700,-14058,27024,622,-22714,-7144,0,0,0,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,0,-38530,8634,-46850,34680,-21854,-31700,13698,25498,-652,-2662,2492,-216,0,0,0,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,0,40112,10876,27326,-16794,-1550,14058,-25498,-23082,21544,2238,-21000,-6598,0,0,0,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,0,16210,35512,-6964,21990,-19112,-27024,652,21544,33560,-18348,-22448,960,0,0,0,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,0,49050,46430,6696,24156,-996,622,-2662,-2238,18348,7530,-24204,-14788,0,0,0,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,0,-9904,4966,-3384,2058,-13586,-22714,2492,21000,22448,-24204,-7614,10936,0,0,0,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,0,30318,25982,3090,16348,4358,7144,216,-6598,960,14788,-10936,-14186,0,0,0,0,0,0,0,0,0,0,0,0],[137424,-103134,-76356,2358,41902,35504,-15602,40112,16210,-26586,-42394,-30318,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],[103134,-31738,-100032,-57220,41620,46502,-8212,27326,-6964,-5530,-5068,-3090,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],[76356,-100032,1776,63304,12042,-8438,1942,10876,35512,-11750,-45192,-25982,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],[2358,57220,-63304,-82752,7574,31062,-16926,16794,-21990,6604,23326,16348,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],[41902,-41620,-12042,7574,42316,29560,21570,-1550,-19114,-12358,5730,-4358,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],[-35504,46502,-8438,-31062,-29560,-6370,-33096,20198,7372,3226,-3740,2320,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],[15602,-8212,1942,16926,-21570,-33096,9192,-20972,26008,21478,-6630,6760,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],[40112,-27326,-10876,16794,-1550,-20198,20972,-23082,21544,20436,-5322,6598,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],[16210,6964,-35512,-21990,-19114,-7372,-26008,21544,33560,14524,-25094,-960,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],[26586,-5530,-11750,-6604,12358,3226,21478,-20436,-14524,10266,23170,15452,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],[42394,-5068,-45192,-23326,-5730,-3740,-6630,5322,25094,23170,-10350,9972,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],[-30318,3090,25982,16348,-4358,-2320,-6760,6598,-960,-15452,-9972,-14186,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0]],\"pp\":1,\"coefficients\":{\"0\":[[68719476736,0,0,0,0,0,0,0,0],[0,-5521261630,-4933504630,-120146576,-180113492,-29633690,-8554220,-855014,4523920],[0,1324144474,-5085069328,-9343620,-105892618,20134794,-7506352,107956,-855014],[0,-88878872,-436988538,-5254975632,-4692188116,-47281684,-130327034,-7506352,-8554220],[0,479904262,-35963694,1567367696,-5441500888,149845268,-47281684,20134794,-29633690],[0,15522596,27470450,-40052526,-337618838,-5441500888,-4692188116,-105892618,-180113492],[0,101778518,38030178,478833810,-40052526,1567367696,-5254975632,-9343620,-120146576],[0,10303752,6977624,38030178,27470450,-35963694,-436988538,-5085069328,-4933504630],[0,21046550,10303752,101778518,15522596,479904262,-88878872,1324144474,-5521261630]],\"1\":[[-11042491630,-9867012208,-240267126,-360214666,-59259192,-17108292,-1714708,9048478],[2648260890,-10170148030,-18676436,-211764110,40274940,-15012390,213506,-1714708],[-177741292,-873960236,-10509964054,-9384385658,-94551434,-260664196,-15012390,-17108292],[959825568,-71908296,3134701244,-10882975878,299703830,-94551434,40274940,-59259192],[31049242,54941630,-80097412,-675229532,-10882975878,-9384385658,-211764110,-360214666],[203553572,76047112,957668026,-80097412,3134701244,-10509964054,-18676436,-240267126],[20601692,13956716,76047112,54941630,-71908296,-873960236,-10170148030,-9867012208],[42075054,20601692,203553572,31049242,959825568,-177741292,2648260890,-11042491630]],\"-1\":[[-11042491630,-9867012208,-240267126,-360214666,-59259192,-17108292,-1714708,9048478],[2648260890,-10170148030,-18676436,-211764110,40274940,-15012390,213506,-1714708],[-177741292,-873960236,-10509964054,-9384385658,-94551434,-260664196,-15012390,-17108292],[959825568,-71908296,3134701244,-10882975878,299703830,-94551434,40274940,-59259192],[31049242,54941630,-80097412,-675229532,-10882975878,-9384385658,-211764110,-360214666],[203553572,76047112,957668026,-80097412,3134701244,-10509964054,-18676436,-240267126],[20601692,13956716,76047112,54941630,-71908296,-873960236,-10170148030,-9867012208],[42075054,20601692,203553572,31049242,959825568,-177741292,2648260890,-11042491630]]},\"result\":{\"norm\":\"149537463933018142865207394497912101429077374244027083205413679293166089462328510361750418817152\",\"energy\":\"-82446324939663548146950951327491802521375983882109246705521949489119164828448977784489437976983040\",\"raw\":\"-32205595679556073494902715362301485359912493703948924494344511519187173761112881947066186709759/74768731966509071432603697248956050714538687122013541602706839646583044731164255180875209408576\",\"upper\":\"-430736149/1000000000\"},\"source_sha\":\"08740b361090ec03c623c1a2969dba6a8fb878f2861cabc3f51c7db307ade699\"}")
import hashlib
assert hashlib.sha256((p/'q.npy').read_bytes()).hexdigest()==frozen['source_sha']
N=16;L=W=4
P=list(product(range(4),range(1,5)));IX={x:i for i,x in enumerate(P)}
def couple(p,q):
 x,y=p;i,j=q
 if abs(x-i)+abs(y-j)==1:return 4
 if abs(x-i)==abs(y-j)==1:
  if x%2==0 and y%2==0 and (i-x,j-y)==(1,1):return 5
  if x%2==1 and y%2==1 and (i-x,j-y)==(-1,-1):return 5
  if x%2==1 and y%2==0 and (i-x,j-y)==(1,-1):return 5
  if x%2==0 and y%2==1 and (i-x,j-y)==(-1,1):return 5
 return 0
ed=[(i,j,couple(a,b))for i,a in enumerate(P)for j,b in enumerate(P)if i<j and couple(a,b)]
pw=2**np.arange(N,dtype=np.int64);words=np.arange(2**N,dtype=np.int64);m=(words[:,None]//pw[None,:])%2
@lru_cache(None)
def basis(s):return words[m.sum(axis=1)==s+8]
@lru_cache(None)
def mappings(s,i,delta):
 x=basis(s);v=m[x,i]
 if delta==0:return s,np.arange(len(x)),np.arange(len(x)),2*v-1
 ii=np.flatnonzero((v+delta>=0)&(v+delta<=1));tt=s+delta;y=basis(tt);dest=np.searchsorted(y,x[ii]+delta*pw[i]);assert np.array_equal(y[dest],x[ii]+delta*pw[i]);return tt,ii,dest,np.ones(len(ii),np.int64)
def change(s,x,i,delta):
 t,ii,jj,z=mappings(s,i,delta);y=np.zeros((len(basis(t)),x.shape[1]),dtype=x.dtype);y[jj]=x[ii]*z[:,None];return t,y
@lru_cache(None)
def hop(s,i,j,delta):
 x=basis(s);a=m[x,i];b=m[x,j];ii=np.flatnonzero((a+delta>=0)&(a+delta<=1)&(b-delta>=0)&(b-delta<=1));dest=np.searchsorted(x,x[ii]+delta*(pw[i]-pw[j]));assert np.array_equal(x[dest],x[ii]+delta*(pw[i]-pw[j]));return ii,dest
def H(s,x):
 a=2*m[basis(s)]-1;diag=sum(w*a[:,i]*a[:,j]for i,j,w in ed)
 y=diag[:,None]*x
 for i,j,w in ed:
  for delta in (-1,1):
   ii,jj=hop(s,i,j,delta);y[jj]+=2*w*x[ii]
 return y
q0=np.load(p/'q.npy');q=q0[basis(0)].astype(float);q=q/np.linalg.norm(q);q=q[:,None]
def geometry(axis):
 X,Y=(8,4)if axis==0 else(4,8);sites=list(product(range(X),range(1,Y+1)));seam=[];check=[set(),set()]
 def loc(a):
  x,y=a;return (x//4 if axis==0 else (y-1)//4),IX[x%4,(y-1)%4+1]
 for k,a in enumerate(sites):
  for b in sites[k+1:]:
   w=couple(a,b)
   if not w:continue
   i,u=loc(a);j,v=loc(b)
   if i==j:check[i].add((*sorted((u,v)),w))
   else:
    if i>j:i,j,u,v=j,i,v,u
    seam.append((u,v,w))
 assert all(set(ed)==c for c in check)
 return sorted(seam)
def make_basis(sides,K,relax):
 Bs={}
 for s in (-1,0,1):
  X=np.concatenate([change(0,q,i,s)[1]for i in sides],axis=1)
  if s==0:X-=q@(q.T@X)
  u,sv,v=np.linalg.svd(X,full_matrices=False);k=min(K,int(sum(sv>1e-10)));A=u[:,:k]
  if s==0:A=np.column_stack((q,A))
  if relax:
   Y=H(s,A);Y-=A@(A.T@Y);u,sv,v=np.linalg.svd(Y,full_matrices=False);k=min(relax,int(sum(sv>1e-9)));A=np.column_stack((A,u[:,:k]))
  Bs[s]=A
 return Bs
def screen(axis,K,relax):
 seam=geometry(axis);A=make_basis(sorted({i for i,j,w in seam}),K,relax);B=make_basis(sorted({j for i,j,w in seam}),K,relax)
 ks=[(s,-s)for s in A if -s in B];dim=sum(A[s].shape[1]*B[t].shape[1]for s,t in ks);Hmat=np.zeros((dim,dim));off={};z=0
 for s,t in ks:
  na,nb=A[s].shape[1],B[t].shape[1];off[s,t]=slice(z,z+na*nb);z+=na*nb
  h=A[s].T@H(s,A[s]);k=B[t].T@H(t,B[t]);Hmat[off[s,t],off[s,t]]=np.kron(h,np.eye(nb))+np.kron(np.eye(na),k)
 for s,t in ks:
  for i,j,w in seam:
   for delta in (-1,0,1):
    ss,x=change(s,A[s],i,delta);tt,y=change(t,B[t],j,-delta)
    if (ss,tt)not in off:continue
    Hmat[off[ss,tt],off[s,t]]+=w*(1 if delta==0 else 2)*np.kron(A[ss].T@x,B[tt].T@y)
 assert np.max(abs(Hmat-Hmat.T))<1e-8
 e,w=eigh(Hmat,subset_by_index=[0,0]);print('PAIR SS',axis,K,relax,'seam',len(seam),'dims',[(s,a.shape[1])for s,a in A.items()],dim,float(e[0]/640),flush=True)
 return e,w,A,B,off,seam

from math import isqrt,ceil
import hashlib,sys
assert __debug__
SCALE=2**20;BITS=20
def rnd(x,b):
 assert x.dtype==np.int64 and int(np.abs(x).max())+(1<<(b-1))<2**63
 return np.sign(x)*((np.abs(x)+(1<<(b-1)))>>b)
Qbase=rnd(q0[basis(0)].astype(np.int64),9)[:,None]
par=1 if np.array_equal(Qbase,Qbase[::-1]) else -1
assert np.array_equal(Qbase,par*Qbase[::-1])
sides=[i for i,(x,y)in enumerate(P)if x in(0,3)or y in(1,4)];assert len(sides)==12
def raw(s):return np.concatenate([change(0,Qbase,i,s)[1]for i in sides],axis=1)
def transform_proposal():
 T={}
 for s in(0,1):
  A=raw(s);u,sv,v=np.linalg.svd(A.astype(float),full_matrices=False);assert min(sv)>1
  prop=(v.T/sv)*SCALE
  T[str(s)]=np.rint(prop*2**BITS).astype(np.int64).tolist()
 return T
def local_basis(T):
 B={}
 for s in(0,1):
  A=raw(s);X=np.array(T[str(s)],np.int64)
  assert X.shape==(12,12)and 12*int(abs(A).max())*int(abs(X).max())<2**63
  B[s]=rnd(A@X,BITS)
 B[0]=np.column_stack([Qbase,B[0]])
 assert np.array_equal(B[0][::-1],B[0]*np.array([par]+[-par]*12)[None,:])
 B[-1]=B[1][::-1].copy()
 return B
def gram(A,B):
 assert A.dtype==B.dtype==np.int64
 def n(x):
  if int(abs(x).max())**2*len(x)<2**63:return int((x*x).sum(axis=0).max())
  return max(sum(int(i)**2 for i in v)for v in x.T)
 assert isqrt(n(A)*n(B))<2**63
 return A.T@B
def matrices(T):
 B=local_basis(T);M=np.concatenate([np.full(B[s].shape[1],s)for s in(-1,0,1)]);K=len(M);assert K==37
 off={};z=0
 for s in(-1,0,1):a=B[s];off[s]=slice(z,z+a.shape[1]);z+=a.shape[1]
 G=np.zeros((K,K),np.int64);h=G.copy();O={}
 for s,a in B.items():
  assert 5*sum(w for i,j,w in ed)*int(abs(a).max())<2**63
  G[off[s],off[s]]=gram(a,a);h[off[s],off[s]]=gram(a,H(s,a))
 for i in sides:
  for d in(-1,0,1):
   W=np.zeros((K,K),np.int64)
   for s,a in B.items():
    t,x=change(s,a,i,d)
    if t in B:W[off[t],off[s]]=gram(B[t],x)
   O[i,d]=W
 assert np.array_equal(h,h.T)and np.array_equal(G,G.T)
 # local flip permutation and signs
 j=np.r_[np.arange(25,37),np.arange(12,25),np.arange(0,12)];sg=np.array([1]*12+[par]+[-par]*12+[1]*12)
 assert np.array_equal(M[j],-M)and np.array_equal(G[np.ix_(j,j)],G*sg[:,None]*sg[None,:])
 assert np.array_equal(h[np.ix_(j,j)],h*sg[:,None]*sg[None,:])
 for i in sides:
  assert np.array_equal(O[i,0][np.ix_(j,j)],-O[i,0]*sg[:,None]*sg[None,:])and np.array_equal(O[i,1][np.ix_(j,j)],O[i,-1]*sg[:,None]*sg[None,:])
 return B,M,j,sg,G,h,O
def second_seam():
 sites=list(product(range(8),range(1,9)));S=[]
 def loc(a):
  x,y=a;return (y-1)//4,x//4,IX[x%4,(y-1)%4+1]
 for i,a in enumerate(sites):
  for b in sites[i+1:]:
   w=couple(a,b)
   if not w:continue
   p,u,j=loc(a);q,v,l=loc(b)
   if p==q:continue
   if p>q:p,q,u,v,j,l=q,p,v,u,l,j
   S.append((u,v,j,l,w))
 return sorted(S)
T=frozen['T'];B,M,j,sg,G,HH,O=matrices(T);K=len(M);S=second_seam();seam=geometry(0);assert len(seam)==6 and len(S)==12
mask=M[:,None]+M[None,:];flips=sg[:,None]*sg[None,:]
def first_pair_proposal():
 g=G.astype(float)/SCALE**2;h=HH.astype(float)/SCALE**2
 sm=np.kron(g,g);hm=np.kron(h,g)+np.kron(g,h)
 for i,j,w in seam:
  for d in(-1,0,1):hm+=w*(1 if d==0 else 2)*np.kron(O[i,d].astype(float)/SCALE**2,O[j,-d].astype(float)/SCALE**2)
 idx=np.flatnonzero(mask.ravel()==0);sm=sm[np.ix_(idx,idx)];hm=hm[np.ix_(idx,idx)]
 e,V=eigh(sm);assert min(e)>0;X=V/np.sqrt(e);ev,v=eigh(X.T@hm@X,subset_by_index=[0,0]);q=np.zeros(K*K);q[idx]=X@v[:,0];q=np.rint(q*SCALE).astype(np.int64).reshape(K,K)
 return q,float(ev[0]/640)
C0=np.array(frozen['C0'],dtype=np.int64);pp=int(frozen['pp']);assert C0.shape==(K,K)and np.all(C0[mask!=0]==0)
assert np.array_equal(C0[np.ix_(j,j)],pp*C0*flips)
print('frozen first pair parity',pp,flush=True)
def action(A,T,axis):return np.moveaxis(np.tensordot(A,T,axes=(1,axis)),0,axis)
def response(T,u,i,d):
 A=rnd(O[i,d],16);assert K*int(abs(A).max())*int(abs(T).max())<2**63
 return rnd(action(A,T,u),24)
orders=[sorted({(u,i)for u,v,i,j,w in S}),sorted({(v,j)for u,v,i,j,w in S})]
def factors(order):
 D={}
 for s in(-1,0,1):
  X=np.stack(([C0]if s==0 else[])+[response(C0,u,i,s)for u,i in order],axis=-1);assert np.all(X[mask!=s]==0);D[s]=X
 assert np.array_equal(D[-1][np.ix_(j,j)],pp*D[1]*flips[...,None])
 zz=np.array([pp]+[-pp]*len(order));assert np.array_equal(D[0][np.ix_(j,j)],D[0]*flips[...,None]*zz)
 return D
A=factors(orders[0]);B=factors(orders[1]);X=np.concatenate([A[s]for s in(-1,0,1)]+[B[s]for s in(-1,0,1)],axis=-1);Q=X.reshape(K*K,-1);n,nr=Q.shape
assert int(abs(Q).max())**2*n<2**63
# Exact CRT for local superblock matrix elements, using only exact integer-representable BLAS dot products.
def primes():
 p=2**23-3
 while True:
  if all(p%i for i in range(3,isqrt(p)+1,2)):yield p
  p-=2
def element(ops):
 B=int(np.sum(Q*Q,axis=0,dtype=np.int64).max())
 for O in ops:B*=max(max(sum(abs(int(x))for x in y)for y in O),max(sum(abs(int(x))for x in y)for y in O.T))
 mod=1;res=np.zeros((nr,nr),dtype=object)
 for p in primes():
  assert K*(p-1)**2<2**53
  Qp=Q%p;U=Qp.reshape(X.shape).astype(float)
  for axis,O in enumerate(ops):
   mat=(O%p).astype(float);raw=action(mat,U,axis)
   assert np.all(raw==np.rint(raw));U=(raw.astype(np.int64)%p).astype(float)
  U=U.reshape(n,nr).astype(np.int64)
  # n=1369; p²*n <2^63, all partial products and sums bounded.
  assert n*(p-1)**2<2**63
  Dm=(Qp.T@U)%p
  step=((Dm.astype(object)-res)%p*pow(mod,-1,p))%p;res+=mod*step;mod*=p
  if mod>2*B:break
 for a in range(nr):
  for b in range(nr):
   if res[a,b]>mod//2:res[a,b]-=mod
   assert abs(res[a,b])<=B
 return res
def one(i,O0):return element([O0 if k==i else G for k in range(2)])
Gram=element([G,G]);Hmat=one(0,HH)+one(1,HH)
for i,j,w in seam:
 for d in(-1,0,1):Hmat+=w*(1 if d==0 else 2)*element([O[i,d],O[j,-d]])
assert np.array_equal(Gram,Gram.T)and np.array_equal(Hmat,Hmat.T)
idx={};z=0
for block,arr in [('A',A),('B',B)]:
 for s in(-1,0,1):r=arr[s].shape[-1];idx[block,s]=slice(z,z+r);z+=r
assert z==nr
def sub(M,a,b):return M[idx[a],idx[b]]
ks=[(s,-s)for s in A];dim=sum(A[s].shape[-1]*B[t].shape[-1]for s,t in ks);off={};z=0
sm=np.zeros((dim,dim),dtype=object);hm=sm.copy()
for s,t in ks:
 a,b=A[s].shape[-1],B[t].shape[-1];off[s,t]=slice(z,z+a*b);z+=a*b
 sl=off[s,t];ga=sub(Gram,('A',s),('A',s));gb=sub(Gram,('B',t),('B',t))
 sm[sl,sl]+=np.kron(ga,gb);hm[sl,sl]+=np.kron(sub(Hmat,('A',s),('A',s)),gb)+np.kron(ga,sub(Hmat,('B',t),('B',t)))
for u,v,i,j,w in S:
 for d in(-1,0,1):
  a=one(u,O[i,d]);b=one(v,O[j,-d])
  for s,t in ks:
   ss,tt=s+d,t-d
   if (ss,tt)not in off:continue
   hm[off[ss,tt],off[s,t]]+=w*(1 if d==0 else 2)*np.kron(sub(a,('A',ss),('A',s)),sub(b,('B',tt),('B',t)))
assert np.array_equal(hm,hm.T)and np.array_equal(sm,sm.T)
def propose():
 scale=float(max(abs(x)for x in sm.flat));S=sm.astype(float)/scale;H=hm.astype(float)/scale
 e,V=eigh(S);keep=e>1e-10;T=V[:,keep]/np.sqrt(e[keep]);v,w=eigh(T.T@H@T,subset_by_index=[0,0]);x=T@w[:,0]
 C={s:x[off[s,t]].reshape(A[s].shape[-1],B[t].shape[-1])for s,t in ks};mx=max(np.max(abs(c))for c in C.values());C={s:np.rint(c/mx*2**35).astype(np.int64)for s,c in C.items()}
 C[-1]=C[-1]+C[1];C[1]=C[-1].copy();a=np.array([1]+[-1]*len(orders[0]));b=np.array([1]+[-1]*len(orders[1]));C[0]=C[0]*(1+a[:,None]*b[None,:])
 print('PROPOSE',float(v[0]/1280),flush=True)
 return {str(s):c.tolist()for s,c in C.items()}
def verify(c):
 C={int(s):np.array(v,dtype=object)for s,v in c.items()};assert np.array_equal(C[-1],C[1])
 a=np.array([1]+[-1]*len(orders[0]));b=np.array([1]+[-1]*len(orders[1]));assert np.array_equal(C[0],C[0]*a[:,None]*b[None,:])
 for s,t in ks:assert C[s].shape==(A[s].shape[-1],B[t].shape[-1])and all(type(x)==int for x in C[s].flat)
 q=np.concatenate([C[s].ravel()for s,t in ks]);D=sum(int(x)*int(y)for x,y in zip(q,sm@q));E=sum(int(x)*int(y)for x,y in zip(q,hm@q));assert D>0
 raw=F(E,1280*D);upper=F(ceil(raw*10**9),10**9);assert upper<F(-428216320,10**9)
 print('EXACT',D,E,raw,upper,float(upper),flush=True)
 return dict(norm=str(D),energy=str(E),raw=str(raw),upper=str(upper))

r=verify(frozen['coefficients']);assert r==frozen['result'];print('PASS frozen exact hierarchical proof')
