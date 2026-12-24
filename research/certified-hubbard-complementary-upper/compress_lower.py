"""Compact coordinate-orbit encoding of ext28 dual multipliers (no eigenspace basis dependence).
Reconstruct arbitrary dyadic matrices; the exact checker independently certifies their validity.
"""
import sys,os
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'lts_hubbard_finite_broad'))
from exact_finite import orig,operator_extra
import numpy as np,math,json,zlib,base64,lzma
from collections import deque

def orbits(n,gens,imag=False):
 # Each generator is (permutation, sign under imag conjugation). Hermitian swap is handled here.
 # signed coordinate equivalences; forced-zero orbits omitted.
 seen=set();out=[]
 for j in range(n):
  for k in range(j,n):
   if (j,k) in seen:continue
   vals={(j,k):1};todo=deque([(j,k)]);zero=False
   while todo:
    a,b=todo.popleft();s=vals[a,b]
    cand=[(b,a,-s if imag else s)]
    for p,sg in gens:cand.append((int(p[a]),int(p[b]),s*sg))
    for x,y,ss in cand:
     if (x,y) in vals:
      zero|=vals[x,y]!=ss
     else:vals[x,y]=ss;todo.append((x,y))
   seen.update(vals)
   if not zero:out.append((np.array([a for a,b in vals]),np.array([b for a,b in vals]),np.array(list(vals.values()))))
   else:out.append((np.array([a for a,b in vals]),np.array([b for a,b in vals]),np.zeros(len(vals),dtype=int)))
 assert len(seen)==n*n
 return out

def kept(lat,K,ty=None):
 gens=[lat.sub[K,lat.a]] if ty is not None and ty<2 else []
 for g in lat.ops[1:]:
  if g[K]==K and (g[g]==lat.a).all() and all((g[h]==h[g]).all() for h in gens):gens.append(g)
 grp=[lat.a];keep=[]
 for g in gens:
  if not any((g==h).all() for h in grp):grp=grp+[g[h] for h in grp];keep.append(g)
 return keep

def layout():
 lat=orig.Lattice(8);lat.nn=len(lat.reps)
 _,half,three,prs,tri=orig.local_operators(lat,operator_extra(8,'ext28'))
 x=[];f=[]
 for ty in range(4):
  for K in lat.reps:x.append(orbits(64,[(g,1) for g in kept(lat,K,ty)]))
 lst=[None]+prs;ix={q:i for i,q in enumerate(lst)}
 perm=lambda g:np.array([ix[q and (int(g[q[0]]),int(g[q[1]]))] for q in lst])
 for K in lat.reps:
  # Local little-group implementation has its own seen test, use same explicit generators.
  seen=[lat.a];gs=[]
  for g in lat.ops[1:]:
   if g[K]==K and (g[g]==lat.a).all() and all((g[h]==h[g]).all() for h in seen) and not any((g==h).all() for h in seen):
    gs.append(g);seen += [g[h] for h in seen]
  f.append((orbits(90,[(perm(g),1) for g in gs]+[(perm(lat.sub[0]),1)]),orbits(90,[(perm(g),1) for g in gs]+[(perm(lat.sub[0]),-1)],True)))
 return x,f

def project(A,O,bits,encode):
 out=np.zeros_like(A);coef=[]
 for i,j,sg in O:
  if sg.any():
   v=np.mean(sg*A[i,j]);q=round(float(v)*2**bits);coef.append(q);out[i,j]=sg*q/2**bits
 if encode:print('proj',float(np.max(abs(out-A))),end=';') if False else None
 return out,np.array(coef,np.int32 if bits<29 else np.int64)

def pack(bits_x,bits_f,bits_small):
 w=np.load(Path(__file__).resolve().parent.parent/'lts_hubbard_ext28_frozen/L8_U8_nf28_ext28.npz')
 x,fl=layout();out={};cs=[]
 def field(a,os,bits):
  r=[];vs=[]
  for A,O in zip(a,os):
   v,q=project(A,O,bits,True);r.append(v);vs.append(q)
  return np.array(r),np.concatenate(vs)
 out['X'],c=field(w['X'],x,bits_x);cs.append(('X',bits_x,c))
 for f in (0,1):
  k=f'F{f}';a=w[k];r,c=field(a.real,[q[0] for q in fl],bits_f);i,d=field(a.imag,[q[1] for q in fl],bits_f)
  out[k]=r+1j*i;cs.append((k+'r',bits_f,c));cs.append((k+'i',bits_f,d))
 for f in (2,3):
  k=f'F{f}';a=w[k];i,j=np.triu_indices(a.shape[-1]);r=np.rint(a.real[:,i,j]*2**bits_small).astype(np.int64);q=np.rint(a.imag[:,i,j]*2**bits_small).astype(np.int64)
  b=np.zeros_like(a);b[:,i,j]=(r+1j*q)/2**bits_small;b[:,j,i]=b[:,i,j].conj();out[k]=b;cs.append((k+'r',bits_small,r.ravel()));cs.append((k+'i',bits_small,q.ravel()))
 mu=np.rint(w['mu']*2**40).astype(np.int64);out['mu']=mu/2**40;cs.append(('mu',40,mu))
 # Byte-shuffle per array, concatenated blob; store signed integers compact.
 data=b'';meta=[]
 for k,b,c in cs:
  a=np.ascontiguousarray(c.astype('<i4' if np.max(abs(c),initial=0)<2**31 else '<i8'));d=a.view(np.uint8).reshape(-1,a.dtype.itemsize).T.copy().tobytes();meta.append((k,b,len(a),a.dtype.itemsize));data+=d
 comp=lzma.compress(data,preset=3);enc=base64.b85encode(comp).decode('ascii')
 assert all(np.array_equal(out[k],out[k].swapaxes(-1,-2).conj()) for k in ['X','F0','F1','F2','F3'])
 errs={k:float(np.max(abs(out[k]-w[k]))) for k in out}
 print(bits_x,bits_f,bits_small,'ncoeff',sum(len(c) for k,b,c in cs),'size',len(enc),'errs',errs)
 return out,meta,enc

if __name__=='__main__':
 for bits in [(24,24,28),(27,27,28),(28,28,29),(29,29,29),(30,30,30)]:
  out,meta,enc=pack(*bits)
  if len(enc)<410000:
   tag='orbit_'+str(bits[0]);np.savez_compressed(tag+'.npz',**out);Path(tag+'.json').write_text(json.dumps({'meta':meta,'payload':enc}))
