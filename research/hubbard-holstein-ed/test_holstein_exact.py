"""Independent Python Fraction Rayleigh contraction, validates exact integer kernel."""
import ctypes as c
from fractions import Fraction as F
from math import factorial,prod
from itertools import combinations
import os
os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from pathlib import Path
lib=c.CDLL(str(Path(__file__).parent/'holstein.so'))
I=np.ctypeslib.ndpointer(np.int32,flags='C_CONTIGUOUS');Q=np.ctypeslib.ndpointer(np.int64,flags='C_CONTIGUOUS')
lib.init.argtypes=[c.c_int,c.c_int,c.c_int];lib.init.restype=c.c_int
lib.nphon.restype=c.c_int
lib.phonon_codes.argtypes=[I]
lib.exact_rayleigh.argtypes=[Q,c.c_int,c.c_int,c.c_int,c.c_int,c.c_char_p,c.c_char_p,c.c_int]
lib.exact_rayleigh.restype=c.c_int
for L,nf,m in [(2,1,2),(3,1,3),(4,2,3)]:
 n=lib.init(L,nf,m);npn=lib.nphon();codes=np.empty(npn,dtype=np.int32);lib.phonon_codes(codes)
 caps=[tuple((int(z)>>(4*j))&15 for j in range(L)) for z in codes];pci={t:i for i,t in enumerate(caps)}
 states=sorted(sum(1<<i for i in ids) for ids in combinations(range(L),nf));ns=len(states);ii={v:i for i,v in enumerate(states)}
 rng=np.random.default_rng(21);A=rng.integers(-15,16,size=n,dtype=np.int64)
 aa=c.create_string_buffer(100);bb=c.create_string_buffer(100)
 U,w,g=F(2),F(3,4),F(1,2);offset=F(L-4*nf)*g*g/w
 # use explicit U=2,w=.25,g=.5, because 4offset may be fractional at w=.75
 w=F(1,4);offset=F(L-4*nf)*g*g/w
 ints=[int(4*z) for z in (U,w,g,offset)]
 assert lib.exact_rayleigh(A,*ints,aa,bb,100)
 C=A.reshape(ns,ns,npn)
 E=N=F()
 for i,u in enumerate(states):
  for j,d in enumerate(states):
   for k,p in enumerate(caps):
    a=int(C[i,j,k]);norm=prod(factorial(q) for q in p)
    N+=a*a*norm;E+=a*a*norm*(U*(u&d).bit_count()+w*sum(p)+offset)
    for sp,b in enumerate((u,d)):
     for p0 in range(L):
      for p1 in (p0-1,p0+1):
       if not 0<=p1<L or not(b>>p0&1) or b>>p1&1:continue
       b1=b^(1<<p0);sign=(-1)**((b&((1<<p0)-1)).bit_count()+(b1&((1<<p1)-1)).bit_count())
       target=ii[b1^(1<<p1)]
       a2=int(C[target,j,k] if sp==0 else C[i,target,k])
       E-=a*a2*norm*sign
    for s in range(L):
     charge=(u>>s&1)+(d>>s&1)-1
     for delta in (-1,1):
      p1=list(p);p1[s]+=delta;p1=tuple(p1)
      if p1 not in pci:continue
      a2=int(C[i,j,pci[p1]])
      action=1 if delta==1 else p[s]
      f1=prod(factorial(q) for q in p1)
      E+=g*charge*a*a2*action*f1
 cert=F(int(aa.value),int(bb.value));assert cert==E/N,(L,nf,m,cert,E/N)
 print('exact rayleigh equality',L,nf,m,n,cert)
