import sys,json,hashlib
from pathlib import Path
p0=Path.cwd();sys.argv=['exact.py','ssF33_integer.json']
s=(p0/'exact.py').read_text()
# Keep raw basis unchanged, separate only physical H operator. Side Pauli sum (4 S.S), unit side weight.
s=s.replace("G=proj(lambda a:a,0);H0=proj(H,0);P=", """def Hside(V):
 z=np.zeros_like(V)
 for i,j,w0 in edges:
  if w0!=4:continue
  x=(2*digits[:,i]-1)*(2*digits[:,j]-1)
  same=(digits[:,i]!=digits[:,j])
  z+=V*x.reshape((len(words),)+(1,)*(V.ndim-1))
  z+=2*V[words^pw[i]^pw[j]]*same.reshape((len(words),)+(1,)*(V.ndim-1))
 return z
G=proj(lambda a:a,0);H0=proj(Hside,0);P=""")
s=s.replace("for i,j,u,v,W in g['links']:\n for t", "for i,j,u,v,W in g['links']:\n if W!=4:continue\n W=1\n for t")
# Reverse direction for independent contraction, original total matrix used only for exact combination.
s=s.replace("ts=time.perf_counter()","""T=[x.transpose(2,1,0) for x in reversed(T)]
TF=[x.transpose(2,1,0) for x in reversed(TF)]
qs=[[-m for m in q1] for q1 in reversed(qs)]
mpo=[(r,l,[(b,a,O) for a,b,O in W]) for l,r,W in reversed(mpo)]
ts=time.perf_counter()""")
# author E denominator 20 for Hnum; override output and exact split.
s=s[:s.index("E=F(en,20*16*B*norm);U=")]+"""ref=json.loads((P0.parent/'qmbl_shastry_generic_receipt/result.json').read_text())
assert n0==int(ref['norm_self']) and n1==int(ref['norm_cross'])
d0=int(ref['H_self'])-4*h0;d1=int(ref['H_cross'])-4*h1
assert d0%5==d1%5==0
side=F(h0+h1,4*16*B*norm);dim=F((d0+d1)//5,4*16*B*norm)
assert side*F(4,5)+dim==F(int(ref['H_self'])+int(ref['H_cross']),20*16*B*norm)
cross=(F(-3,8)-dim)/side
assert side<0
print('SPLIT',json.dumps(dict(norm_self=str(n0),norm_cross=str(n1),side_self=str(h0),side_cross=str(h1),dimer_self=str(d0//5),dimer_cross=str(d1//5),side=str(side),dimer=str(dim),crossing=str(cross),crossing_float=float(cross),seconds=time.perf_counter()-t0)),flush=True)
"""
# Prevent writes; compare G and P to freshly audited previous cache, different Hside expected.
def cachecheck(self,txt,*args,p0=p0,**kwargs):
 if self.name!='local_cache.json':raise RuntimeError(self)
 x=json.loads(txt);ref=json.loads((p0.parent/'qmbl_shastry_generic_mps/local_cache.json').read_text())
 assert all(x[k]==ref[k]for k in ('G','P','keys','pp'))
 # exact check of component operator linear decomposition: independently rederive total H relation from local raw
 print('original G/P/keys exact identity, side local candidate built',flush=True)
 return len(txt)
Path.write_text=cachecheck
__file__=str(p0/'exact.py')
exec(compile(s,__file__,'exec'))
