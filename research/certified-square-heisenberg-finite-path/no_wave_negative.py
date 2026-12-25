import numpy as np
from fractions import Fraction as F
z,triples,lam=read_seed();sparse,coords,offsets,labels=make_map(triples)
assert len(coords)==20 and len(labels)==42828
r,c,v=sparse;mask=(c<offsets[15])|(c>=offsets[20])
r,c,v=r[mask],c[mask],v[mask]
c=np.where(c>=offsets[20],c-(offsets[20]-offsets[15]),c)
rowids=np.unique(r);assert tuple(rowids[:2])==(0,1)
r=np.searchsorted(rowids,r)
sub=(r,c,v);co=coords[:15];off=offsets[:16];zz=z[:15]
assert c.max()<off[-1]+len(lam)
print("NO WAVE REPAIR",len(rowids),"moments",len(r),"entries",flush=True)
# Reuse deterministic original Gauss-Newton procedure with precisely the valid
# no-periodic-wave map. All trial factors/multipliers are still untrusted.
schedule=[(1e-4,200),(1e-5,300),(1e-6,300),(1e-7,400),(1e-8,480),(1e-9,480)]
zz,ll=repair(sub,co,off,zz,lam,len(rowids),schedule)
tot=exact_totals(sub,co,zz,ll,len(rowids));A,B=map(int,tot[:2]);S=sum(map(abs,tot[2:]));assert B>0
lo=-3*F(A+S,2*B);print("NO WAVE EXACT A B S",A,B,S,"L1",str(lo),float(lo),flush=True)
# For TDL charge 2/pi from the source argument, already reviewed; no finite 2/pi.
c=F(31831,50000);th=-3*(A+c*S)/(2*B);print("NO WAVE TDL",str(th),float(th),flush=True)
# Exact final factors are reproducible from seed and schedule. Record hash of
# concatenated rounded integer witness + scaling and multiplier strings.
import hashlib,json
gs=[52-math.frexp(float(np.max(abs(w))))[1]for w in zz];G=max(gs)
h=hashlib.sha256()
h.update(json.dumps(gs,separators=(",",":")).encode())
for w,g in zip(zz,gs,strict=True):h.update(np.rint(np.ldexp(w,g)).astype("<i8").tobytes())
h.update(json.dumps([str(round(math.ldexp(float(w),2*G)))for w in ll],separators=(",",":")).encode())
print("NO WAVE WITNESS SHA256",h.hexdigest(),flush=True)
