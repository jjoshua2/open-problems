"""Check support margin and replay original credited ordinary certificate for L>=24."""
import external_lower_tmp as ref
import base64,lzma,json
from fractions import Fraction as F
from itertools import combinations

header= lzma.decompress(base64.b85decode(ref.SOS)).split(b'\n',1)[0];w,params,ranks,triples,mults,scales=json.loads(header);assert w==22
# All ordinary source polynomial monomials on square patch [0,21]^2, and every pair
# product lives in that same patch. For L>=24 the embedding is injective; the
# maximal coordinate difference 21 is strictly below L-1. D4/translation maps
# descend to real affine finite-lattice symmetries.
for g in ref.basis(w,params):
 for k,*p in g:assert len(set(p))==len(p) and all(0<=i<w*w for i in p)
# Source stationarity translates triple to margin one, and enumerates every
# incident bond. The entire support including its neighbors lies in [0,21]^2.
# No neighbor missed through opposite seam since its coordinate span <=21<L-1.
maxspan=0
for a in triples:
 x0,y0=map(min,zip(*a));pts=[(x-x0+1,y-y0+1) for x,y in a];assert len(set(pts))==3 and all(1<=x<=20 and 1<=y<=20 for x,y in pts)
 allp=set(pts)|{(x+dx,y+dy) for x,y in pts for dx,dy in ((1,0),(-1,0),(0,1),(0,-1))};assert all(0<=x<=21 and 0<=y<=21 for x,y in allp)
 maxspan=max(maxspan,max(max(p[i] for p in allp)-min(p[i] for p in allp) for i in (0,1)))
print('For every L>=24 patch injective, no missed incident bonds; max stationary support span',maxspan,flush=True)
# Use credited source's exact integer full coefficient check; no upper routine.
lo=ref.lower();print('L>=24 LOWER',lo,float(lo),flush=True)
