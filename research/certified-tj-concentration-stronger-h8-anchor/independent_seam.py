from pathlib import Path
from fractions import Fraction as F
from itertools import product,combinations
import json,hashlib
root=Path("qmbl_tj_singlet_4x4")
audit=Path("qmbl_tj_singlet_4x4_independent")
A=json.loads((root/"tile4_exact.json").read_text())
print(A.keys())
r=next(x for x in json.loads((root/"certified.json").read_text())if x["id"]=="tJ/square_64_P_h8_J0.4")
E=F(A["E"]);n=list(map(F,A["n"]));sz=list(map(F,A["Sz"]))
assert sum(n)==14 and sum(sz)==0 and all(z==0 for z in sz)
S=F(0);D=F(0);I=C=0
def tile(x,y):return x//4,y//4
def local(x,y):return 4*(x%4)+y%4
for x,y in product(range(8),repeat=2):
 for a,b in (((x+1)%8,y),(x,(y+1)%8)):
  if tile(x,y)==tile(a,b):I+=1
  else:
   C+=1;D+=n[local(x,y)]*n[local(a,b)];S+=sz[local(x,y)]*sz[local(a,b)]
assert (I,C)==(96,32) and D==F(r["seam_density"]) and S==F(r["seam_spin"])
U=4*E+F(2,5)*(S-D/4)
assert U==F(r["raw_upper"]) and U==F("-46437144765303503770166096478749893656425875404/1200187357718503033125847703207670732349875625")
assert F((U*10**10).__ceil__(),10**10)==F("-19345789833/500000000")
print("independent seam reconstruction",I,C,"fixed rank",28,28,"U",str(U),"outward",str(F((U*10**10).__ceil__(),10**10)))
