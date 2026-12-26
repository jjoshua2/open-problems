from fractions import Fraction as F
from itertools import product
from math import ceil
import json
ref=json.loads("[{\"id\":\"TFIsing/square_inf_3.04438\",\"h\":\"152219/50000\",\"U\":\"-2018575597/625000000\",\"N\":1,\"b\":2,\"scope\":\"TDL-compatible-density\",\"a\":\"152219/200000\",\"T\":\"0\",\"Wupper\":\"-1423795143/40000000000\",\"raw_N\":\"1423795143/46341247922\",\"mean_N\":\"1423795143/46341247922\",\"floor_1e6\":30724,\"min_entangled_bonds\":null,\"positivity_below_T\":\"1423795143/13862960000\",\"Tc_down6\":102704},{\"id\":\"TFIsing/square_inf_3.04438\",\"h\":\"152219/50000\",\"U\":\"-2018575597/625000000\",\"N\":1,\"b\":2,\"scope\":\"TDL-compatible-density\",\"a\":\"152219/200000\",\"T\":\"1/20\",\"Wupper\":\"-730647143/40000000000\",\"raw_N\":\"730647143/46341247922\",\"mean_N\":\"730647143/46341247922\",\"floor_1e6\":15766,\"min_entangled_bonds\":null,\"positivity_below_T\":\"1423795143/13862960000\",\"Tc_down6\":102704},{\"id\":\"TFIsing/square_inf_3.04438\",\"h\":\"152219/50000\",\"U\":\"-2018575597/625000000\",\"N\":1,\"b\":2,\"scope\":\"TDL-compatible-density\",\"a\":\"152219/200000\",\"T\":\"1/10\",\"Wupper\":\"-37499143/40000000000\",\"raw_N\":\"37499143/46341247922\",\"mean_N\":\"37499143/46341247922\",\"floor_1e6\":809,\"min_entangled_bonds\":null,\"positivity_below_T\":\"1423795143/13862960000\",\"Tc_down6\":102704},{\"id\":\"TFIsing/square_256_P_3.05\",\"h\":\"61/20\",\"U\":\"-323491414977/100000000000\",\"N\":256,\"b\":512,\"scope\":\"finite-P\",\"a\":\"61/80\",\"T\":\"0\",\"Wupper\":\"-7210164977/200000000000\",\"raw_N\":\"7210164977/232562500000\",\"mean_N\":\"7210164977/232562500000\",\"floor_1e6\":31003,\"min_entangled_bonds\":32,\"positivity_below_T\":\"7210164977/69314800000\",\"Tc_down6\":104020},{\"id\":\"TFIsing/square_256_P_3.05\",\"h\":\"61/20\",\"U\":\"-323491414977/100000000000\",\"N\":256,\"b\":512,\"scope\":\"finite-P\",\"a\":\"61/80\",\"T\":\"1/20\",\"Wupper\":\"-3744424977/200000000000\",\"raw_N\":\"3744424977/232562500000\",\"mean_N\":\"3744424977/232562500000\",\"floor_1e6\":16100,\"min_entangled_bonds\":17,\"positivity_below_T\":\"7210164977/69314800000\",\"Tc_down6\":104020},{\"id\":\"TFIsing/square_256_P_3.05\",\"h\":\"61/20\",\"U\":\"-323491414977/100000000000\",\"N\":256,\"b\":512,\"scope\":\"finite-P\",\"a\":\"61/80\",\"T\":\"1/10\",\"Wupper\":\"-278684977/200000000000\",\"raw_N\":\"278684977/232562500000\",\"mean_N\":\"278684977/232562500000\",\"floor_1e6\":1198,\"min_entangled_bonds\":2,\"positivity_below_T\":\"7210164977/69314800000\",\"Tc_down6\":104020},{\"id\":\"TFIsing/square_64_O_3\",\"h\":\"3\",\"U\":\"-316260338897/100000000000\",\"N\":64,\"b\":112,\"scope\":\"finite-O\",\"a\":\"3/4\",\"T\":\"0\",\"Wupper\":\"-5322838897/175000000000\",\"raw_N\":\"5322838897/196875000000\",\"mean_N\":\"5322838897/196875000000\",\"floor_1e6\":27036,\"min_entangled_bonds\":7,\"positivity_below_T\":\"5322838897/69314800000\",\"Tc_down6\":76792},{\"id\":\"TFIsing/square_64_O_3\",\"h\":\"3\",\"U\":\"-316260338897/100000000000\",\"N\":64,\"b\":112,\"scope\":\"finite-O\",\"a\":\"3/4\",\"T\":\"1/20\",\"Wupper\":\"-1857098897/175000000000\",\"raw_N\":\"1857098897/196875000000\",\"mean_N\":\"1857098897/196875000000\",\"floor_1e6\":9432,\"min_entangled_bonds\":3,\"positivity_below_T\":\"5322838897/69314800000\",\"Tc_down6\":76792},{\"id\":\"TFIsing/square_64_O_3\",\"h\":\"3\",\"U\":\"-316260338897/100000000000\",\"N\":64,\"b\":112,\"scope\":\"finite-O\",\"a\":\"3/4\",\"T\":\"1/10\",\"Wupper\":\"1608641103/175000000000\",\"raw_N\":\"-536213701/65625000000\",\"mean_N\":\"0\",\"floor_1e6\":0,\"min_entangled_bonds\":0,\"positivity_below_T\":\"5322838897/69314800000\",\"Tc_down6\":76792}]\n")
# Different log enclosure: ln2=sum_{k>=1} 1/(k 2^k)
s=sum(F(1,k*2**k) for k in range(1,40))
assert s < F(693148,10**6) and s+F(1,40*2**39)<F(693148,10**6)
for r in ref:
 a=F(r["h"])/4;n=r["N"];b=r["b"];t=F(r["T"]);u=F(r["U"])
 # Elementwise independently using bit flip and partial transpose for second index.
 w=[[int(i==j)*(1+a*a-a*(2-2*i.bit_count()))-int(i==(j^3)) for j in range(4)] for i in range(4)]
 v=[1-a,0,0,-1-a];s=[0,1,-1,0]
 for i,j in product(range(4),repeat=2):
  assert w[i][j]==v[i]*v[j]+s[i]*s[j]+a*a*s[(i&2)|(j&1)]*s[(j&2)|(i&1)]
 if n>1:
  L={64:8,256:16}[n];degs=[]
  for i in range(n):
   x,y=divmod(i,L)
   degs.append(sum(0<=x+dx<L and 0<=y+dy<L or r["scope"]=="finite-P" for dx,dy in [(1,0),(-1,0),(0,1),(0,-1)]))
  assert sum(degs)==2*b and all(d<=4 for d in degs)
 E=n*(u+t*F(693148,10**6));bound=(E+a*(4*n-2*b))/b+1+a*a
 neg=max(0,-bound/(2*a*a))
 assert F(r["Wupper"])==bound and F(r["mean_N"])==neg and int(neg*10**6)==r["floor_1e6"]
 assert n==1 or ceil(2*b*neg)==r["min_entangled_bonds"]
 tc=-(b*(1+a*a)+n*u+a*(4*n-2*b))/(n*F(693148,10**6))
 assert F(r["positivity_below_T"])==tc
print("alternate bit matrix, literal degrees, independent log, 9 rows PASS")
