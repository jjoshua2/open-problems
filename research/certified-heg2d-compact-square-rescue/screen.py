from multi_old import run_multi
from fractions import Fraction as Q
import json
miss={d['id'] for d in json.load(open('predecessor_excluded.json'))};assert len(miss)==3
# Only previous misses. Explicit rational tighter common f/e scale computed once per actual stretch then checked.
# Low-density b fine enough to remove the 0.005 grid quantization.
p57=['1.1','1.15','1.2','1.25','1.3']
l57=list(map(Q,['2.575','2.6','2.625','2.65','2.675','2.7','2.725']))
g57=list(map(Q,['0.9','1','1.05','1.1','1.15']))
for p in map(Q,p57):
 run_multi(57,p,l57,g57,bgrid=[Q(i,1000) for i in range(50,105)],target_ids={x for x in miss if 'square_57_' in x},Nup=57)
# Larger N113 two remaining densities: coarse stretch first then local. Target b includes both density scales.
p113=['1','1.05','1.1','1.15','1.2','1.25']
l113=list(map(Q,['2.1','2.175','2.25','2.325','2.4','2.6','2.625','2.65','2.675','2.7','2.725']))
g113=list(map(Q,['0.75','0.8','0.85','0.95','1','1.05','1.1']))
for p in map(Q,p113):
 run_multi(113,p,l113,g113,bgrid=sorted(set(Q(i,1000) for i in range(50,105)) | {Q(i,250) for i in range(60,126)}),target_ids={x for x in miss if 'square_113_' in x},Nup=113)
