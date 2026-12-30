"""Save the same off-grid singlet pair in a separate directory for the NumPy replay."""
import json
import os
import sys
from donors import CASES, train

job, D, scratch = sys.argv[1:]
assert job in ('ring4','ring6')
n,width,ne,a,b,default = CASES[job]
mid,delta = (a+b)/2,(b-a)/8
CASES[job] = n,width,ne,mid-delta,mid+delta,default
os.makedirs(scratch,exist_ok=False)
result = train(job,int(D),872,scratch)
print(json.dumps(result,allow_nan=False))
