"""Separate sensitivity run, one quarter of the original donor separation."""
import json
import sys
import tempfile
from donors import CASES, train

job = sys.argv[1]
assert job=='chain' or job.startswith('ring')
n,width,ne,a,b,D = CASES[job]
mid,delta = (a+b)/2,(b-a)/8
CASES[job] = n,width,ne,mid-delta,mid+delta,D
with tempfile.TemporaryDirectory() as scratch:
    data = train(job,256,872,scratch)
print(json.dumps(data,allow_nan=False))
