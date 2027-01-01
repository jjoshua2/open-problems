"""state file for the floors thread's search.py from its certificate kagome16.npz (X, T; L = 0)"""
import sys,json,lzma,pickle; sys.path.insert(0,__import__('os').environ['KAG_ENT']); import numpy as np, lattices
from search import Problem
from paths import paths
def load(name):
    z=np.load(name); h=json.loads(str(z['head'])); raw=np.frombuffer(lzma.decompress(z['data'].tobytes()),np.uint8); n=len(raw)//2; val=(raw[:n].astype(np.uint16)|(raw[n:].astype(np.uint16)<<8)).view(np.int16).astype(float); a=0; X=[]
    for (i,j,R,Q),step in zip(h['overlaps'],h['steps']):
        x={}
        for q,d in sorted(paths(len(R)).dim.items()): t=np.zeros((d,d)); k=d*(d+1)//2; t[np.tril_indices(d)]=val[a:a+k]*step; a+=k; x[q]=t+np.tril(t,-1).T
        X.append(x)
    assert a==n; return h,X
if __name__=='__main__':
    h,X=load(__import__('os').environ['KAG_ENT']+'/kagome16.npz'); print([len(o[2]) for o in h['overlaps']],h['T'],[max(float(abs(v).max()) for v in x.values()) for x in X])
