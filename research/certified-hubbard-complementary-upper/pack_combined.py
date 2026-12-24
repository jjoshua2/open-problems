"""Combine our compressed ext28 exact dual with raidwaleed's external credited upper regeneration."""
from pathlib import Path
import json
p=Path(__file__).resolve().parent
orig=(p/'../lts_hubbard_comp346726/run.py').read_text()
lower=orig[orig.index('class Lattice:'):orig.index('# ---------------------------------------------------------------- data and main program')]
torus=orig[orig.index('def torus('):orig.index('def hopping(')]
ex=(p/'../lts_hubbard_finite_broad/exact_finite.py').read_text()
ex=ex[ex.index('import numpy as np, math, time, json, resource'):ex.index("if __name__=='__main__':")]
ex=ex.replace(" print('dimensions',R.mx,R.nz,len(R.f),R.no,flush=True)\n",'').replace(" print('main',float(main),'resX',float(resX),'resZ',float(resZ),'PSD loss',float(loss),'lower',float(lo),flush=True)\n",'').replace(" Path(output).write_text(json.dumps(out,indent=2));return lo",' return lo')
up=(p/'run.py').read_text()
up_aux=up[up.index('def check('):up.index('# =============================================================================\n# PART 1')]
up_code=up[up.index('QN_LOC ='):up.index('# =============================================================================\n# PART 3')]
# Explicit additional conservative slack in the attributed upper radii; same state and weights.
up_code=up_code.replace('sr\n','sr\n') # retained unchanged except evaluation radii below
up_code=up_code.replace("num_hi += cc * hm_q + abs(cc) * hr_q","num_hi += cc * hm_q + 16 * abs(cc) * hr_q").replace("den_lo += cc * sm_q - abs(cc) * sr_q","den_lo += cc * sm_q - 16 * abs(cc) * sr_q").replace("den_hi += cc * sm_q + abs(cc) * sr_q","den_hi += cc * sm_q + 16 * abs(cc) * sr_q")
comp=(p/'compress_lower.py').read_text()
comp=comp[comp.index('def orbits('):comp.index('def project(')]
decoder='''
def reconstruct(meta,payload):
    raw=lzma.decompress(base64.b85decode(payload));offset=0;co={};bits={}
    for key,b,n,nb in meta:
        t=n*nb;z=np.frombuffer(raw[offset:offset+t],dtype=np.uint8).reshape(nb,n).T.copy()
        a=z.view('<i4' if nb==4 else '<i8').reshape(n);co[key]=a;bits[key]=b;offset+=t
    assert offset==len(raw)
    x,f=layout();out={}
    def decode(key,O,shape):
        w=co[key];off=0;result=[]
        for group in O:
            A=np.zeros(shape)
            for i,j,sg in group:
                if sg.any():
                    A[i,j]=sg*int(w[off])/2**bits[key];off+=1
            result.append(A)
        assert off==len(w)
        return np.array(result)
    out['X']=decode('X',x,(64,64))
    for k in ('F0','F1'):
        out[k]=decode(k+'r',[q[0] for q in f],(90,90))+1j*decode(k+'i',[q[1] for q in f],(90,90))
    for k in ('F2','F3'):
        i,j=np.triu_indices(36)
        r=co[k+'r'].reshape(15,-1)/2**bits[k+'r'];im=co[k+'i'].reshape(15,-1)/2**bits[k+'i']
        a=np.zeros((15,36,36),complex);a[:,i,j]=r+1j*im;a[:,j,i]=a[:,i,j].conj();out[k]=a
    out['mu']=co['mu']/2**bits['mu']
    return out
'''
header='''# Joint finite 8x8 Hubbard U=8, N_up=N_down=28 certified enclosure.
# LOWER: PQG/local moment framework adapted from detochenko, LTS PR #346726,
# original source blob ca1b7e106f633520c9e577363dd4fabe32c18a07 (Apache-2.0).
# Our ext28 original enlargement, rational interval certificate and compact orbit witness.
# UPPER: credited independent work of raidwaleed, LTS PR #349888, pinned
# head 7d706f6fcc8ae0ded448a09ba25883ae7f0e252c, run.py blob
# 271d4d407663c044ae9d1c32eace7f33af99f9b3 (Apache-2.0).
# The upper generator/evaluator is their work, not our original result.
# A 16x inflation of their enclosure radii is added as conservative slack.
import os
for e in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[e]='1'
import base64,lzma,itertools,math,sys,time,resource,json
from collections import deque
from fractions import Fraction
import numpy as np
orig=sys.modules[__name__]
EPS=2.0**-53
G1=128*EPS
G2=4096*EPS
'''
w=json.loads((p/'orbit_30.json').read_text())
blob='\nMETA='+repr(w['meta'])+'\nPAYLOAD=(\n'+'\n'.join(repr(w['payload'][i:i+100]) for i in range(0,len(w['payload']),100))+'\n)\n'
main='''
if __name__=='__main__':
    import gc
    t=time.perf_counter()
    w=reconstruct(META,PAYLOAD)
    proposal=Relaxation(8,8.0,56,operator_extra(8,'ext28'))
    solver=Solver(proposal)
    best=-1e9;winner=None
    for X,Fm,mu in solver.certificate(w['X'],solver.reduce([w[f'F{i}'] for i in range(4)]),stops=(0,3,6,10,15,22,32,48)):
        v=certified_lower(proposal,X,Fm,mu)
        if v>best:
            best=v;winner=dict(X=X,mu=mu,**{f'F{i}':x for i,x in enumerate(Fm)})
    assert winner is not None
    del proposal,solver,X,Fm,mu,w;gc.collect()
    model=exact_relaxation(8,8,56,'ext28')
    w=winner
    lo=lower_eval(model,w,8,8,56,None)
    print('# exact lower seconds',time.perf_counter()-t,'raw',str(lo),'RSS KiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
    del model,w,winner;gc.collect()
    t=time.perf_counter()
    hi,sr,hr=certify_ub_dmrg_krylov()
    print('# attributed upper seconds',time.perf_counter()-t,'raw',str(hi),'max radii',sr,hr,'RSS KiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
    print(json.dumps({"interval":[frac_floor_dec(lo,6),frac_ceil_dec(hi,8)]}))
'''
d=p/'combined';d.mkdir(exist_ok=True)
(d/'run.py').write_text(header+torus+lower+'\n'+ex+'\n'+comp+'\n'+decoder+'\n'+up_aux+'\n'+up_code+blob+main)
print('standalone size', (d/'run.py').stat().st_size)
assert (d/'run.py').stat().st_size<500000
