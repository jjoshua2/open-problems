"""Create single-file LTS checker; upstream lower method attributed under Apache-2.0."""
from pathlib import Path
import json
p=Path(__file__).parent
source=next((p.parent/name/'run.py' for name in ('certified-hubbard-external-346726','lts_hubbard_comp346726') if (p.parent/name/'run.py').is_file()),None)
assert source is not None
orig=source.read_text()
upper=(p/'upper_reference.py').read_text().split('if __name__==')[0]
low=orig[orig.index('class Lattice:'):orig.index('# ---------------------------------------------------------------- data and main program')]
torus=orig[orig.index('def torus('):orig.index('def hopping(')]
# exact certificate section, with source namespace bound to this standalone module
ex=(p/'independent_extension.py').read_text();ex=ex[ex.index('import numpy as np, math, time, json, resource'):ex.index("if __name__=='__main__':")]
ex=ex.replace(" print('main',float(main),'resX',float(resX),'resZ',float(resZ),'PSD loss',float(loss),'lower',float(lo),flush=True)\n",'').replace(" Path('independent_result.json').write_text(json.dumps(out,indent=2));return lo",' return lo').replace('print("dimensions",R.mx,R.nz,len(R.f),R.no,flush=True);','')
header='''# Certified interval for 8x8 Hubbard torus, U=8, 28+28 particles.
# Lower relaxation: adapted from detochenko, public LeftToSolve PR #346726,
# pinned commit 233385b42ab8b2674d3e3724f8315071903efe11,
# Apache-2.0. See README for full license/NOTICE and changes.
# Original extension: add all 12 distinct ordered nearest-neighbor (a,b)
# three-body operators in both moment families; exact integer/radical dual certification.
# Upper is our independent earlier correlated bilinear Slater certificate.
'''
imports='''\nimport base64,itertools,math,sys,time,resource\nfrom fractions import Fraction\nimport numpy as np\nEPS=2.0**-53\nG1=128*EPS\nG2=4096*EPS\n\n# Public source operator and dual solver definitions follow, with attribution above.\n'''
main='''\n# Independent certificate uses its module namespace as orig, retaining attributed helpers.\norig=sys.modules[__name__]\n\ndef improved_lower():\n    far=[(x,y) for x in range(-2,3) for y in range(-2,3) if 2<=x*x+y*y<=5]\n    extra=[p for d in far for p in ((d,d),((0,0),d),(d,(0,0)))]\n    nb=[(1,0),(-1,0),(0,1),(0,-1)]\n    extra += [(a,b) for a,b in itertools.permutations(nb,2)]\n    model=Relaxation(8,8.0,56,extra)\n    assert model.no==[74,74,32,32] and model.nz==43104 and len(model.f)==942\n    solver=Solver(model)\n    best=-1e10;witness=None\n    for X,Fm,mu in solver.certificate(*solver.run(2500,0.03)):\n        # This float calculation merely selects a candidate. It is not the bound used.\n        val=certified_lower(model,X,Fm,mu)\n        if val>best:\n            best=val;witness=dict(X=X,mu=mu,**{f'F{i}':f for i,f in enumerate(Fm)})\n    assert witness is not None\n    del model,solver,X,Fm,mu\n    import gc;gc.collect()\n    exact_model=exact_relaxation()\n    lo=lower_eval(exact_model,witness)\n    scale=10**6\n    return Fraction((lo*scale).__floor__(),scale)\n\nif __name__=='__main__':\n    # Evaluate upper before building the larger relaxation, keeping peak memory bounded.\n    hi=upper_bound()\n    lo=improved_lower()\n    assert lo>=Fraction(-33891,40000), str(lo)\n    print(json.dumps({"interval":[str(lo),str(hi)]}))\n'''
(p/'standalone/run.py').write_text(header+upper+imports+torus+low+'\n'+ex+main)
(p/'standalone/claim.json').write_text(json.dumps({'interval':['-33891/40000','-160913/250000']},indent=2)+'\n')
