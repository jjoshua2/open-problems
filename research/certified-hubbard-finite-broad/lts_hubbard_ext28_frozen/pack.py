from pathlib import Path
import json
p=Path(__file__).resolve().parent
orig=(p/'../lts_hubbard_comp346726/run.py').read_text()
upper=(p/'../lts_hubbard_upper2/run_bilinear.py').read_text().split('if __name__==')[0]
low=orig[orig.index('class Lattice:'):orig.index('# ---------------------------------------------------------------- data and main program')]
torus=orig[orig.index('def torus('):orig.index('def hopping(')]
ex=(p/'exact_finite.py').read_text();ex=ex[ex.index('import numpy as np, math, time, json, resource'):ex.index("if __name__=='__main__':")]
ex=ex.replace(" print('dimensions',R.mx,R.nz,len(R.f),R.no,flush=True)\n",'').replace(" print('main',float(main),'resX',float(resX),'resZ',float(resZ),'PSD loss',float(loss),'lower',float(lo),flush=True)\n",'').replace(" Path(output).write_text(json.dumps(out,indent=2));return lo",' return lo')
header='''# Certified interval for 8x8 Hubbard U=8, 28+28, periodic.
# Lower based on detochenko, LeftToSolve PR #346726, source blob
# ca1b7e106f633520c9e577363dd4fabe32c18a07, Apache-2.0.
# Our original extension: 12 ordered nearest pairs + 16 D4-closed ordered
# nearest/diagonal L-shaped pairs, exact independent dual enclosure.
# Prior independent correlated bilinear Slater upper unchanged.
'''
imports='''\nimport base64,itertools,math,sys,time,resource\nfrom fractions import Fraction\nimport numpy as np\nEPS=2.0**-53\nG1=128*EPS\nG2=4096*EPS\n'''
main='''\norig=sys.modules[__name__]

def improved_lower():
    model=Relaxation(8,8.0,56,operator_extra(8,'ext28'))
    assert model.no==[90,90,36,36] and model.nz==50889 and len(model.f)==993
    solver=Solver(model)
    best=-1e10;witness=None
    for X,Fm,mu in solver.certificate(*solver.run(2500,0.03)):
        val=certified_lower(model,X,Fm,mu)
        if val>best:
            best=val;witness=dict(X=X,mu=mu,**{f'F{i}':f for i,f in enumerate(Fm)})
    assert witness is not None
    del model,solver,X,Fm,mu
    import gc;gc.collect()
    exact_model=exact_relaxation(8,8,56,'ext28')
    lo=lower_eval(exact_model,witness,8,8,56,None)
    return Fraction((lo*10**6).__floor__(),10**6)

if __name__=='__main__':
    hi=upper_bound()
    lo=improved_lower()
    assert lo>=Fraction(-844179,1000000), str(lo)
    print(json.dumps({"interval":[str(lo),str(hi)]}))
'''
(p/'standalone/run.py').write_text(header+upper+imports+torus+low+'\n'+ex+main)
(p/'standalone/claim.json').write_text(json.dumps({'interval':['-844179/1000000','-160913/250000']},indent=2)+'\n')
