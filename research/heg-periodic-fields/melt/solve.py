"""Extend the previous matrix builder without changing the original experiments."""
import sys
sys.path.insert(0,'cycles')
from pathlib import Path
src=Path('cycles/iterate.py').read_text()
src=src.replace("out=Path('cycles')","out=Path('melt')").replace("('steps'+item","('direct'+item")
src=src.replace("    return steps,strength",'''    M=np.eye(23)-P@C@Q@C.T
    rhs=P@(C@Q@b-f)
    u=np.linalg.solve(M,rhs)
    a=-Q@(b+C.T@u)
    assert np.linalg.norm(u+P@(f+C@a))<1e-7
    for frac in [.5,1.]:
        steps[str(frac)+'solve']=(frac*u,frac*np.r_[a,-mu@a])
    return steps,strength''').replace("    result=report","""    keys=list(steps)
    def tab(k):
        i=keys.index(k);w=r[:,i]**2
        return np.stack([w,w*t[:,i]],1).reshape(*X.shape[:2],2)
    vs8={k:pair(tab('8'),tab(k)) for k in keys[-2:]}
    print('vs8',item,vs8,flush=True)
    result=report""").replace('dict(strength=strength,result=result)','dict(strength=strength,result=result,vs8=vs8)')
exec(compile(src,'extended_iterate','exec'))
