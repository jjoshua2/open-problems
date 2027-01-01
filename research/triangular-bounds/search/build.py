import sys,os,re,json; sys.argv=['x']; exec(open('tlow.py').read().split("if __name__")[0])
name,four,mu=os.environ['X'].split(','); four=int(four); D=10**6
P=cluster(name); C=Dm(P,99,four); w=exact(C,np.load(f'x_{name}_99_{four}.npz')['x'],D)
terms=[(int(w[o]),op) for o in range(C.no) for op in C.orbs[o] if w[o]]; assert covers(P,terms,D,{(1,0):1})
reps=[[int(w[o])]+[list(p) for p in C.orbs[o][0]] for o in range(C.no) if w[o]]
low=open('lower.py').read().split('\n',3)[3]; up=open('upper.py').read().split('\n',1)[1]
bd=open('bound.py').read(); bd=bd[bd.index('U=2.0'):]
data='SITES='+repr(P)+'\nWEIGHTS=[\n'+'\n'.join('  '+', '.join(map(str,reps[i:i+4]))+',' for i in range(0,len(reps),4))+'\n]\n'
src='''"""Rigorous enclosure of the ground-state energy per site of the spin-1/2 triangular Heisenberg antiferromagnet.
Lower end: a weighted 18-spin cluster operator whose average over the lattice symmetries is the Hamiltonian, with its
smallest eigenvalue bounded by floating-point Cholesky and Rump's a-priori error bound.
Upper end: a product of identical infinite strips, each a matrix-product state; the state is found here by an untrusted
optimiser, and its energy is then bounded with every rounding error accounted for. See README.md."""
import os
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'): os.environ[v]='1'
import numpy as np, math, time, sys, json, itertools
from fractions import Fraction
START=time.time()
def say(*a,**k): print(f'[{time.time()-START:6.1f} s]',*a,file=sys.stderr,flush=True)

# ============================================ LOWER END ============================================
# The 18 sites (x, y) = x*a1 + y*a2; neighbours differ by +-(1,0), +-(0,1), +-(1,-1).
'''+data+'''# Each line of WEIGHTS: integer weight in units of 1/D, then a spin pair (or two disjoint pairs, meaning the product
# (S_i.S_j)(S_k.S_l)). It stands for the sum over the orbit of that operator under the symmetries of the cluster.
D=10**6
LOWER=Fraction("'''+mu+'''")
'''+low+'''
def orbit(op,G):
    return {tuple(sorted(tuple(sorted((g[a],g[b]))) for a,b in op)) for g in G}

# ============================================ UPPER END ============================================
# ---------- untrusted optimiser: anything it returns gives a valid (perhaps poor) upper end ----------
'''+up+'''
# ---------- trusted evaluation ----------
'''+bd+'''
def main():
    G=symmetries(SITES); terms=[(w,op) for w,*rep in WEIGHTS for op in orbit([tuple(p) for p in rep],G)]
    assert covers(SITES,terms,D,{(1,0):1}), 'weights do not average to the Hamiltonian'
    assert certify(SITES,terms,D,LOWER,say)
    say('lower end proved:',LOWER)
    S=optimise(9,[(32,8),(64,8),(128,5),(256,4),(440,5)],say,limit=330)
    # float32 numbers from here on are only the definition of the state
    e=certified_energy(S.AL,[S.mom[-1,:2],S.mom[0,:2]],log=say)
    hi=Fraction(math.ceil(Fraction(e)*10**7),10**7); say('upper end proved:',float(hi))
    print(json.dumps({"interval":[str(LOWER),str(hi)]}))
main()
'''
src=src.replace("for _ in range(n): S.sweep(**k)","for _ in range(n):\n            if time.time()-t<limit: S.sweep(**k)").replace("def optimise(W,plan,log=print,**k)","def optimise(W,plan,log=print,limit=1e9,**k)").replace(",round(time.time()-t,1),flush=True)",")")
open(os.path.expanduser('~/lts/run.py'),'w').write(src); print(len(src),len(reps))
