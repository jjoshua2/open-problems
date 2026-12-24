import numpy as np
from itertools import combinations
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize
from double_star_scan import build
N=13; A=build(N,[(0,i) for i in range(1,7)]);B=build(N,list(combinations(range(1,4),2))+list(combinations(range(4,7),2))); C=build(N,[(i,i+6) for i in range(1,7)])
d=5/6

def ev(x):
 a,b=x
 e=eigsh(a*A+b*B+C,k=1,which='SA',tol=1e-10,return_eigenvectors=False)[0]/4-4.5*d
 val=e/(2*(a+b)+6*(1+d))
 print('a,b',*x,'bound',val,flush=True);return -val
opt=minimize(ev,[3.7,3.7],method='Nelder-Mead',options={'xatol':1e-3,'fatol':1e-9});print(opt.x,opt.fun)
