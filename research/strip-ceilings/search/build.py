import sys; sys.path.insert(0,'/home/user/kag'); OUT,SRC,UP,SIZE,SEC=sys.argv[1:6]; sys.argv=['x','4','96','1','o']
from su2k import *; import json,os
_,F,th=pickle.load(open(SRC,'rb')); T_=terms(F); lat=Kagome(4); net=Net(lat,circuit('hb',4)); plain={((p-p//24*24,q-p//24*24),((0,1),)) for _,p,q in net.plain}
E=[]
for (pos,pr),c in sorted(T_.items(),key=repr):
    if (pos,pr) in plain and abs(c-1)<1e-9: continue
    E.append([round(c,6)]+[int(pos[i]) for q in pr for i in q])
assert all(k in T_ for k in plain)
perms=[]; V=[]
for p in itertools.permutations(range(5)):
    M=perm_op(p); K=(M-M.T).ravel()
    if not K.any(): continue
    if np.linalg.matrix_rank(np.array(V+[K]))>len(V): V.append(K); perms.append(p)
print(len(V)); V=np.array(V); G=[]
for t in th:
    K=torch.tensordot(t.double(),generators(5),dims=([0],[0])).numpy().ravel(); c,*_=np.linalg.lstsq(V.T,K,rcond=None); assert np.abs(V.T@c-K).max()<1e-9; G.append([[round(float(x),7),list(p)] for x,p in zip(c,perms)])
su=open('su2.py').read(); a=su.index('@lru_cache(None)\ndef cg('); b=su.index("if __name__=='__main__'"); eng=su[a:b]
i=eng.index('    def u1(S):'); j=eng.index('def polar(M):'); eng=eng[:i]+eng[j:]
eng=eng.replace('def times(X,M):          # last axis times a small matrix, using only its nonzero columns\n    return X@M\n','').replace("def mm(a,b): return np.tensordot(a,b,1)\n",'').replace("def T(A): return {k:m.T for k,m in A.items()}\n",'').replace('f_(','math.factorial(')
ce=open('cert.py').read(); ce=ce[ce.index('U=2.0**-53'):].replace('import mpmath as mp\n','')
ce=ce.replace("for terms,path in cones:\n","for terms in cones:\n        path=order(terms)\n").replace("for _,p,q in plain","for p,q in plain").replace("for c,_ in cones for q,_ in c","for c in cones for q,_ in c")
jl=lambda X: '[\n'+',\n'.join(json.dumps(x,separators=(',',':')) for x in X)+']'
h=open('head.txt').read().replace('@UPPER@',UP).replace('@SIZE@',SIZE).replace('@SECONDS@',SEC).replace('45 fitted',f'{len(E)} fitted'); t=open('tail.txt').read().replace('@EDGE@',jl(E)).replace('@GATES@',jl(G)).replace('@MID@',str(int(int(SIZE)*.6)))
s=h+eng+'\n# ============================================ PROOF (trusted) ============================================\n'+ce+'\n'+t
os.makedirs(os.path.dirname(OUT),exist_ok=True); open(OUT,'w').write(s); print(len(s),len(E))
