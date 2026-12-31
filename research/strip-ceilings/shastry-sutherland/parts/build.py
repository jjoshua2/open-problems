"""build.py state.pkl gates.pt upper size seconds out.py [seed size] [field.pkl]: puts the program together"""
import sys; ARG=sys.argv[1:]; sys.path[:0]=['/home/user/ss','/home/user/kag']; sys.argv=['x']; import json,pickle,copy,numpy as np,torch; from mfloop import setfield; import squeeze; from squeeze import Op
SRC,GT,UP,SIZE,SEC,OUT=ARG[:6]; m0=int(ARG[6]) if len(ARG)>6 else 30; z=pickle.load(open(SRC,'rb')); S,F=z[0],z[1]; p=torch.load(GT); D='/home/user/ss/run/'; rd=lambda f: open(D+f).read()
num=lambda x,k: float(f'{float(x):.{k}g}') if abs(x)>1e-7 else 0
field=[[{str(r):len(v) for r,v in F.st[y].items()},{f'{o}{ra}{rb}':[[num(x,6) for x in row] for row in M] for (o,ra,rb),M in sorted(F.T[y].items())}] for y in range(F.W)]
for s in F.st: assert s[0]['S']==0 and s[0]['E']==len(s[0])-1 and all(sorted(v.values())==list(range(len(v))) for v in s.values())
setfield(S,F); S=copy.deepcopy(S); S.truncate(m0); [S.sweep() for _ in range(3)]; print('seed',S.size(),S.energy()/S.W); seed=[{f'{j},{k}':[[num(x,5) for x in row] for row in M] for (j,k),M in sorted(a.items())} for a in S.AL]
gates=[[num(x,8) for x in q] for q in p]
su=open('/home/user/kag/su2.py').read(); a=su.index('@lru_cache(None)\ndef cg('); b=su.index("def path_op(n,ranks)"); c=su.index("def T(A):"); d=su.index("if __name__=='__main__'"); eng=su[a:b]+su[c:d]; i=eng.index('    def u1(S):'); j=eng.index('def polar(M):'); eng=eng[:i]+eng[j:]
eng=eng.replace('def times(X,M):          # last axis times a small matrix, using only its nonzero columns\n    return X@M\n','').replace("def mm(a,b): return np.tensordot(a,b,1)\n",'').replace("def T(A): return {k:m.T for k,m in A.items()}\n",'').replace('f_(','math.factorial(')
js=lambda x: json.dumps(x,separators=(',',':')).replace('0.','.').replace('-.','-.'); 
import re
def js(x): return re.sub(r'(?<![\d.])0\.(?=\d)','0.',json.dumps(x,separators=(',',':')))
t=rd('tail.txt').replace('@FIELD@',js(field)).replace('@SEED@',js(seed)).replace('@GATES@',js(gates))
h=rd('head.txt').replace('@UPPER@',UP).replace('@SIZE@',SIZE).replace('@SECONDS@',SEC).replace('@ROWS@',str(S.W//2))
s=h+rd('trusted1.txt')+"# ============================================ SEARCH FOR THE STRIP STATE (not trusted) ============================================\n# Matrix-product state with total-spin labels: a site tensor is {(j,k): matrix}, a bond matrix {k: matrix}, spins are doubled.\n"+eng+rd('trusted2.txt')+rd('trusted3.txt')+t
open(OUT,'w').write(s); print(len(s),'bytes; field',len(js(field)),'seed',len(js(seed)),'gates',len(js(gates)))
