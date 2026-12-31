"""build.py state.pkl upper size seconds out.py [seed size] [tol]: puts the program together; state.pkl = (strip, gate per total spin, option)"""
import sys; ARG=sys.argv[1:]; from kg import *; sys.argv=['x']; from mfloop import setfield; from squeeze import squeeze; import json,base64
SRC,UP,SIZE,SEC,OUT=ARG[:5]; m0=int(ARG[5]) if len(ARG)>5 else 30; tol=float(ARG[6]) if len(ARG)>6 else 1e-3
S,R,o=pickle.load(open(SRC,'rb')); assert o==0; R=[torch.tensor(r) for r in R]; L=Seam(4,o); E=L.values(S.AL); E={q:{h:x.clone().requires_grad_(True) for h,x in v.items()} for q,v in E.items()}; e=L.energy(L.dens(E),gate(R)); e.backward(); print('energy %.7f'%((float(e)+L.pl)/L.n))
F=mf.Field(L.n,L.plain,[(L.sorted[q],{h:x.grad.numpy() for h,x in E[q].items()},L.ops[q][2],L.ops[q][3]) for q in L.keys],tol); setfield(S,F); G=squeeze(S,F,tol); setfield(S,G); print('channels',max(sum(q.values()) for q in G.count),'energy in the field %.7f'%(S.energy()/L.n)); pickle.dump((S,G,R),open(OUT+'.pkl','wb'))
def pack(M): M=np.asarray(M,np.float64); s=float(f'{max(abs(M).max(),1e-12)/32700:.8g}'); return [s,base64.b64encode(np.rint(M/s).astype('<i2').tobytes()).decode()]
for s in G.st: assert s[0]['S']==0 and s[0]['E']==len(s[0])-1 and all(sorted(v.values())==list(range(len(v))) for v in s.values())
field=[[{str(r):len(v) for r,v in G.st[y].items()},{f'{o}{ra}{rb}':pack(M) for (o,ra,rb),M in sorted(G.T[y].items())}] for y in range(G.W)]
S.truncate(m0); [S.sweep() for _ in range(3)]; print('seed',S.size(),S.energy()/S.W); seed=[{f'{j},{k}':[M.shape[1]]+pack(M) for (j,k),M in sorted(a.items())} for a in S.AL]; gt=[pack(r) for r in R]
su=open('/home/user/kag/su2.py').read(); a=su.index('@lru_cache(None)\ndef cg('); b=su.index("def path_op(n,ranks)"); c=su.index("def T(A):"); d=su.index("if __name__=='__main__'"); eng=su[a:b]+su[c:d]; i=eng.index('    def u1(S):'); j=eng.index('def polar(M):'); eng=eng[:i]+eng[j:]
eng=eng.replace('def times(X,M):          # last axis times a small matrix, using only its nonzero columns\n    return X@M\n','').replace("def mm(a,b): return np.tensordot(a,b,1)\n",'').replace("def T(A): return {k:m.T for k,m in A.items()}\n",'').replace('f_(','math.factorial(')
js=lambda x: json.dumps(x,separators=(',',':')); rd=lambda f: open('run/'+f).read()
t=rd('tail.txt').replace('@FIELD@',js(field)).replace('@SEED@',js(seed)).replace('@GATE@',js(gt)); h=rd('head.txt').replace('@UPPER@',UP).replace('@SIZE@',SIZE).replace('@SECONDS@',SEC).replace('@ROWS@','4')
s=h+rd('trusted1.txt')+"# ============================================ SEARCH FOR THE STRIP STATE (not trusted) ============================================\n# Matrix-product state with total-spin labels: a site tensor is {(j,k): matrix}, a bond matrix {k: matrix}, spins are doubled.\n"+eng+rd('trusted2.txt')+rd('trusted3.txt')+t
open(OUT,'w').write(s); print(len(s),'bytes; field',len(js(field)),'seed',len(js(seed)),'gates',len(js(gt)))
