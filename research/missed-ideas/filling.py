import numpy as np,itertools,random
random.seed(1)
B={'bcc':[(0,1,1),(1,0,1),(1,1,0)],'fcc':[(-1,1,1),(1,-1,1),(1,1,-1)]}
def waves(b):
    n=np.array(list(itertools.product(range(-7,8),repeat=3)));g=n@np.array(B[b]);k2=(g**2).sum(1);o=np.argsort(k2,kind='stable');return g[o],k2[o]
def run(b,ns,N,rs):
    # scale: V=N*4pi/3 rs^3 ; g units: k = s*g ; det(B)*s^3 = (2pi)^3/V
    V=N*4*np.pi/3*rs**3; s=((2*np.pi)**3/V/abs(np.linalg.det(np.array(B[b],float))))**(1/3)
    g,k2=waves(b); out=[]
    for n in ns:
        e=k2[n-1]; core=np.where(k2<e)[0]; sh=np.where(k2==e)[0]; m=n-len(core)
        if m==len(sh): out.append((n,'closed'));continue
        def W(I,J):
            q=((g[I][:,None]-g[J][None])**2).sum(-1).astype(float); return np.where(q>0,1/np.where(q>0,q,1),0)
        S=W(sh,sh);C=W(sh,core).sum(1)
        f=lambda x:(S[np.ix_(x,x)].sum()+2*C[x].sum())
        c=-2*np.pi/(V*N*s*s)*1e6
        lex=f(list(range(m)));rnd=np.mean([f(random.sample(range(len(sh)),m)) for _ in range(300)])
        best=-1
        for _ in range(60):
            x=random.sample(range(len(sh)),m)
            imp=True
            while imp:
                imp=False;cur=f(x)
                for i in range(m):
                    for j in range(len(sh)):
                        if j in x: continue
                        y=x[:];y[i]=j
                        v=f(y)
                        if v>cur+1e-12: x=y;cur=v;imp=True
            best=max(best,f(x))
        out.append((n,f'{m}/{len(sh)}',f'best-lex {c*(best-lex):.2f}',f'best-random {c*(best-rnd):.2f}'))
    return out
print('bcc27 rs10',run('bcc',[27],27,10)); print('bcc27 rs1',run('bcc',[27],27,1))
for a,b in ((85,51),(105,35),(133,19),(115,69),(161,23),(141,47),(189,27),(145,87),(183,61)): print('fcc',a,b,'rs30',run('fcc',[a,b],a+b,30))
