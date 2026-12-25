#!/usr/bin/env python3
"""Exact projected t-J finite pair coherence caps. Pure stdlib."""
import itertools as it, json
from fractions import Fraction as F
from collections import defaultdict,Counter
ANCHORS = json.loads(r'''[{"instance":"tJ/square_16_O_h2_J0.4","observable":"NN_hole_pairs","upper":"179215179/250000000","source_sha":"d78b7184f03b8068222ccfb2b53df470ba17c26e"},{"instance":"tJ/square_26_P_h2_J0.3","observable":"NN_hole_pairs","upper":"430924159/500000000","source_sha":"3f863dc29b27a0f8b4285b13a9b0d4185c622705"},{"instance":"tJ/square_26_P_h2_J0.4","observable":"NN_hole_pairs","upper":"113615489/125000000","source_sha":"0725a0da04906029c0dc0305377a6f0d4de9df2b"},{"instance":"tJ/square_26_P_h2_J0.5","observable":"NN_hole_pairs","upper":"472459387/500000000","source_sha":"21968e03c2bddce252d99da47e50b78e7646e6d3"},{"instance":"tJ/square_26_P_h4_J0.3","observable":"NN_hole_pairs","upper":"2749710603/1000000000","source_sha":"526a82a94508d138813ff1e92e222403de6a7558"},{"instance":"tJ/square_26_P_h4_J0.3","observable":"indicator_at_least_3_NN_pairs","upper":"87475797/125000000","source_sha":"526a82a94508d138813ff1e92e222403de6a7558"},{"instance":"tJ/square_26_P_h4_J0.4","observable":"NN_hole_pairs","upper":"2923072507/1000000000","source_sha":"4bbb389013553082732539e92bc3a527a45425c2"},{"instance":"tJ/square_26_P_h4_J0.4","observable":"indicator_at_least_3_NN_pairs","upper":"759905461/1000000000","source_sha":"4bbb389013553082732539e92bc3a527a45425c2"},{"instance":"tJ/square_26_P_h4_J0.5","observable":"NN_hole_pairs","upper":"767247961/250000000","source_sha":"74bf0355e382fc01cafa25e2da96ca9da4361a6e"},{"instance":"tJ/square_26_P_h4_J0.5","observable":"indicator_at_least_3_NN_pairs","upper":"810713363/1000000000","source_sha":"74bf0355e382fc01cafa25e2da96ca9da4361a6e"}]''')
THERMAL=json.loads(r'''[["tJ/square_16_O_h2_J0.4","1/200","727097/1000000"],["tJ/square_16_O_h2_J0.4","1/100","737293/1000000"],["tJ/square_16_O_h2_J0.4","1/50","756511/1000000"],["tJ/square_16_O_h2_J0.4","3/100","771631/1000000"],["tJ/square_16_O_h2_J0.4","1/20","801559/1000000"],["tJ/square_16_O_h2_J0.4","3/40","419173/500000"],["tJ/square_16_O_h2_J0.4","1/10","435043/500000"],["tJ/square_16_O_h2_J0.4","3/20","917519/1000000"],["tJ/square_16_O_h2_J0.4","1/5","954727/1000000"],["tJ/square_16_O_h2_J0.4","3/10","997433/1000000"],["tJ/square_16_O_h2_J0.4","1/2","1"],["tJ/square_16_O_h2_J0.4","1","1"],["tJ/square_16_O_h2_J0.4","2","1"],["tJ/square_16_O_h2_J0.4","5","893021/1000000"],["tJ/square_16_O_h2_J0.4","10","74561/100000"],["tJ/square_16_O_h2_J0.4","20","603157/1000000"],["tJ/square_16_O_h2_J0.4","50","113013/250000"],["tJ/square_16_O_h2_J0.4","100","374083/1000000"],["tJ/square_16_O_h2_J0.4","250","76837/250000"],["tJ/square_16_O_h2_J0.4","500","137407/500000"],["tJ/square_16_O_h2_J0.4","1000","252321/1000000"],["tJ/square_26_P_h2_J0.3","1/200","869917/1000000"],["tJ/square_26_P_h2_J0.3","1/100","877961/1000000"],["tJ/square_26_P_h2_J0.3","1/50","35759/40000"],["tJ/square_26_P_h2_J0.3","3/100","906871/1000000"],["tJ/square_26_P_h2_J0.3","1/20","4653/5000"],["tJ/square_26_P_h2_J0.3","3/40","95619/100000"],["tJ/square_26_P_h2_J0.3","1/10","975259/1000000"],["tJ/square_26_P_h2_J0.3","3/20","31159/31250"],["tJ/square_26_P_h2_J0.3","1/5","1"],["tJ/square_26_P_h2_J0.3","3/10","1"],["tJ/square_26_P_h2_J0.3","1/2","1"],["tJ/square_26_P_h2_J0.3","1","1"],["tJ/square_26_P_h2_J0.3","2","1"],["tJ/square_26_P_h2_J0.3","5","2916/3125"],["tJ/square_26_P_h2_J0.3","10","776701/1000000"],["tJ/square_26_P_h2_J0.3","20","615629/1000000"],["tJ/square_26_P_h2_J0.3","50","44021/100000"],["tJ/square_26_P_h2_J0.3","100","351807/1000000"],["tJ/square_26_P_h2_J0.3","250","866/3125"],["tJ/square_26_P_h2_J0.3","500","3768/15625"],["tJ/square_26_P_h2_J0.3","1000","216499/1000000"],["tJ/square_26_P_h2_J0.4","1/200","457461/500000"],["tJ/square_26_P_h2_J0.4","1/100","184181/200000"],["tJ/square_26_P_h2_J0.4","1/50","932823/1000000"],["tJ/square_26_P_h2_J0.4","3/100","37787/40000"],["tJ/square_26_P_h2_J0.4","1/20","48091/50000"],["tJ/square_26_P_h2_J0.4","3/40","61223/62500"],["tJ/square_26_P_h2_J0.4","1/10","30993/31250"],["tJ/square_26_P_h2_J0.4","3/20","1"],["tJ/square_26_P_h2_J0.4","1/5","1"],["tJ/square_26_P_h2_J0.4","3/10","1"],["tJ/square_26_P_h2_J0.4","1/2","1"],["tJ/square_26_P_h2_J0.4","1","1"],["tJ/square_26_P_h2_J0.4","2","1"],["tJ/square_26_P_h2_J0.4","5","485689/500000"],["tJ/square_26_P_h2_J0.4","10","818547/1000000"],["tJ/square_26_P_h2_J0.4","20","323607/500000"],["tJ/square_26_P_h2_J0.4","50","454741/1000000"],["tJ/square_26_P_h2_J0.4","100","361647/1000000"],["tJ/square_26_P_h2_J0.4","250","28301/100000"],["tJ/square_26_P_h2_J0.4","500","9807/40000"],["tJ/square_26_P_h2_J0.4","1000","43853/200000"],["tJ/square_26_P_h2_J0.5","1/200","950319/1000000"],["tJ/square_26_P_h2_J0.5","1/100","954279/1000000"],["tJ/square_26_P_h2_J0.5","1/50","962173/1000000"],["tJ/square_26_P_h2_J0.5","3/100","194007/200000"],["tJ/square_26_P_h2_J0.5","1/20","245717/250000"],["tJ/square_26_P_h2_J0.5","3/40","62119/62500"],["tJ/square_26_P_h2_J0.5","1/10","999381/1000000"],["tJ/square_26_P_h2_J0.5","3/20","1"],["tJ/square_26_P_h2_J0.5","1/5","1"],["tJ/square_26_P_h2_J0.5","3/10","1"],["tJ/square_26_P_h2_J0.5","1/2","1"],["tJ/square_26_P_h2_J0.5","1","1"],["tJ/square_26_P_h2_J0.5","2","1"],["tJ/square_26_P_h2_J0.5","5","498107/500000"],["tJ/square_26_P_h2_J0.5","10","106997/125000"],["tJ/square_26_P_h2_J0.5","20","339427/500000"],["tJ/square_26_P_h2_J0.5","50","238483/500000"],["tJ/square_26_P_h2_J0.5","100","37671/100000"],["tJ/square_26_P_h2_J0.5","250","292019/1000000"],["tJ/square_26_P_h2_J0.5","500","251321/1000000"],["tJ/square_26_P_h2_J0.5","1000","111743/500000"],["tJ/square_26_P_h4_J0.3","1/200","88583/125000"],["tJ/square_26_P_h4_J0.3","1/100","717489/1000000"],["tJ/square_26_P_h4_J0.3","1/50","735043/1000000"],["tJ/square_26_P_h4_J0.3","3/100","188117/250000"],["tJ/square_26_P_h4_J0.3","1/20","393459/500000"],["tJ/square_26_P_h4_J0.3","3/40","2073/2500"],["tJ/square_26_P_h4_J0.3","1/10","870569/1000000"],["tJ/square_26_P_h4_J0.3","3/20","465927/500000"],["tJ/square_26_P_h4_J0.3","1/5","30587/31250"],["tJ/square_26_P_h4_J0.3","3/10","1"],["tJ/square_26_P_h4_J0.3","1/2","1"],["tJ/square_26_P_h4_J0.3","1","1"],["tJ/square_26_P_h4_J0.3","2","1"],["tJ/square_26_P_h4_J0.3","5","99051/125000"],["tJ/square_26_P_h4_J0.3","10","294319/500000"],["tJ/square_26_P_h4_J0.3","20","84091/200000"],["tJ/square_26_P_h4_J0.3","50","12517/50000"],["tJ/square_26_P_h4_J0.3","100","173533/1000000"],["tJ/square_26_P_h4_J0.3","250","113637/1000000"],["tJ/square_26_P_h4_J0.3","500","2713/31250"],["tJ/square_26_P_h4_J0.3","1000","17341/250000"],["tJ/square_26_P_h4_J0.4","1/200","192163/250000"],["tJ/square_26_P_h4_J0.4","1/100","155473/200000"],["tJ/square_26_P_h4_J0.4","1/50","794689/1000000"],["tJ/square_26_P_h4_J0.4","3/100","1299/1600"],["tJ/square_26_P_h4_J0.4","1/20","845821/1000000"],["tJ/square_26_P_h4_J0.4","3/40","13822/15625"],["tJ/square_26_P_h4_J0.4","1/10","457717/500000"],["tJ/square_26_P_h4_J0.4","3/20","484333/500000"],["tJ/square_26_P_h4_J0.4","1/5","997137/1000000"],["tJ/square_26_P_h4_J0.4","3/10","1"],["tJ/square_26_P_h4_J0.4","1/2","1"],["tJ/square_26_P_h4_J0.4","1","1"],["tJ/square_26_P_h4_J0.4","2","1"],["tJ/square_26_P_h4_J0.4","5","833979/1000000"],["tJ/square_26_P_h4_J0.4","10","77349/125000"],["tJ/square_26_P_h4_J0.4","20","86653/200000"],["tJ/square_26_P_h4_J0.4","50","254171/1000000"],["tJ/square_26_P_h4_J0.4","100","87969/500000"],["tJ/square_26_P_h4_J0.4","250","114957/1000000"],["tJ/square_26_P_h4_J0.4","500","87669/1000000"],["tJ/square_26_P_h4_J0.4","1000","69923/1000000"],["tJ/square_26_P_h4_J0.5","1/200","5121/6250"],["tJ/square_26_P_h4_J0.5","1/100","827971/1000000"],["tJ/square_26_P_h4_J0.5","1/50","422543/500000"],["tJ/square_26_P_h4_J0.5","3/100","431027/500000"],["tJ/square_26_P_h4_J0.5","1/20","891499/1000000"],["tJ/square_26_P_h4_J0.5","3/40","461259/500000"],["tJ/square_26_P_h4_J0.5","1/10","952927/1000000"],["tJ/square_26_P_h4_J0.5","3/20","495179/500000"],["tJ/square_26_P_h4_J0.5","1/5","1"],["tJ/square_26_P_h4_J0.5","3/10","1"],["tJ/square_26_P_h4_J0.5","1/2","1"],["tJ/square_26_P_h4_J0.5","1","1"],["tJ/square_26_P_h4_J0.5","2","1"],["tJ/square_26_P_h4_J0.5","5","174789/200000"],["tJ/square_26_P_h4_J0.5","10","648223/1000000"],["tJ/square_26_P_h4_J0.5","20","91647/200000"],["tJ/square_26_P_h4_J0.5","50","133841/500000"],["tJ/square_26_P_h4_J0.5","100","92207/500000"],["tJ/square_26_P_h4_J0.5","250","29901/250000"],["tJ/square_26_P_h4_J0.5","500","90667/1000000"],["tJ/square_26_P_h4_J0.5","1000","71887/1000000"]]''')
def basis(n): return [sum(s<<(2*i) for i,s in enumerate(a)) for a in it.product(range(3),repeat=n)]
def annih(b,m): return (b^(1<<m),(-1)**((b&((1<<m)-1)).bit_count())) if b>>m&1 else (0,0)
def B(n,i,j):
    D={}
    for b in basis(n):
        for u,v,c in [(2*i,2*j+1,1),(2*i+1,2*j,-1)]:
            z,s=annih(b,u); z,t=annih(z,v)
            if s*t: D[z,b]=D.get((z,b),0)+c*s*t
    return {k:v for k,v in D.items() if v}
def adj(X): return {(b,a):v for (a,b),v in X.items()}
def matmul(X,Y):
    D=defaultdict(int); Y1=defaultdict(list)
    for (a,b),v in Y.items():Y1[a].append((b,v))
    for (a,b),v in X.items():
        for c,w in Y1[b]:D[a,c]+=v*w
    return {k:v for k,v in D.items() if v}
def add(X,Y,sgn=1):
    D=defaultdict(int,X)
    for k,v in Y.items():D[k]+=sgn*v
    return {k:v for k,v in D.items() if v}
def hole(b,i):return ((b>>(2*i))&3)==0
def occ(b,i):return not hole(b,i)
def diag(n,p,v=1):return {(b,b):v for b in basis(n) if p(b)}
def PSD(X,bs):
    A=[[F(X.get((a,b),0)) for b in bs] for a in bs]
    for i in range(len(bs)):
        assert A[i][i]>=0
        if A[i][i]==0:
            assert all(A[j][i]==A[i][j]==0 for j in range(i+1,len(bs)))
            continue
        for j in range(i+1,len(bs)):
            for k in range(i+1,len(bs)): A[j][k]-=A[j][i]*A[i][k]/A[i][i]
def local():
    n=3;i,j,k=0,1,2;b=B(n,i,j);c=B(n,i,k)
    assert matmul(b,adj(b))==diag(n,lambda a:hole(a,i) and hole(a,j),2)
    p=matmul(adj(b),b);assert matmul(p,p)=={e:2*v for e,v in p.items()}
    x=matmul(adj(b),c);y=matmul(c,adj(b))
    p2=matmul(adj(c),c)
    a=diag(n,lambda a:hole(a,j))
    assert matmul(adj(x),x)=={e:2*v for e,v in matmul(a,p2).items()}
    assert matmul(x,adj(x))=={e:2*v for e,v in matmul(diag(n,lambda a:hole(a,k)),p).items()}
    assert matmul(adj(y),y)==diag(n,lambda a:hole(a,i) and hole(a,j) and occ(a,k))
    assert matmul(y,adj(y))==diag(n,lambda a:hole(a,i) and hole(a,k) and occ(a,j))
    assert matmul(adj(b),c)!=matmul(c,adj(b))
    b=B(4,0,1);c=B(4,2,3)
    assert matmul(adj(b),c)==matmul(c,adj(b))
    for d in range(1,5):
        N=d+1; bs=[x for x in basis(N) if all(occ(x,i) for i in range(N))]
        H={}
        for j in range(1,N): 
            v=B(N,0,j);H=add(H,matmul(adj(v),v))
        G=add({(b,b):d+1 for b in bs},H,-1)
        PSD(G,bs)
def graph(N):
    if N==26:
        E=[(a,(a+s)%26,o,(-1)**a) for a in range(N) for o,s in enumerate((1,5))]
    else:
        assert N==16
        E=[(4*y+x,4*y+x+1,0,(-1)**(x+y)) for y in range(4) for x in range(3)]+[(4*y+x,4*(y+1)+x,1,(-1)**(x+y)) for y in range(3) for x in range(4)]
    assert len({tuple(sorted((i,j))) for i,j,_,_ in E})==len(E)
    adj=[set() for _ in range(N)]
    for i,j,_,_ in E:adj[i].add(j);adj[j].add(i)
    w=[[((-1)**(o*s))*(p**q) for _,_,o,p in E] for q,s in it.product(range(2),repeat=2)]
    M=len(E)
    assert [[sum(a*b for a,b in zip(u,v)) for v in w] for u in w]==[[M*(i==j) for j in range(4)] for i in range(4)]
    return adj,M
def maskmax(N,h):
    adj,M=graph(N); H=defaultdict(Counter); O=defaultdict(Counter)
    for holes in it.combinations(range(N),h):
        X=set(holes);A2=F4=O4=0
        for i,ng in enumerate(adj):
            b=len(ng&X);d=len(ng)-b
            if i in X:A2+=b;F4+=2*b*d;O4+=2*b*d
            elif d:F4+=(1+2*b)*(d+1);O4+=2*b*(d+1)
        assert A2%2==0
        H[A2//2][F4]+=1; O[A2//2][O4]+=1
    return M, {a:max(h) for a,h in H.items()}, {a:dict(sorted(h.items())) for a,h in sorted(H.items())}, {a:max(h) for a,h in O.items()}, {a:dict(sorted(h.items())) for a,h in sorted(O.items())}
def extreme(vals,a_max,c_max):
    A=list(vals); best=None;witness=None
    def solve(mat,rhs):
        m=len(rhs);X=[[F(z) for z in r]+[F(s)] for r,s in zip(mat,rhs)]
        for k in range(m):
            p=next((i for i in range(k,m) if X[i][k]),None)
            if p is None:return None
            X[k],X[p]=X[p],X[k];z=X[k][k];X[k]=[x/z for x in X[k]]
            for i in range(m):
                if i!=k:z=X[i][k];X[i]=[x-z*y for x,y in zip(X[i],X[k])]
        return [r[-1] for r in X]
    for n in range(1,min(3,len(A))+1):
        for s in it.combinations(A,n):
            for constraints in it.combinations(range(2),n-1):
                mat=[[1]*n];rhs=[1]
                for i in constraints:mat.append([a if i==0 else int(a>=3) for a in s]);rhs.append([a_max,c_max][i])
                p=solve(mat,rhs)
                if p is None or min(p)<0:continue
                if sum(a*x for a,x in zip(s,p))>a_max or sum(x for a,x in zip(s,p) if a>=3)>c_max:continue
                val=sum(x*vals[a] for a,x in zip(s,p))
                if best is None or val>best:best=val;witness=list(zip(s,map(str,p)))
    assert best is not None
    return best,witness
def main():
    local()
    models={}
    for N,h in [(16,2),(26,2),(26,4)]:
        M,max4,hist,off4,ohist=maskmax(N,h)
        models[(N,h)]=(M,max4,hist,off4,ohist)
    out=[]
    for a in ANCHORS:
        if a['observable']!='NN_hole_pairs':continue
        src=a['instance'];N=int(src.split('_')[1]);h=int(src.split('_')[3][1:]);M,max4,hist,off4,ohist=models[N,h]
        A=F(a['upper']);C=next((F(b['upper']) for b in ANCHORS if b['instance']==src and b['observable']=='indicator_at_least_3_NN_pairs'),F(1))
        rows=[]
        for k in (1,2,4):
            vals={b:F(b)+k*(F(f,4)-b)/M for b,f in max4.items()}
            prior=max(vals.values())
            onlyA,wa=extreme(vals,A,F(1))
            new,w=extreme(vals,A,C)
            assert new<=onlyA<=prior
            dual=min((max(v-l*b for b,v in vals.items())+l*A,l) for l in {F(0)}|{(v-u)/(b-a) for a,u in vals.items() for b,v in vals.items() if b>a and v>=u})
            assert dual[0]==onlyA
            offvals={b:F(b)+k*(F(f,4)-b)/M for b,f in off4.items()}
            offnew,ow=extreme(offvals,A,C);offprior=max(offvals.values())
            rows.append(dict(offdiag_upper=str(offnew),offdiag_all_state=str(offprior),offdiag_gain=str(offprior-offnew),k=k,all_state=str(prior),hole_only=str(onlyA),joint=str(new),gain=str(prior-new),joint_extra=str(onlyA-new),extremizer=w,dual_A=str(dual[1])))
        out.append(dict(instance=src,M=M,A=str(A),C=str(C),source_sha=a['source_sha'],rows=rows))
    tr=[]
    for src,T,P in THERMAL:
        P=F(P);N=int(src.split('_')[1]);h=int(src.split('_')[3][1:]);M,max4,hist,off4,ohist=models[N,h]
        A=P if h==2 else 2+2*P;C=F(1) if h==2 else P
        rows=[]
        for k in (1,2,4):
            vals={b:F(b)+k*(F(f,4)-b)/M for b,f in max4.items()}
            prior=max(vals.values());new,w=extreme(vals,A,C)
            # Bound using connected event alone, or adjacency alone: no interpolation.
            assert new<=prior
            offvals={b:F(b)+k*(F(f,4)-b)/M for b,f in off4.items()}
            offnew,ow=extreme(offvals,A,C);offprior=max(offvals.values())
            rows.append(dict(offdiag_upper=str(offnew),offdiag_all_state=str(offprior),offdiag_gain=str(offprior-offnew),k=k,all_state=str(prior),upper=str(new),gain=str(prior-new),strict=new<prior,extremizer=w))
        tr.append(dict(instance=src,T=T,P=str(P),A=str(A),C=str(C),rows=rows))
    assert len(tr)==147 and sum(x['rows'][0]['strict'] for x in tr)==114
    print(json.dumps(dict(thermal=tr,models=[dict(N=N,h=h,M=M,max4=m,hist=hist,off4=o,offhist=oh) for (N,h),(M,m,hist,o,oh) in models.items()],rows=out),indent=2,sort_keys=True))
if __name__=='__main__':main()
