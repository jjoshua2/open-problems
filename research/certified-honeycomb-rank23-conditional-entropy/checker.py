from fractions import Fraction as F
from collections import Counter
from itertools import permutations, product, combinations
import json
# Use exact directed helper (pinned in manifest)
from entropy_cover import conditional_reference, class_cut, LOG2
def graph(L):
    S=list(product(range(L),range(L),range(2)))
    def v(x,y,s):return(x%L,y%L,s)
    def edge(x,y):return tuple(sorted((x,y)))
    NN={edge((x,y,0),v(x+dx,y+dy,1))for x,y in product(range(L),repeat=2) for dx,dy in [(0,0),(-1,0),(0,-1)]}
    NNN={edge((x,y,s),v(x+dx,y+dy,s))for x,y,s in S for dx,dy in [(1,0),(0,1),(1,-1)]}
    assert len(NN)==3*L*L and len(NNN)==6*L*L and not NN&NNN
    return S,NN,NNN,v,edge
def geometry(L):
    S,NN,NNN,v,edge=graph(L);D=((0,0),(-1,0),(0,-1));N=len(S)
    # Global order all A first, then B, lexicographic cells.
    order={s:i for i,s in enumerate(sorted(S,key=lambda s:(s[2],s[0],s[1])))}
    c2=[];c3=[]
    for x,y,s in S:
        r=(x,y,s)
        if s==0 and x>0 and y>0:
            q=[v(x-1,y,0),v(x,y-1,0)]
            assert all(order[a]<order[r]for a in q)
            assert all(edge(r,a)in NNN for a in q)and edge(*q)in NNN
            c2.append((r,q))
        if s==1:
            q=[v(x,y,0),v(x+1,y,0),v(x,y+1,0)]
            assert all(order[a]<order[r]for a in q)
            assert all(edge(r,a)in NN for a in q)and all(edge(a,b)in NNN for a,b in combinations(q,2))
            c3.append((r,q))
    assert len(c2)==(L-1)**2 and len(c3)==L**2
    # Symmetry maps affine integer; validate all literal bond maps on these actual tori.
    cnt=[Counter()for _ in range(4)]
    for p in permutations(D):
        m00,m10=p[0][0]-p[1][0],p[0][1]-p[1][1]
        m01,m11=p[0][0]-p[2][0],p[0][1]-p[2][1]
        assert abs(m00*m11-m01*m10)==1
        for flip in [0,1]:
            def rot(z):
                x,y,s=z
                if flip:x,y,s=-x,-y,1-s
                return v(m00*x+m01*y+s*p[0][0],m10*x+m11*y+s*p[0][1],s)
            assert len(set(map(rot,S)))==N
            assert {edge(rot(a),rot(b))for a,b in NN}==NN
            assert {edge(rot(a),rot(b))for a,b in NNN}==NNN
            for dx,dy in product(range(L),repeat=2):
                def img(z):
                    x,y,s=rot(z);return v(x+dx,y+dy,s)
                for j,C in enumerate([c2,c3]):
                    for r,q in C:
                        for a in q:cnt[2*j][edge(img(r),img(a))]+=1
                        for a,b in combinations(q,2):cnt[2*j+1][edge(img(a),img(b))]+=1
    f=F((L-1)**2,L**2);m=12*L*L
    assert set(cnt[0])==set(cnt[1])==set(cnt[3])==NNN and set(cnt[2])==NN
    for x,e,expected in zip(cnt,[NNN,NNN,NN,NNN],[f/3,f/6,F(1),F(1,2)]):
        assert set(x.values())=={m*expected}
    return dict(L=L,N=N,good2=len(c2),good3=len(c3),f=str(f),counts=[str(F(next(iter(x.values())),m))for x in cnt])
def evaluate(J,alpha,U,b3,b2,k2,old):
    J,alpha,U,b3,b2,k2,old=map(F,(J,alpha,U,b3,b2,k2,old))
    k3=b3*J-(b2+k2)/3
    x=conditional_reference(F(1,2),2,b2,k2)
    y=conditional_reference(F(1,2),3,b3,k3)
    a=(x['const']+y['const'])/2;c=b3
    assert k3+(b2+k2)/3==c*J and k3>=0
    T=class_cut(U,alpha,(a,c))
    assert T>old and U+(T+F(1,10**6))*(a+c*alpha)>=alpha
    # rank 3 only control: omitted first sublattice uses local log2
    def rank3(b):
        z=conditional_reference(F(1,2),3,b,b*J)
        a0=(z['const']+LOG2)/2
        return (a0,b)
    # fixed frozen numerical proposals; not optimality claims.
    b0=F('2.04')if J==F(1,4)else F('1.63')
    control=rank3(b0);Tc=class_cut(U,alpha,control)
    # Same b3 and c, common lambda b2=b3 with k2=0 would demand negative k3 for .25/.30.
    # Negative reserve misuse: coefficients don't match if k3 unchanged from rank3-only.
    assert b3*J+(b2+k2)/3!=c*J and b3*J-b3/3<0
    # finite f proof uses thinning of rank3 by f, independent of state, so exact
    # entropy line is f*a+(1-f)log2, f*c. No finite U assumed.
    margin=alpha-U-T*(a+c*alpha)
    penalty=LOG2-a-c*alpha;assert penalty>0
    # For all large L, 1-f <=2/L; keep half strict margin for U_N-U.
    Lmin=1+int(4*T*penalty/margin)
    assert 2*T*penalty/Lmin<margin/2
    return dict(J=str(J),alpha=str(alpha),U=str(U),b3=str(b3),b2=str(b2),k2=str(k2),k3=str(k3),
        a=str(a),c=str(c),cap=str(a+c*alpha),cap_decimal=float(a+c*alpha),T=str(T),T_decimal=float(T),old=str(old),rank3_cap=float(control[0]+control[1]*alpha),rank3_T=str(Tc),margin=str(margin),seam_sufficient_L=Lmin)
if __name__=='__main__':
    rows=[evaluate('.25','-.422','-.426719952','2.32','.4','.02','.009840798'),
          evaluate('.3','-.4145','-.417390351','1.96','.64','.06','.005763951')]
    assert F(rows[0]['rank3_T'])>F(rows[0]['old']) and F(rows[1]['rank3_T'])<F(rows[1]['old'])
    print(json.dumps(dict(geometry=[geometry(L)for L in [4,5,7]],rows=rows),sort_keys=True,indent=2))
