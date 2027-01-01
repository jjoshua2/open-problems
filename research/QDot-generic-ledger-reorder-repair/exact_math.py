"""Unrelated rational mathematical controls. No file/witness/endpoint access."""
from fractions import Fraction as F
from itertools import permutations
import hashlib,json,re
class Invalid(ValueError):pass
def req(x,msg):
 if not x:raise Invalid(msg)
def vec(x):return tuple(F(y)for y in x)
def mat(x):return tuple(vec(y)for y in x)
def tr(a):return tuple(zip(*a))
def mm(a,b):return tuple(tuple(sum(x*y for x,y in zip(r,c))for c in tr(b))for r in a)
def add(a,b):return tuple(tuple(x+y for x,y in zip(r,s))for r,s in zip(a,b))
def sc(a,k):return tuple(tuple(F(k)*x for x in r)for r in a)
def sub(a,b):return add(a,sc(b,-1))
def eye(n):return tuple(tuple(F(i==j)for j in range(n))for i in range(n))
def diag(*v):return tuple(tuple(F(v[i])if i==j else F(0)for j in range(len(v)))for i in range(len(v)))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def mv(a,b):return tuple(dot(r,b)for r in a)
def ray(a,w):return dot(w,mv(a,w))/dot(w,w)
def det2(a):return a[0][0]*a[1][1]-a[0][1]*a[1][0]
def psd2(a):return len(a)==2 and all(len(x)==2 for x in a) and a==tr(a) and a[0][0]>=0 and a[1][1]>=0 and det2(a)>=0
def pd2(a):return psd2(a) and a[0][0]>0 and det2(a)>0
def rref(rows,n):
 a=[list(vec(r))for r in rows];p=[];j=0
 for i in range(n):
  q=next((q for q in range(j,len(a))if a[q][i]),None)
  if q is None:continue
  a[j],a[q]=a[q],a[j];div=a[j][i];a[j]=[v/div for v in a[j]]
  for k in range(len(a)):
   if k!=j and a[k][i]:
    z=a[k][i];a[k]=[x-z*y for x,y in zip(a[k],a[j])]
  p.append(i);j+=1
 return a,p
def null(rows,n):
 a,p=rref(rows,n);out=[]
 for i in range(n):
  if i in p:continue
  v=[F(0)]*n;v[i]=F(1)
  for j,k in enumerate(p):v[k]=-a[j][i]
  out.append(tuple(v))
 return tuple(out),tuple(p)
def H(x):return diag(x,1-x)
def spectrum(x):return tuple(sorted((F(x),1-F(x))))
def chord(x):return (1-x)*spectrum(0)[0]+x*spectrum(1)[0]
def validate_bound(x,value,role):
 b=spectrum(x)[0]
 req(role in ('lower','upper'),'bound-role')
 req(value<=b if role=='lower' else value>=b,'spectral-bound-direction')
 return b
def trial_line(u):
 req(len(u)==2 and dot(u,u)==1,'trial-normalization')
 return ray(H(0),u),ray(H(1),u)-ray(H(0),u)
def validate_trial(u,line):
 req(line==trial_line(u),'affine-rayleigh-mismatch')
 return [(x,ray(H(x),u),validate_bound(x,line[0]+line[1]*x,'upper'))for x in (F(0),F(1,2),F(1))]
def validate_concavity(kind):
 req(kind in ('bottom','higher'),'eigenvalue-kind')
 i=0 if kind=='bottom' else 1
 vals=tuple(spectrum(x)[i] for x in (0,F(1,2),1))
 req(vals[1]>=(vals[0]+vals[2])/2,'eigenvalue-not-concave')
 return vals
def mixed(p,e_other,e_comp,U,pure=False):
 req(0<p<1,'nonzero-mixture')
 req(not pure,'unprojected-not-pure')
 req(p*e_other+(1-p)*e_comp==U,'mixed-weighted-expectation')
 req(e_comp>U,'competitor-not-separated')
 req(e_other<U,'other-sector-upper')
 return U
D=diag(-3,2,5)
def codim(removed,cols,lower,kind='oscillator'):
 req(kind=='oscillator','fixed-comparison-not-interacting')
 req(len(removed)==1 and len(cols)==2,'codimension-one')
 w=removed[0];C=tr(cols)
 req(dot(w,w)>0 and all(dot(w,c)==0 for c in cols) and dot(cols[0],cols[1])==0 and all(dot(c,c)>0 for c in cols),'orthogonal-complement')
 gram=mm(tr(C),C);M=mm(mm(tr(C),D),C)
 shifted=sub(M,sc(gram,lower));req(psd2(shifted),'codim-shift-not-PSD')
 return {'compressed':M,'gram':gram,'shifted':shifted,'eigenvalues':tuple(sorted(D[i][i]for i in range(3)))}
def radial(m,ns,removed,lower_choice):
 req(m in (2,3),'radial-m-index');req(tuple(ns)==(0,1,2),'radial-n-sequence');req(removed==[0],'radial-remove-n0');req(lower_choice==1,'radial-first-exterior-n1')
 # unrelated tangent C=24 => c=1/16, sqrt=1/4, offset=9.
 c=F(1,4)-F(24,128);root=F(1,4);req(root**2==c,'radial-sqrt')
 vals=tuple(1+2*(m+1+2*n)*root+F(3*24,8) for n in ns)
 K=m-1
 req(vals==tuple(1+2*(2*n+K+2)*root+9 for n in ns) and vals[1]==1+2*(m+3)*root+9,'radial-oscillator-formula')
 return vals
def K1(which='u',K=1,reflect=True,com=0,signs=(-1,1)):
 req(K==1,'K0-or-wrong-K');X=diag(-1,-1,1,1);eig,p=null(add(X,eye(4)),4)
 u=(vec((1,0,0,0)),vec((0,1,0,0)));v=vec((0,0,1,0))
 req(eig==u and len(p)==2,'K1-exchange-dimension')
 test=u[0] if which=='u' else v
 req(mv(X,test)==sc((test,),-1)[0],'K1-exchange-symmetric')
 # rotation generator in x,y and v planes; complex eigenvectors represented by rational (real,imag).
 J=mat(((0,-1,0,0),(1,0,0,0),(0,0,0,-1),(0,0,1,0)))
 # J(a+i b)=i*s*(a+i b): J a=-s*b, J b=s*a
 rays={s:(u[0],vec((0,-s,0,0)))for s in (-1,1)}
 rotation_spaces={}
 for s,(a,b)in rays.items():
  req(mv(J,a)==sc((b,),-s)[0] and mv(J,b)==sc((a,),s)[0],'K1-rotation-eigen')
  J2=mat(((0,-1),(1,0)));I2=eye(2)
  eqs=tuple(tuple(J2[i])+tuple(sc(I2,s)[i]) for i in range(2))+tuple(tuple(sc(I2,-s)[i])+tuple(J2[i])for i in range(2))
  basis,piv=null(eqs,4);req(len(piv)==2 and len(basis)==2,'K1-complex-line-dimension')
  z=a[:2]+b[:2];iz=tuple(-x for x in b[:2])+a[:2]
  req(all(dot(r,z)==dot(r,iz)==0 for r in eqs) and len(rref((z,iz),4)[1])==2,'K1-complex-line-span')
  rotation_spaces[s]={'real_rank':len(piv),'real_basis':basis,'complex_dimension':1}
 reflection=diag(1,-1,1,-1)
 req(reflect and com==0 and tuple(signs)==(-1,1),'K1-sign-reflection-COM')
 for s,(a,b)in rays.items():req((mv(reflection,a),mv(reflection,b))==rays[-s],'K1-reflection-exchange')
 return {'exchange':X,'minus_basis':eig,'rotation':J,'complex_sign_rays':rays,'rotation_eigenspaces':rotation_spaces,'COM':com,'K':K}
# Degree2 polynomials in (u_x,u_y,v_x,v_y), exact sparse monomials.
E=(0,0,0,0)
def pa(a,b):
 c=dict(a)
 for k,v in b.items():c[k]=c.get(k,F(0))+v
 return {k:v for k,v in c.items()if v}
def ps(a,b):return {k:F(b)*v for k,v in a.items()if b*v}
def pm(a,b):
 c={}
 for k,v in a.items():
  for l,w in b.items():
   q=tuple(x+y for x,y in zip(k,l));c[q]=c.get(q,F(0))+v*w
 return {k:v for k,v in c.items()if v}
def diff(a,j):
 c={}
 for k,v in a.items():
  if k[j]:
   q=list(k);q[j]-=1;c[tuple(q)]=v*k[j]
 return c
def subst(a,v):
 out={}
 for k,c in a.items():
  z={E:c}
  for j,n in enumerate(k):
   for _ in range(n):z=pm(z,v[j])
  out=pa(out,z)
 return out
V=tuple({tuple(int(j==i)for j in range(4)):F(1)}for i in range(4))
ux,uy,vx,vy=V
Q=(pa(pm(ux,ux),pm(uy,uy)),pa(pm(ux,vx),pm(uy,vy)),pa(pm(vx,vx),pm(vy,vy)),pa(pm(ux,vy),ps(pm(uy,vx),-1)))
def poly_coords(a):
 # coefficients of u_x^2,u_x v_x,v_x^2,u_x v_y unique
 k=( (2,0,0,0),(1,0,1,0),(0,0,2,0),(1,0,0,1) )
 c=tuple(a.get(x,F(0))for x in k);b={}
 for x,p in zip(c,Q):b=pa(b,ps(p,x))
 req(a==b,'K2-invariant-span');return c
def parity(p):return (-1)**sum(p[i]>p[j]for i in range(3)for j in range(i+1,3))
def action(p):
 r=({}, {},ux,uy,vx,vy)
 def pos(i,j):return r[2*i+j]
 vv=tuple(pa(pos(p[i],j),ps(pos(p[0],j),-1))for i in (1,2)for j in (0,1))
 return tr(tuple(poly_coords(subst(q,vv))for q in Q))
def spinP(p):
 # down spin at index j -> p^{-1}(j) under relabelled words; invariance same, transpositions exact.
 return tuple(tuple(F(p[i]==j)for j in range(3))for i in range(3))
def K2(choice=3,spin=F(15,4),reflection=-1,par=1,L=0):
 acts={p:action(p)for p in permutations(range(3))}
 stack=[row for p,R in acts.items()for row in sub(R,sc(eye(4),parity(p)))]
 signspace,piv=null(stack,4);req(len(piv)==3 and signspace==(vec((0,0,0,1)),),'K2-unique-sign-space')
 w=eye(4)[choice];req(all(mv(R,w)==sc((w,),parity(p))[0]for p,R in acts.items()),'K2-not-alternating')
 area=Q[3]
 # full rotation generator pairwise; rotational invariance for all Q and especially area.
 def rotation(p):return pa(pa(pm(ps(uy,-1),diff(p,0)),pm(ux,diff(p,1))),pa(pm(ps(vy,-1),diff(p,2)),pm(vx,diff(p,3))))
 req(all(not rotation(q)for q in Q) and L==0,'K2-L0')
 monomials=tuple(sorted(pm(V[i],V[j]).popitem()[0]for i in range(4)for j in range(i,4)))
 def coords(p):return tuple(p.get(k,F(0))for k in monomials)
 Jr=tr(tuple(coords(rotation({k:F(1)}))for k in monomials))
 rotbasis,rotpiv=null(Jr,10)
 req(len(rotpiv)==6 and len(rotbasis)==4 and len(rref(tuple(coords(q)for q in Q),10)[1])==4,'K2-complete-rotation-invariant-space')
 lap={}
 for j in range(4):lap=pa(lap,diff(diff(area,j),j))
 # true mass metric in nonorthogonal u,v adds mixed derivatives. Both vanish as well.
 mixedlap=pa(diff(diff(area,0),2),diff(diff(area,1),3))
 req(not lap and not mixedlap,'K2-harmonic')
 req(subst(area,tuple(ps(x,-1)for x in V))==ps(area,par) and par==1,'K2-inversion-even')
 req(subst(area,(ux,ps(uy,-1),vx,ps(vy,-1)))==ps(area,reflection) and reflection==-1,'K2-reflection-odd')
 spin_stack=[row for p in acts for row in sub(spinP(p),eye(3))]
 sym,spiv=null(spin_stack,3);req(len(spiv)==2 and sym==(vec((1,1,1)),),'spin-symmetric-unique')
 trans=[(1,0,2),(2,1,0),(0,2,1)]
 SS=sc(eye(3),F(3,4))
 for p in trans:SS=add(SS,spinP(p))
 symv=sym[0];std,stp=null((symv,),3)
 req(len(std)==2 and mv(SS,symv)==sc((symv,),F(15,4))[0] and all(mv(SS,v)==sc((v,),F(3,4))[0] for v in std),'total-spin-spectrum')
 req(spin==F(15,4),'K2-not-doublet')
 req(all(mv(spinP(p),symv)==symv and mv(R,w)==sc((w,),parity(p))[0]for p,R in acts.items()),'full-fermionic-pairing')
 return {'actions':{' '.join(map(str,p)):R for p,R in acts.items()},'rank':len(piv),'rotation_rank':len(rotpiv),'rotation_invariant_dimension':len(rotbasis),'sign_basis':signspace,'area':[[*k,str(v)]for k,v in area.items()],'laplacian':lap,'mixed_laplacian':mixedlap,'parity':par,'reflection':reflection,'L':L,'spin_S2':SS,'spin_sym':sym,'spin_standard':std,'spin_eigenvalues':[F(15,4),F(3,4)]}
N=mat(((2,1),(1,2)));H0=mat(((10,1),(1,9)));M=mat(((1,F(-1,4)),(F(-1,4),F(1,2))));B=mat(((1,1),(1,1)))
def perspective(x,a=1,b=1,power=2):
 d=a+b*x;req(d>0,'nonpositive-pole');return x**power/d
def matrix_A(x,power=2,sign=-1,B0=B,a=1,b=1):
 return add(sub(add(H0,sc(M,x)),sc(N,1+x/3)),sc(B0,sign*perspective(x,a,b,power)))
def interpolation(power=2,sign=-1,B0=B,perturb=F(0),a=1,b=1):
 req(psd2(B0),'non-PSD-exterior')
 lo,mid,hi=(matrix_A(x,power,sign,B0,a,b)for x in (F(1),F(3,2),F(2)))
 changed=add(mid,mat(((0,perturb),(perturb,0))))
 chord=sc(add(lo,hi),F(1,2));diff=sub(changed,chord)
 req(pd2(lo) and pd2(hi) and pd2(chord),'endpoint-or-chord-not-PD')
 req(psd2(diff),'Loewner-difference-not-PSD')
 f=(perspective(F(1),a,b,power)+perspective(F(2),a,b,power))/2-perspective(F(3,2),a,b,power)
 req(diff==sc(B0,f) and sign==-1 and power==2,'coupled-interpolation-mismatch')
 req(pd2(changed),'interior-not-PD')
 return {'N':N,'H0':H0,'M':M,'B':B0,'Aleft':lo,'Aright':hi,'Amid':changed,'chord':chord,'difference':diff,'f_chord_minus_mid':f,'determinants':[det2(x)for x in (lo,hi,changed,chord,diff)]}
def convex_identity(x,y,t,a,b,power=2):
 req(0<=t<=1,'convex-weight')
 z=(1-t)*x+t*y
 lhs=(1-t)*perspective(x,a,b,power)+t*perspective(y,a,b,power)-perspective(z,a,b,power)
 rhs=t*(1-t)*a*a*(x-y)**2/((a+b*x)*(a+b*y)*(a+b*z))
 req(lhs==rhs and rhs>=0,'quadratic-over-affine-identity');return lhs
def exterior(omit=False,unweighted=False,G=diag(2,3),F0=mat(((2,1),(1,3))),P0=diag(1,0),perturb=0):
 full=mm(mm(G,sub(mm(F0,F0),mm(mm(F0,P0),F0))),G)
 q=mm(mm(G,mm(mm(F0,sub(eye(2),P0)),F0)),G)
 got=mm(mm(G,sub(mm(F0,P0),mm(F0,P0))),G)if omit else (mm(mm(F0,sub(eye(2),P0)),F0) if unweighted else add(full,mat(((0,perturb),(perturb,0)))))
 req(full==q and got==q and psd2(got) and got[0][1]!=0,'full-projection-exterior');return got
def strict_json(raw):
 def pairs(xs):
  o={}
  for k,v in xs:
   req(k not in o,'duplicate-field');o[k]=v
  return o
 return json.loads(raw,object_pairs_hook=pairs,parse_constant=lambda _:(_ for _ in ()).throw(Invalid('nonfinite')))
def canonical(obj):return json.dumps(obj,sort_keys=True,separators=(',',':'),ensure_ascii=True).encode()
def digest(obj):return hashlib.sha256(canonical(obj)).hexdigest()
FIELDS={'source_role','source_digest','scale','A','C','pole'}
def frozen_record(observed,expected,expected_sha):
 req(type(expected)is dict and digest(expected)==expected_sha,'expected-pin')
 for x in (observed,expected):
  req(type(x)is dict and set(x)==FIELDS and all(type(v)is str for v in x.values()),'metadata-fields')
  req(re.fullmatch(r'[a-z][a-z0-9_-]*',x['source_role']) and re.fullmatch(r'(?:[0-9a-f]{40}|[0-9a-f]{64})',x['source_digest']),'metadata-source')
  req(re.fullmatch(r'[1-9][0-9]*',x['scale']),'metadata-scale')
  req(all(re.fullmatch(r'0|-?[1-9][0-9]*',x[k]) for k in ('A','C')),'metadata-tick-grammar')
  req(re.fullmatch(r'-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?',x['pole']),'metadata-pole-grammar')
 req(observed==expected,'metadata-mismatch');return digest(observed)
def future_inherited_metadata(actual_read_values,reviewed_expected,externally_pinned_expected_sha):
 # Future actual source reader must construct records independently and pass external pin, BEFORE bridge.
 # In this engineering task only fabricated arguments may call this same function.
 return frozen_record(actual_read_values,reviewed_expected,externally_pinned_expected_sha)

def convex_symbolic():
 """Exact universal identity by clearing denominators and checking coefficients.
 Variables a,b,x,y,t are formal independent indeterminates."""
 zero=(0,)*5
 one={zero:F(1)}
 a,b,x,y,t=tuple({tuple(int(i==j)for i in range(5)):F(1)}for j in range(5))
 omt=pa(one,ps(t,-1));z=pa(pm(omt,x),pm(t,y))
 dx=pa(a,pm(b,x));dy=pa(a,pm(b,y));dz=pa(a,pm(b,z))
 # numerator after multiplying by dx*dy*dz
 lhs=pa(pa(pm(pm(pm(omt,pm(x,x)),dy),dz),pm(pm(pm(t,pm(y,y)),dx),dz)),ps(pm(pm(pm(z,z),dx),dy),-1))
 xy=pa(x,ps(y,-1));rhs=pm(pm(pm(t,omt),pm(a,a)),pm(xy,xy))
 req(not pa(lhs,ps(rhs,-1)),'symbolic-quadratic-over-affine-identity')
 # If all three affine denominators are positive and 0<=t<=1,
 # the factored RHS is nonnegative. At a=0 it vanishes identically.
 return {'formal_variables':['a','b','x','y','t'],'numerator_terms':len(lhs),'rhs_terms':len(rhs),'difference_terms':0,'factor':'t(1-t)a^2(x-y)^2','denominator':'(a+b*x)(a+b*y)(a+b*((1-t)*x+t*y))','a_zero_affine':True}
