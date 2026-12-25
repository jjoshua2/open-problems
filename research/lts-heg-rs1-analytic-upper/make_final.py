from pathlib import Path
import ast
s=Path('guarded.py').read_text()
# Exact real parameter coefficient validation for every Gaussian expansion term.
s=s.replace('    pw = {}','''    require(tuple(map(float,c))==C_U,'fixed certified coefficients')
    ca=[F(str(x))for x in C_U]; aa=[1/(2*F(str(x))**2)for x in B_U]
    et=[(x,y,F(1,2))for x,y in zip(ca,aa)]+[(-x,y,F(-1,2))for x,y in zip(ca,aa)] if two else [(x,y,F(0))for x,y in zip(ca,aa)]
    pl,pu=F('3.14159265358979323846264338327950288'),F('3.14159265358979323846264338327950289')
    eps=F(1,10**12)
    count=0
    pw = {}''')
s=s.replace('            rows.append((mult * np.prod([T[t][0] for t in ms]) * pow15(pi / A), 1 / (4 * A), B / A, max(C - B * B / A, 0.0)))','''            row=(mult*np.prod([T[t][0]for t in ms])*pow15(pi/A),1/(4*A),B/A,max(C-B*B/A,0.))
            A0,B0,C0=(sum(et[t][1]*et[t][2]**p for t in ms)for p in range(3))
            coef=F(mult)
            for t in ms:coef*=et[t][0]
            v=F.from_float(float(row[0]))/coef
            require(v>0 and (1-eps)**2*(pu/A0)**3<=v*v<=(1+eps)**2*(pl/A0)**3,'Gaussian coefficient exact bracket')
            for x,y in zip(row[1:],(1/(4*A0),B0/A0,C0-B0*B0/A0)):require(abs(F.from_float(float(x))-y)<eps,'exact Gaussian exponent bracket')
            count+=1
            rows.append(row)''')
s=s.replace('    out = []\n    for j, comb','    print("Exact Gaussian source expansion",two,count,flush=True)\n    out = []\n    for j, comb')
s=s.replace('    for j, comb in ((1','    for j, comb in ((1')
# Guard key rounding operation with actual dyadic round error check; each pre-round key
# is already at most 2e-12 from exact sum/diff, plus binary arithmetic rounding.
s=s.replace('            for v, *key in zip((f * np.outer(X[0], Z[0])).ravel(), *(np.round(r.ravel(), 14) for r in keys)):','''            rk=tuple(np.round(r.ravel(),14)for r in keys)
            require(all(np.max(np.abs(q-r.ravel()))<1e-12 for q,r in zip(rk,keys)),'grouping displacement bracket')
            for v, *key in zip((f * np.outer(X[0], Z[0])).ravel(), *rk):''')
s=s.replace('abs(P(z)) + 1e-13','abs(P(z)) + 1e-12').replace('abs(P(z)) - 1e-13','abs(P(z)) - 1e-12')
s=s.replace('return half * 64 / 15 * M * rho ** (-2. * n) / (1 - rho ** -2)','return half*64/15*M*ipow(rho,-2*n)/(1-ipow(rho,-2))*UP')
# Directed real SVD coefficient exact check and rational tail/error controls. 
s=s.replace('    return True\n\n\nif __name__','''    assert F(321,16)**2<=F(611**2,512) and 35+F(611**2,4096)+F(529,16)<160
    # Entire positive erf recurrence tail at x=6, term_161 / positive partial sum.
    term=F(6);ss=term
    for j in range(1,161):term*=F(72,2*j+1);ss+=term
    assert term*F(72,323)/(1-F(72,325))/ss<F(1,10**30)
    assert F('0.35')**17/factorial(17)/(1-F('0.35')/18)<F(1,10**20)
    assert F('0.786')**22/factorial(22)/(1-F('0.786')/23)<F(1,10**20)
    assert pl>F('3.14159265358979323846264338327950288') and pu<F('3.14159265358979323846264338327950289')
    return True


if __name__''')
# Rewrite integral powers in the upper source via repeated squaring instead of system pow.
# Fraction powers also follow exact repeated multiplication. Fractional cube proposal is tested exactly.
pos=s.index('def require')
s=s[:pos]+'''def ipow(x,n):
    assert isinstance(n,int)
    if n<0:return 1/ipow(x,-n)
    y=1
    while n:
        if n&1:y=y*x
        n//=2
        if n:x=x*x
    return y

'''+s[pos:]
class P(ast.NodeTransformer):
 def visit_BinOp(self,node):
  node=self.generic_visit(node)
  if isinstance(node.op,ast.Pow):
   if isinstance(node.right,ast.BinOp)and isinstance(node.right.op,ast.Div):return node # cube proposal
   return ast.copy_location(ast.Call(func=ast.Name(id='ipow',ctx=ast.Load()),args=[node.left,node.right],keywords=[]),node)
  return node
# Preserve original readable comments by text-span substitution from bottom to top.
A=ast.parse(s);lines=s.splitlines(keepends=True);offs=[0]
for line in lines:offs.append(offs[-1]+len(line.encode()))
raw=s.encode();ed=[]
for node in ast.walk(A):
 if isinstance(node,ast.BinOp)and isinstance(node.op,ast.Pow)and not (isinstance(node.right,ast.BinOp)and isinstance(node.right.op,ast.Div)):
  if any(o[0]<=offs[node.lineno-1]+node.col_offset<o[1] for o in ed):continue
  # transformed subtree handles nested powers
  n=P().visit(ast.parse(ast.get_source_segment(s,node),mode='eval').body)
  ed.append((offs[node.lineno-1]+node.col_offset,offs[node.end_lineno-1]+node.end_col_offset,ast.unparse(n).encode()))
for a,b,v in sorted(ed,reverse=True):raw=raw[:a]+v+raw[b:]
r=raw.decode();Path('final_upper.py').write_text(r)
