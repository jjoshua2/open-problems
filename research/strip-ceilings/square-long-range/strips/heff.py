"""the strip's own Hamiltonian: derivative of the energy with respect to its string values, projected on staggered rotations, as strings of u1.py"""
from imps import *; import u1
def project(ops,H,out,c):
    """ops {(x,y): letters 'Z','X','J'} times c: adds the part that commutes with staggered rotations to out {(y0,((d,op),...)): coefficient}"""
    s=sorted(ops.items(),key=lambda q:q[0][0]*H+q[0][1]); pos=[x*H+y for (x,y),_ in s]; let=[o for _,o in s]; fl=[i for i,o in enumerate(let) if o!='Z']
    if len(fl)%2: return
    c=c*2.**(len(let)-len(fl))
    if not s: return
    base=pos[0]//H*H; d=[pos[0]-base]+[pos[i]-pos[i-1] for i in range(1,len(pos))]; sub=[1 if (x+y)%2==0 else -1 for (x,y),_ in s]
    if not fl: k=(d[0],tuple(zip([0]+d[1:],['z']*len(let)))); out[k]=out.get(k,0.)+c; return
    for sg in itertools.product((1,-1),repeat=len(fl)):
        if sum(sub[i]*g for i,g in zip(fl,sg)): continue
        v=c; o=['z']*len(let)
        for i,g in zip(fl,sg):
            if let[i]=='J' and g<0: v=-v
            o[i]='+' if g>0 else '-'
        if o[fl[0]]=='-': o=['z' if q=='z' else ('+' if q=='-' else '-') for q in o]
        k=(d[0],tuple(zip([0]+d[1:],o))); out[k]=out.get(k,0.)+v/2
def expand(ops,ang,H,out,c,small=2e-3,order=4):
    """product of rotations exp(alpha J) and explicit operators, expanded in the angles"""
    pre=c; t=[]; base=[({},1.)]
    for s,o in ops.items():
        if o in 'XZ': base=[({**b,s:o},w) for b,w in base]
        else: a=ang.get(s,0.); base=[({**b,s:'J'},w*math.cos(a)) for b,w in base]+([(b,-w*math.sin(a)) for b,w in base] if a else [])
    for s,a in ang.items():
        if s in ops: continue
        pre*=math.cos(a); t.append((s,math.tan(a)))
    t=[q for q in t if abs(q[1])>small]; t.sort(key=lambda q:-abs(q[1])); big=t[:8]
    for b,w in base:
        n=sum(o!='Z' for o in b.values())%2
        for k in range(n,order+1,2):
            for sub in itertools.combinations(t if k<=2 else big,k):
                v=pre*w
                for _,x in sub: v*=x
                if abs(v)>1e-7: project({**b,**{s:'J' for s,_ in sub}},H,out,v)
def heff(J,cps,phis,keep=1e-3,maxops=60,maxdist=None):
    H=J.H; out={}; E=0.; F={}; leaves=[]; recs=[]
    loc={b:torch.tensor(J.loc[b],requires_grad=True) for b in J.bonds}
    for e in ('t','b'):
        cp,phi=cps[e],phis[e]; cp=Coupling(cp.R,cp.r,cp.v.detach()); req,plan=seam_plan(cp.r,phi.detach()); extra=[]
        for (i,j) in J.bonds:
            k=[(x,H-1-y if e=='t' else y) for x,y in (i,j)]
            if min(k[0][1],k[1][1])==0 or min(k[0][1],k[1][1])>=cp.r: continue
            extra.append(((i,j),((),tuple(zip(k,(1,-1))))))
        full=req+[q for _,q in extra]; M,fac=matrices(full,cp,H,e,J.D.R.dtype); v=J.D.expect(M).double().requires_grad_(True); leaves.append(v); recs.append((e,cp,full)); u=v*fac
        for q,x in zip([b for b,_ in extra],u[len(req):]): F[q]=F.get(q,1.)*x.real
        for name,l in plan.items(): E=E+sum((w*c*(cc*u[a]*u[b]).real) for w,c,cc,a,b in l)
    for (i,j) in J.bonds:
        if 0 in (i[1],j[1]) or H-1 in (i[1],j[1]): continue
        x,y,z=loc[i,j]; E=E+(-(x+z)*F.get((i,j),1.)+y)/4
    g=torch.autograd.grad(E,leaves+list(loc.values()),allow_unused=True)
    for (e,cp,full),gv in zip(recs,g):
        phys=lambda s: (s[0],H-1-s[1] if e=='t' else s[1])
        for (ops,fl),c in zip(full,gv.tolist()):
            if abs(c)<1e-9: continue
            ang={}
            for x in range(-cp.R,cp.R+2):
                for a in range(cp.r):
                    t=angles(cp,fl,(x,a))
                    if not isinstance(t,float) and abs(float(t))>0: ang[phys((x,a))]=float(t)
            o={phys(s):('J' if p=='Y' else p) for s,p in ops}; expand(o,{s:a for s,a in ang.items() if not (s in o and o[s] in 'XZ')},H,out,c)
    for b,gl in zip(loc,g[2:]):
        if gl is None: continue
        i,j=b
        for c,l,s in zip(gl.tolist(),'XJZ',(1,-1,1)):
            if abs(c)>1e-12: project({i:l,j:l},H,out,c*s)
    items=sorted(out.items(),key=lambda q:-abs(q[1])); dist=lambda k: sum(d for d,_ in k[1])
    sel=[(k,c) for k,c in items if abs(c)>keep and (maxdist is None or dist(k)<=maxdist)][:maxops]
    return [[k[0],[tuple(q) for q in k[1]],float(c)] for k,c in sel],items,float(E.detach())/H
