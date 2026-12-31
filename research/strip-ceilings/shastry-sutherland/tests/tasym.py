import sys,time; TH=sys.argv[1]; sys.argv=['x','C6_80.pkl','gl1_p.pt','6','100','xx','.6794','1','1','1e-5',TH]; from qgloop import *
D=torch.load('D6_80.pt'); r4=lambda x: x.reshape([16]*(len(x.reshape(-1)).bit_length()//4)); L,U,(l0,l1),(u0,u1)=D; pd=p.detach()
def grads(make):
    gr=[]
    for s in 'lu':
        X=[L.clone().requires_grad_(s=='l'),U.clone().requires_grad_(s=='u')]; Ed=make(X,s); e=energy(Ed,pd[0],pd[1],g,sym=False,fast='field'); e.backward(); gr.append((X[0] if s=='l' else X[1]).grad)
    return gr,float(e.detach())
ref=None; env=Edge.environments(*D,p,g); say('env')
def show(name,make):
    global ref
    (a,b),e=grads(make); b=rev(b); ref=(a,b) if ref is None else ref; say(name,'energy %.6f asymmetry %.4f'%(e,float((a-b).norm()/a.norm())),'against the first %.4f'%float((a-ref[0]).norm()/a.norm()),'norm %.4f'%float(a.norm()))
show('density 1e-4',lambda X,s: Edge(X[0],X[1],[l0,l1],[u0,u1],1e-4,full=s))
show('density 1e-3',lambda X,s: Edge(X[0],X[1],[l0,l1],[u0,u1],1e-3,full=s))
for t in (1e-5,1e-6,1e-7):
    E=Edge.balanced(env,t); show(f'balanced {t} {[len(q) for y in E.q for q in y]}',lambda X,s: E.project(X[0],X[1],[l0,l1],[u0,u1],s))
