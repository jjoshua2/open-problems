"""Are the two estimators right? Compare with the separate NumPy evaluator, near nodes too.
python check.py BANK [BANK ...]   e.g. sym74_1000
"""
from stats import *
def test(name):
    n=int(''.join(ch for ch in name.split('_')[0] if ch.isdigit()));c=Cell(n);f=make(n,10)
    z=np.load(bank/(name+'.npz'));x=z['x'].reshape(-1,c.h);v=z['v'].reshape(-1,6)
    pick=[]
    # From typical configurations to very close to a node. Beyond that, rounding in the
    # differences below hides the trace, while such configurations carry almost no weight.
    for m in (1,2,4,8,16,64,256,1024):
        i=int(np.argmin(abs(np.log(v[:,3]/(m*REF[n])))))
        if abs(np.log(v[i,3]/(m*REF[n])))<.3 and i not in pick:pick.append(i)
    pars=dict(base=c.g.p,coeff=c.c);ref=lambda y:f(pars,10*y)
    rows=[]
    for i in pick:
        X=x[i];q,lap=v[i,3],v[i,4]
        s0,l0=ref(X)
        # psi itself is smooth through a node, so difference psi/psi0 and not its log.
        def psi(y):
            s,l=ref(y);return s*s0*np.exp(l-l0)
        h=2e-3/np.sqrt(max(1,q/200));g=np.empty(c.h);d2=np.empty(c.h)
        for j in range(c.h):
            e=np.zeros(c.h);e[j]=h
            a,b,A,B=psi(X+e),psi(X-e),psi(X+2*e),psi(X-2*e)
            g[j]=(8*(a-b)-(A-B))/(12*h);d2[j]=(16*(a+b)-(A+B)-30)/(12*h*h)
        qr=g@g;lr=d2.sum()          # Laplacian(psi)/psi = lap(log psi)+q
        rows.append(dict(q=float(q),q_ref=float(qr),trace=float(lap+q),trace_ref=float(lr),log_err=float(l0-v[i,0]),sign_ok=bool(s0==v[i,5])))
        print(name,{k:(round(t,6) if isinstance(t,float) else t) for k,t in rows[-1].items()},flush=True)
    save('check_'+name,rows)
if __name__=='__main__':
    for a in sys.argv[1:]:test(a)
