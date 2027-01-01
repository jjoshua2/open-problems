"""Direct, unnormalized integer circuit on a complete 3x3 Hilbert space."""
from verify import energy, graph, check, F

def direct(s,t,p,q):
    edges,_=graph(s)
    v=[1]*(1<<(s*s))
    def z(i,j):
        return 1-2*((i>>j)&1)
    def rotate(site,n,control=None):
        for i in range(len(v)):
            if z(i,site)>0:
                j=i^(1<<site)
                k=n if control is None else n*z(i,control)
                v[i],v[j]=10000*v[i]+k*v[j],10000*v[j]-k*v[i]
    for i,n in enumerate(t):
        rotate(i,n)
    for r in [0,1]:
        for a,b in edges:
            if (a//s+a%s)%2!=r:
                a,b=b,a
            rotate(b,[p,q][r],a)
    D=sum(x*x for x in v)
    Z=-sum(x*x*sum(z(i,a)*z(i,b) for a,b in edges) for i,x in enumerate(v))
    X=-sum(x*sum(v[i^(1<<j)] for j in range(s*s)) for i,x in enumerate(v))
    return F(Z,D),F(X,D)

if __name__=='__main__':
    s,h=3,F(29,10)
    _,nbr=graph(s)
    t=[(-1)**(i//2)*(137+421*i) for i in range(9)]
    cases=[([0]*9,0,0),([5000]*9,0,0),(t,0,209),(t,438,0),(t,438,-209),(t,438,209)]
    for angles,p,q in cases:
        z,x=direct(s,angles,p,q)
        check(energy(s,h,nbr,angles,p,q)==(z+h*x,x))
    print('PASS 6 full integer 3x3 state controls, total and field slope')
