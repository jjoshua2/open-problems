# Exact local spin-two N=7 supplement; independently replayed in hosted JS.
# This is not a standalone proof of a Haldane-gap endpoint.
def local_c2_check():
    P=[5**i for i in range(7)]
    words=[m for m in range(5**7) if sum(m//p%5 for p in P)==14]
    if len(words)!=8135: raise ArithmeticError("sector")
    index={m:i for i,m in enumerate(words)}
    diag=[]; links=[]
    for m in words:
        a=[m//p%5 for p in P]; z=0; row=[]
        for d,k in ((1,10),(2,-12)):
            for i in range(7-d):
                j=i+d
                z+=k*(a[i]-2)*(a[j]-2)
                for x,y in ((i,j),(j,i)):
                    if a[x]>0 and a[y]<4:
                        row.append((index[m-P[x]+P[y]],abs(k)*a[x]*(4-a[y])//2))
        if z>=193: raise ArithmeticError("positive shift")
        diag.append(z); links.append(row)
    scale=10**12; q=[scale]*len(words)
    for _ in range(200):
        v=[(193-d)*x+sum(k*q[j] for j,k in row) for d,x,row in zip(diag,q,links)]
        m=max(v);q=[x*scale//m for x in v]
        if min(q)<=0: raise ArithmeticError("positive vector")
    for d,x,row in zip(diag,q,links):
        num=d*x-sum(k*q[j] for j,k in row)
        if 25*num < -217*60*x: raise ArithmeticError("Collatz")
    return -217,25
if __name__=="__main__":
    print(local_c2_check())
