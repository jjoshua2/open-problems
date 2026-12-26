"""Independent rational HH ground diagnostic projection using literal coupling anchors."""
from fractions import Fraction as Q
from math import ceil,floor,isqrt,factorial
import json
# Independent Machin identity pi/4=4 atan(1/5)-atan(1/239), alternating directed.
def arctan(x,n):
    p=sum((-1)**k*x**(2*k+1)/Q(2*k+1)for k in range(n))
    q=p+(-1)**n*x**(2*n+1)/Q(2*n+1)
    return min(p,q),max(p,q)
a,b=arctan(Q(1,5),60);c,d=arctan(Q(1,239),60)
pi_lo=Q("3.141592653589793238462643383279");pi_hi=pi_lo+Q(1,10**30)
assert pi_lo<16*a-4*d<=16*b-4*c<pi_hi
S=10**12
up=lambda x:Q(ceil(x*S),S)
down=lambda x:Q(floor(x*S),S)
def sqbounds(x):
    assert x>=0
    # Exact lower/strict upper on S grid; independently assert defining square inequality.
    q=isqrt(floor(x*S*S));lo=Q(q,S);hi=Q(q+1,S);assert lo*lo<=x<hi*hi
    return lo,hi
def free(n,bc):
    if bc=="A":
        assert n%4==0
        # ± odd momenta, occupied n/4 per positive half spin. Finite sine identity.
        s=pi_lo/n-(pi_hi/n)**3/6
        assert s>0
        # exact stronger directional interval via alternating sin to 9/11 powers, as sanity
        def sint(x,k):return sum((-1)**j*x**(2*j+1)/factorial(2*j+1)for j in range(k))
        lo=sint(pi_lo/n,6);hi=sint(pi_hi/n,5)
        assert 0<s<=lo<=hi
        result=down(-Q(4)/(n*s));assert result<=-Q(4)/(n*lo)
        return result
    assert bc=="O" and n%2==0
    total=Q(0)
    for j in range(1,n//2+1):
        x=pi_lo*j/(n+1);assert x<pi_hi/2
        # independent recurrence of terms instead of powers/factorial helper
        t=Q(1);p=t
        for k in range(1,13):
            t*=-x*x/Q((2*k-1)*2*k);p+=t
        total+=p
    return down(-4*total/n)
def check(data,results):
    w=Q(5);gstar=Q(4);a=gstar/w;cstar=gstar*gstar/w;ustar=1-2*cstar
    assert (a,cstar,ustar)==(Q(4,5),Q(16,5),Q(-27,5))
    lowers={x:Q(y)for x,y in data["lower"]}
    for (key,u0),R in zip(data["target"],results):
        u=Q(u0);rr=sorted((v for v in data["sources"] if v["id"].split("/")[1].startswith(key+"_")),key=lambda v:v["params"]["g"])
        assert len(rr)==3 and rr[-1]["id"]==R["id"]
        N=rr[0]["N"];bc=rr[0]["boundary"];g=[Q(v["params"]["g"])for v in rr]
        assert g==[Q("2.2360679775"),Q("3.16227766017"),Q(4)]
        assert all(v["params"]["N_up"]==v["params"]["N_dn"]==N//2 and v["params"]["t"]==v["params"]["U"]==1 and v["params"]["w"]==5 and not v["params"]["spinless"] and v["boundary"]==bc and v["N"]==N for v in rr)
        L=[lowers[v["id"]]for v in rr]
        sec=[(u-L[i])/(gstar-g[i])+2*a for i in (0,1)]
        kin=free(N,bc);assert kin==Q(R["kinetic_lower"])
        # Explicitly construct envelope using c exact from raw decimal and electronic lower floor L+c.
        E=[]
        for x,l,v in zip(g,L,rr):
            c=x*x/w;U=1-2*c
            E.append(((U-ustar)/w,(u+cstar-l-c)/w,v["id"]))
        E.append((-ustar/w,(u+cstar-kin)/w,"free kinetic"))
        assert [[str(m),str(b),k]for m,b,k in E]==R["envelope"]
        positives=[-b/m for m,b,k in E if m>0];assert all(m>=0 and (m or b>=0) for m,b,k in E)
        d0=max([Q(0)]+positives);assert 0<d0<Q(1,2)
        P=lambda x:min(m*x+b for m,b,_ in E)
        ptotal=P(Q(1,2));assert ptotal>=0
        assert down(d0)==Q(R["D_lower"]) and up(ptotal)==Q(R["P_residual_upper"]) and down(1-ptotal)==Q(R["cond_vac_lower"])
        assert [str(up(x))for x in sec]==R["secants"]
        cmin=[];cmax=[];bmin=[];bmax=[];ev=[];dv=[];old=None
        for k in range(4096):
            x=(d0*(4096-k)+Q(k,2))/4096;y=(d0*(4095-k)+Q(k+1,2))/4096
            assert d0<=x<y<=Q(1,2) and (old==None or old==x);old=y
            p=P(y);assert p>=0
            Lx,Ux=sqbounds(2*x);Ly,Uy=sqbounds(2*y);Lp,Up=sqbounds(p);_,UU=sqbounds(2*y*p)
            cmin.append(-4*a*y-2*UU);cmax.append(-4*a*x+2*UU)
            bmin.append(a*a+max(Q(0),a*Lx-Up)**2);bmax.append(a*a+(a*Uy+Up)**2)
            ev.append(2*x-p);dv.append(x-p)
        assert old==Q(1,2)
        Uc=min(min(sec),max(cmax));assert Uc<0
        expected=dict(C_lower=down(min(cmin)),C_upper=up(Uc),operator_C_upper=up(max(cmax)),
            phonon_number_lower=down(max(min(bmin),a*a+Uc*Uc/4)),phonon_number_upper=up(max(bmax)),
            joint_even_vac_lower=down(min(ev)),joint_double_vac_lower=down(min(dv)),
            product_mean_density_variance_lower=down(-Uc/(2*a)))
        for k,v in expected.items():assert v==Q(R[k]),(R["id"],k,v,R[k])
        assert R["homogeneous_product_excluded"] and R["u"]==u0 and Q(R["lower"])==L[-1]
        # Explicit probability constraints and joint nontrivial floors all at strict values.
        assert 0<Q(R["joint_double_vac_lower"])<=Q(R["joint_even_vac_lower"])<=1
        assert 0<Q(R["product_mean_density_variance_lower"])<=1
        print(R["id"],"exact all4096 bins and all endpoints",R["D_lower"],R["C_upper"],R["phonon_number_lower"],R["joint_even_vac_lower"])
    print("independent all3 exact diagnostic rows PASS")

if __name__=="__main__":
 from pathlib import Path
 d=json.loads(Path("inputs.json").read_text(),parse_float=Q);r=json.loads(Path("results.json").read_text());check(d,r)
