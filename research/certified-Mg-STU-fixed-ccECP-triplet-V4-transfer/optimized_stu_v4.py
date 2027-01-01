"""Further generic-only integer common-denominator Coulomb moment contraction."""
from optimized_stu_generic import *
from math import lcm,gcd
def fast4_onebody(q,r,l,nodes,P,env,den,receipt=False,Z=F(2)):
    req(type(l)is int and 0<=l<=2 and Z>0,'literal l/Z')
    norm=F(0);kin=F(0);total=(0,0);chunks=[];ch=(0,0);hs=hashlib.sha256()
    for i,(a,b) in enumerate(zip(nodes,nodes[1:])):
        if i%100==0:guard()
        h=b-a;pp=P[i];q0,r0=q[i],r[i];dq,dr=q[i+1]-q0,r[i+1]-r0
        c0,c1,c2=q0*r0,q0*dr+r0*dq,dq*dr
        whole0,whole1=local_moments(c0,c1,c2,h)
        norm+=whole0;kin+=F(dq*dr,h)*U/2
        # Packed global integer coefficients, same separated rational and log-directed ticks.
        qg=q0*h-dq*a;rg=r0*h-dr*a;g0,g1,g2=qg*rg,qg*dr+rg*dq,dq*dr;dd=h*h
        nr=F(2*g1*h+g2*(b*b-a*a),2*dd);ni=iv(nr);lg=None
        if g0:
            req(a>0,'origin inverse nuclear');lg=logratio(F(a),F(b));ni=add(ni,scale(lg,F(g0,dd)))
        nuc=scale(ni,-Z);cen=(0,0)
        if l:
            if a:cr=F(g0*h+g2*h*a*b,dd*a*b)
            else:req(g0==g1==0,'origin inverse cent');cr=F(g2*h,dd)
            ci=iv(cr)
            if g1:
                req(a>0,'origin log cent');lg=lg if lg is not None else logratio(F(a),F(b));ci=add(ci,scale(lg,F(g1,dd)))
            cen=scale(ci,F(U*l*(l+1),2))
        lo,hi=env[i][l];pv=(0,0)
        # Local t-exact endpoint moment, root splits unchanged and same outward tick per split.
        roots={F(0),F(1)}
        if q0*q[i+1]<0:roots.add(F(-q0,dq))
        if r0*r[i+1]<0:roots.add(F(-r0,dr))
        cuts=sorted(roots)
        for aa,bb in zip(cuts[:-1],cuts[1:]):
            md=(aa+bb)/2;positive=(c0+c1*md+c2*md*md)>=0
            L,H=(lo,hi) if positive else (hi,lo)
            m0,m1=(whole0,whole1) if aa==0 and bb==1 else local_moments(c0,c1,c2,h,aa,bb)
            x=L[0]*m0+(L[1]-L[0])*m1;y=H[0]*m0+(H[1]-H[0])*m1
            req(x<=y,'signed Gaussian cell');pv=add(pv,(floor(x*S/U),ceil(y*S/U)))
        cell=add(add(pv,nuc),cen);total=add(total,cell);ch=add(ch,cell)
        if receipt:
            hs.update(f'{i},{cell[0]},{cell[1]},{nuc[0]},{nuc[1]},{pv[0]},{pv[1]},{cen[0]},{cen[1]}\\n'.encode())
            if (i+1)%100==0 or i+1==len(nodes)-1:
                chunks.append([i+1,*ch,hs.hexdigest()]);ch=(0,0);hs=hashlib.sha256()
    return norm/F(U*den),scale(add(total,iv(kin)),F(1,den)),chunks
class FastBank4(SingularBank):
    def run(self,plan):
        _,Gkeys,Hkeys,Rkeys=plan
        if self.env is None:
            self.env=potential_singular_gaussian(self.nodes,self.pars);self.stats['potential_envelopes']+=1
            expneg.cache_clear()
        for a,b,l in Hkeys:
            k=(a,b,l)
            if k not in self.HH:
                p=polys(self.q[a],self.q[b],self.nodes)
                g,h,ch=fast4_onebody(self.q[a],self.q[b],l,self.nodes,p,self.env,self.den[a]*self.den[b],True)
                if (a,b) in self.GG:req(g==self.GG[a,b],'mixed norm agreement')
                self.GG[a,b]=g;self.HH[k]=h;self.hr[k]=ch;self.stats['onebody_unique']+=1
        for a,b in Gkeys:
            if (a,b) not in self.GG:
                p=polys(self.q[a],self.q[b],self.nodes)
                self.GG[a,b]=sum((integrate_exact(v,x,y) for v,x,y in zip(p,self.nodes,self.nodes[1:])),F(0))/F(U*self.den[a]*self.den[b])
        self._R_missing([k for k in Rkeys if k not in self.RR])
        GG={k:self.GG[k] for k in Gkeys};HH={k:self.HH[k] for k in Hkeys};RR={k:self.RR[k] for k in Rkeys}
        hh=[{'key':list(k),'norm':GG[k[:2]],'bounds':of(HH[k]),'chunks':self.hr[k]} for k in Hkeys]
        rr=[{'key':[a,b,k],'bounds':of(RR[a,b,k]),'chunks':self.rr[a,b,k]} for a,b,k in Rkeys]
        return GG,HH,RR,hh,rr



def pack3(vec):
    d=lcm(*(v.denominator for v in vec))
    return tuple(v.numerator*(d//v.denominator) for v in vec),d
def dotraw(v,w):
    a,d=v;b,e=w
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2],d*e
def pterm(a,b):
    return a.numerator*b.numerator,a.denominator*b.denominator
def sumraw(terms):
    d=lcm(*(x[1] for x in terms))
    return F(sum(n*(d//q) for n,q in terms),d)
def int_polys(q,r,nodes):
    out=[]
    for i,(a,b) in enumerate(zip(nodes,nodes[1:])):
        h=b-a;dq=q[i+1]-q[i];dr=r[i+1]-r[i];q0=q[i]*h-dq*a;r0=r[i]*h-dr*a
        out.append(((q0*r0,q0*dr+r0*dq,dq*dr),h*h))
    return out
# Same exact global polynomial in common denominator h²; compute integer cell moments.
def positive_packed(c,ip):
    out=[]
    for (v,d),a,b in zip(ip,c.nodes,c.nodes[1:]):
        L=60
        powers=[b**j-a**j for j in range(1,6)]
        out.append((tuple(sum(v[j]*powers[j+k]*(L//(j+k+1)) for j in range(3)) for k in range(3)),d*L))
    return out
def inner_packed(c,ip,key,carry):
    k=key[1];prefix=carry.get(key,F(0));out=[]
    L=lcm(k+1,k+2,k+3)
    for (v,d),a,b in zip(ip,c.nodes,c.nodes[1:]):
        vec=tuple(v[j]*(L//(j+k+1)) for j in range(3));den=d*L
        xa=sum(vec[j]*a**(j+k+1) for j in range(3));xb=sum(vec[j]*b**(j+k+1) for j in range(3))
        const=prefix-F(xa,den);prefix+=F(xb-xa,den)
        out.append((const,(vec,den)))
    carry[key]=prefix;return out
def outer_fast(c,ip,k):
    out=[]
    for (v,d),a,b in zip(ip,c.nodes,c.nodes[1:]):
        if not a and any(v[j] and j-k-1<=-1 for j in range(3)):
            out.append(None);continue
        terms=[];log=F(0)
        for j,x in enumerate(v):
            if not x:continue
            e=j-k-1
            if e==-1:log=F(x,d)
            else:
                z=powerdiff(a,b,e+1);terms.append((x*z.numerator,d*z.denominator))
        out.append((sumraw(terms) if terms else F(0),log))
    return out
class FastRBank(FastBank4):
    def _R_missing(self,keys):
        if not keys:return
        totals={k:(0,0) for k in keys};chunks={k:[] for k in keys};carry={}
        n=len(self.nodes)-1
        for start in range(0,n,100):
            guard();end=min(start+100,n);c=self._chunk(start,end);PP={};II={};POLY={};OO={}
            def poly(pair):
                if pair not in POLY:POLY[pair]=int_polys(c.q[pair[0]],c.q[pair[1]],c.nodes)
                return POLY[pair]
            def pos(pair):
                if pair not in PP:PP[pair]=positive_packed(c,poly(pair))
                return PP[pair]
            def inner(pair,k):
                kk=(pair,k)
                if kk not in II:II[kk]=inner_packed(c,poly(pair),kk,carry)
                return II[kk]
            def outer(pair,k):
                kk=(pair,k)
                if kk not in OO:OO[kk]=outer_fast(c,poly(pair),k)
                return OO[kk]
            for a,b,k in keys:
                ap=pos(a);bp=pos(b);ai=inner(a,k);bi=inner(b,k)
                ao=outer(a,k);bo=outer(b,k)
                chunk=(0,0);hs=hashlib.sha256()
                for j,(x,y) in enumerate(zip(c.nodes,c.nodes[1:])):
                    ca,ia=ai[j];cb,ib=bi[j]
                    if a==b:
                        z,d=dotraw(ia,bp[j]);terms=[(2*z,d)];logs=[]
                        if ca:
                            req(bo[j] is not None,'origin inverse');rr,ll=bo[j];v,w=pterm(ca,rr);terms.append((2*v,w));v,w=pterm(ca,ll);logs.append((2*v,w))
                    else:
                        terms=[dotraw(ia,bp[j]),dotraw(ib,ap[j])];logs=[]
                        if ca:
                            req(bo[j] is not None,'origin inverse');rr,ll=bo[j];terms.append(pterm(ca,rr));logs.append(pterm(ca,ll))
                        if cb:
                            req(ao[j] is not None,'origin inverse');rr,ll=ao[j];terms.append(pterm(cb,rr));logs.append(pterm(cb,ll))
                    rat=sumraw(terms);log=sumraw(logs) if logs else F(0);cell=iv(rat)
                    if log:cell=add(cell,scale(logratio(F(x),F(y)),log))
                    chunk=add(chunk,cell);hs.update(f'{start+j},{cell[0]},{cell[1]}\n'.encode())
                key=(a,b,k);totals[key]=add(totals[key],chunk);chunks[key].append([end,*chunk,hs.hexdigest()])
            self.stats.update(c.stats);self.stats['chunks']+=1
            del c,PP,II,POLY,OO
        for a,b,k in keys:
            den=self.den[a[0]]*self.den[a[1]]*self.den[b[0]]*self.den[b[1]]
            self.RR[a,b,k]=scale(totals[a,b,k],F(1,U*den));self.rr[a,b,k]=chunks[a,b,k]
def main():
    controls();angular.check();rows=[]
    for n in (64,137,203):
        a,b,c,t=run(SingularBank,n);x,y,z,dt=run(FastRBank,n)
        req((a,b,c)==(x,y,z),'all raw exact equivalent')
        req((serial(a),serial(b),serial(c))==(serial(x),serial(y),serial(z)),'every chunk hash exact')
        for name,item in [('FULL',x),('OLD0',y),('OLD1',z)]:
            req(serial(item)+'\n'==Path(f'v1/GENERIC-{n}-{name}.json').read_text(),'prior exact')
            Path(f'V4-GENERIC-{n}-{name}.json').write_text(serial(item)+'\n')
        rows.append({'n':n,'baseline_s':t,'optimized_s':dt,'fresh_reduction':1-dt/t,'vs_actual':1-dt/1.288291537995974,'exact_all43R13G13H_both_old_subsets':True,'rss_KiB':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss})
        print(json.dumps(rows[-1],sort_keys=True),flush=True)
    Path('V4-BENCH.json').write_text(json.dumps(rows,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':main()
