
# ============================================ GATES, DATA, MAIN ============================================
@lru_cache(None)
def sectors():
    """{(N,J): [state of four sites, copy, component]}: orthonormal basis of the states of four sites with N electrons and spin J"""
    cur={O0:np.ones((1,1,1))}
    for _ in range(4):
        new={}
        for (n,j),v in cur.items():
            for s in (0,1,2):
                for j2 in range(abs(j-JS[s]),j+JS[s]+1,2):
                    w=np.zeros((len(v),4,v.shape[1],j2+1))
                    for z,m1 in IDX[s]:
                        for a,m in enumerate(ms(j)):
                            for b,m2 in enumerate(ms(j2)): w[:,z,:,b]+=cg(j,m,JS[s],m1,j2,m2)*v[:,:,a]
                    new.setdefault((n+s,j2),[]).append(w.reshape(4*len(v),-1,j2+1))
        cur={q:np.concatenate(x,1) for q,x in new.items()}
    return cur
def gate(th):
    """matrix on four sites that conserves the electron number and the spin: in every sector the exponential of an antisymmetric matrix with elements th"""
    out=np.zeros((256,256)); a=0
    for v in sectors().values():
        m=v.shape[1]; k=np.zeros((m,m)); z=m*(m-1)//2; k[np.triu_indices(m,1)]=th[a:a+z]; a+=z; k=(k-k.T)/256; x=t=np.eye(m)
        for i in range(1,12): t=t@k/i; x=x+t
        for _ in range(8): x=x@x
        out+=np.einsum('xam,ab,ybm->xy',v,x,v)
    up,dn=(np.array([sum(c[(i>>2*k)&3] for k in range(4)) for i in range(256)]) for c in ((0,1,0,1),(0,0,1,1))); assert a==len(th) and not out[(up[:,None]!=up)|(dn[:,None]!=dn)].any()          # both electron numbers exactly
    return out
def paths(n,last):
    """labels of all scalar operators on n sites whose last operator is in `last`"""
    cur=[((),0,0)]
    for i in range(n): cur=[(p+((a,K2),),q+OPS[a][0]-OPS[a][1],K2) for p,q,K in cur for a in (range(10) if i<n-1 else last) for K2 in range(abs(K-OPS[a][2]),K+OPS[a][2]+1,2)]
    return [p for p,q,K in cur if q==0 and K==0]
def string_list():
    """the strings of the effective Hamiltonian, in the order of the stored numbers"""
    pairs=[(2*p,2*p+1) for p in range(W//2)]; c=[(q,paths(2,range(10))) for q in pairs]+[(pairs[p]+pairs[p+1],paths(4,range(10))) for p in range(W//2-1)]+[(pairs[0]+pairs[-1],paths(4,range(10)))]+[(q+(W+x,),paths(3,(6,7))) for q in pairs for x in q]
    return [tuple((s,a,K) for s,(a,K) in zip(q,p)) for q,l in c for p in l]
DATA="""
@DATA@
"""
def unpack():
    """gates, couplings, and the small state from which the search starts"""
    raw=zlib.decompress(base64.b85decode(DATA.replace('\n',''))); n=int.from_bytes(raw[:4],'little'); head=json.loads(raw[4:4+n]); pos=4+n
    def take(kind,shape,unit): nonlocal pos; m=math.prod(shape); x=np.frombuffer(raw,kind,m,pos); pos+=x.nbytes; return x.reshape(shape)*unit
    th=take('<i4',(W//2,head['gate']),1e-6); keys=string_list(); c=take('<i4',(len(keys),),1e-4); strings={k:float(x) for k,x in zip(keys,c) if x}
    A=[{((l[0],l[1]),(r[0],r[1])):take('<i2',(m,k),1/32767) for l,r,m,k in site} for site in head['A']]; C={(r[0],r[1]):take('<i2',(m,k),1/32767) for r,m,k in head['C']}; assert pos==len(raw)
    for a in A:          # restore orthonormal columns
        for r,ls in grp(a,1).items():
            ls.sort(); x=polish(np.concatenate([a[l,r] for l in ls]).astype(F)); i=0
            for l in ls: m=len(a[l,r]); a[l,r]=x[i:i+m]; i+=m
    return th,strings,A,C
def search(strings,A,C):
    s=Half(strip_hamiltonian(strings,@CUT@),ELECTRONS); s.start(A,C); s.middle(12)
    for D,p,kry in PLAN: e,m=s.cycle(D,p,kry); say(f'sweep with {D}+{p}: multiplets, states on the middle bond {s.size(s.n)}, effective energy {m:.6f}, weight cut {s.maxlost:.1e}')
    return s.A,s.C
def main():
    th,strings,A,C=unpack(); A,C=search(strings,A,C); P=Proof(A,C,ELECTRONS); del A,C; er,dr=P.rows(); say(f'rows one and two {er:.9f}, error at most {dr:.1e}')
    es,ds,_=seam_energy([gate(x) for x in th],P); say(f'seam {es:.9f}, error at most {ds:.1e}')
    e=(Fraction(er)+Fraction(es))/32; d=(Fraction(dr)+Fraction(ds))/32; say(f'energy per site {float(e):.9f}, error at most {float(d):.1e}'); assert e+d<=Fraction(UPPER),'the claim is not reached'
    # lower end: the repulsion is not negative, and 28 free electrons of each spin have at least this energy
    print(json.dumps({'interval':['-1.58211',UPPER]}))
if __name__=='__main__': main()
