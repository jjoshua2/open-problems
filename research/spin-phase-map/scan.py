import sys, json, os, lattices as L, softmode as S
sq={16:[(4,0),(0,4)],18:[(3,3),(3,-3)],20:[(4,2),(-2,4)],24:[(4,0),(0,6)],26:[(5,1),(-1,5)]}
tr={12:[(2,2),(-2,4)],16:[(4,0),(0,4)],24:[(4,2),(-2,5)] ,18:[(3,3),(3,-3)]}
kg={12:[(2,0),(0,2)],18:[(1,2),(3,0)],24:[(1,2),(3,-2)]}
sh={12:[(1,1),(-1,1)],18:[(1,1),(-1,2)],24:[(2,0),(0,2)]}
hc={16:[(2,2),(2,-2)],18:[(3,0),(0,3)],24:[(2,2),(-2,4)],20:[(3,1),(-1,3)]}
ss={16:[(2,0),(0,2)],20:[(2,1),(-1,2)],24:[(2,0),(0,3)]}
cb={16:[(2,2),(2,-2)],20:[(3,1),(-1,3)],24:[(3,3),(2,-2)]}
jobs=[]
def add(fam,N,par,f): jobs.append((f"{fam}_{N}_{par}",fam,N,par,f))
for N in (12,16,20,24):
    for j in (0,.2411,.35,.5,.7): add('chain',N,j,lambda N=N,j=j:L.chain(N,j))
    for d in (.1,.3,.6): add('dimchain',N,d,lambda N=N,d=d:L.chain(N,0,d))
    for r in (.5,1.,2.): add('ladder',N,r,lambda N=N,r=r:L.ladder(N//2,r))
for N in (16,18,20,24):
    for j in (0,.2,.4,.5,.55,.6,.7,1.):
        if N==18 and j>0.45: continue
        add('square',N,j,lambda N=N,j=j:L.square(sq[N],j))
for N in (12,16,24):
    for j in (0,.08,.125,.2,.5): add('triangular',N,j,lambda N=N,j=j:L.triangular(tr[N],j))
for N in (12,18,24):
    for j in (-.1,0,.1,.3): add('kagome',N,j,lambda N=N,j=j:L.kagome(kg[N],j))
    for j in (.6,1.,1.5): add('shuriken',N,j,lambda N=N,j=j:L.shuriken(sh[N],j))
for N in (16,18,20,24):
    for j in (0,.1,.2,.3,.5): add('honeycomb',N,j,lambda N=N,j=j:L.honeycomb(hc[N],j))
for N in (16,20,24):
    for j in (.4,.6,.7,.8,1.,1.5): add('shastry',N,j,lambda N=N,j=j:L.shastry(ss[N],j))
    for j in (.5,.8,1.,1.3): add('checker',N,j,lambda N=N,j=j:L.checkerboard(cb[N],j))
add('pyrochlore',16,1.,lambda:L.pyrochlore([(-1,1,1),(1,-1,1),(1,1,-1)])); add('pyrochlore',24,1.,lambda:L.pyrochlore([(1,1,-1),(1,-1,1),(-2,1,1)]))
for N,T in ((12,[(1,1),(-1,1)]),(18,[(1,1),(-1,2)]),(24,[(2,0),(0,2)])):
    add('mapleleaf',N,1.,lambda T=T:L.mapleleaf(T))
    for j in (.5,1.,2.): add('star',N,j,lambda T=T,j=j:L.star(T,j))
held=[]
def addh(fam,N,par,f): held.append((f"{fam}_{N}_{par}",fam,N,par,f))
for N in (18,24):
    for j in (.1,.2,.3,.4,.5,.6,.8): addh('hc-j2j3',N,j,lambda N=N,j=j:L.honeycomb_j2j3(hc[N],j))
for N in (16,20):
    for j in (.2,.4,.6,.7,.8,.9,1.,1.2): addh('aniso',N,j,lambda N=N,j=j:L.aniso(sq[N],j))
for N in (18,20):
    for j in (.1,.2,.3,.4,.5,.6,.8): addh('sq-j3',N,j,lambda N=N,j=j:L.square_j3(sq[N],j))
big24=[q for q in jobs if q[2]==24 and (q[1],q[3]) in [('chain',.2411),('chain',.35),('chain',0),('square',.4),('square',.5),('square',.6),('square',0),('honeycomb',.1),('honeycomb',.2),('honeycomb',.3),('kagome',-.1),('kagome',0),('kagome',.1),('kagome',.3),('triangular',0),('triangular',.08),('triangular',.125),('checker',.5),('checker',.8),('checker',1.),('shastry',.6),('shastry',.7),('shastry',.8),('shuriken',1.),('shuriken',1.5),('star',1.),('mapleleaf',1.),('pyrochlore',1.)]]
key24=[q for q in held if q[0] in ('hc-j2j3_24_0.3','hc-j2j3_24_0.4')]+[q for q in big24 if q[0] in ('honeycomb_24_0.2','honeycomb_24_0.3','kagome_24_0','pyrochlore_24_1.0','shuriken_24_1.0','chain_24_0.2411','chain_24_0.35')]
if __name__=='__main__':
    if len(sys.argv)>3: jobs={'held':held,'big24':big24,'key24':key24}[sys.argv[3]]
    lo,hi=int(sys.argv[1]),int(sys.argv[2]); os.makedirs('out',exist_ok=True)
    for name,fam,N,par,f in sorted(jobs,key=lambda q:q[2]):
        if not lo<=N<=hi or os.path.exists(f'out/{name}.json'): continue
        try:
            n,b,pos=f(); assert n==N,(n,N); r=S.analyse(n,b,chi=N<20)
        except Exception as ex: print(name,'FAILED',repr(ex),flush=True); continue
        r.update(family=fam,param=par,bonds=[(int(i),int(j),float(J)) for i,j,J in b],pos=pos.round(5).tolist())
        json.dump(r,open(f'out/{name}.json','w'))
        g=lambda k:(f"{k}: {r[k]['omega']:.3f} {r[k]['sigma']:.3f} g{r[k]['gap']:.3f} Z{r[k]['Z']:.2f}" if r.get(k) else k+': -')
        print(f"{name:20s} e={r['e']:.6f} S2={r['S2']:.0e} g1={r['gap1']:.3f} | {g('T')} | {g('S')} | {g('X')} | {r['time']:.0f}s",flush=True)
