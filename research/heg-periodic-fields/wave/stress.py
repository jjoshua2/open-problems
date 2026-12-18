from check import *
g,c,o,s=init('14_90')
base=Fast(g,np.zeros(41),6,None)
p=Fast(g,c,o,s)
v=np.array(json.load(open(out/'residual_14_90.json'))['linearize'])
new=Fast(g,np.r_[p.c,v],7,s)
x=np.random.default_rng(394011).uniform(-g.L/2,g.L/2,(2048,42))
Y=np.load(cache/'rw471000.npy')[:,::48].reshape(-1,42)
ans={}
for name,X in [('uniform',x),('equilibrium',Y)]:
    ans[name]={}
    for k,fn in [('base',base),('sixth',p),('new',new)]:
        b=2*(fn(.85*X)-fn(X))+42*np.log(.85)
        if k=='base':b0=b
        ans[name][k]=dict(n=len(b),positive=int((b>0).sum()),worst=b.max(),added=int(((b0<=0)&(b>0)).sum()),removed=int(((b0>0)&(b<=0)).sum()))
print(ans)
save('stress',ans)
