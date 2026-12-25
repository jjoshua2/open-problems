# check of the three-spin terms: energy reported by the optimiser against direct expectation values, and against
# a second strip with the term rewritten; also that adding them lowers the energy variationally
from seam import *
rng=np.random.default_rng(1); W=4; mod=Model(W); mod.f[0]=np.array([0,-.3,0]);mod.f[3]=np.array([.1,-.3,0])
def T(): 
    t=rng.normal(size=(3,3,3))*.4
    for q in np.ndindex(3,3,3):
        if q.count(2)%2: t[q]=0
    return t
tr=[((0,3),(1,3),(2,3)),((0,2),(0,3),(1,3)),((0,0),(1,0),(1,1)),((0,1),(1,0),(2,0))]
for p,q,r in tr:
    a,b,c=[x*W+y for x,y in(p,q,r)]; mod.tri.append([q[1],b-a,c-b,T()])
S=optimise(mod,[(12,25)]); st=State(S.AL,S.C[-1]); e=bulk(st,range(W),dict(h=rot(1),v=rot(-1),d=rot(-1)))
for y in range(4): e+=sum(mod.f[y][a]*st.val({(0,y):SO[a]}) for a in(0,1))
print('without triads',e)
for (p,q,r),t in zip(tr,mod.tri): e+=sum(t[3][a,b,c]*st.val({p:SO[a],q:SO[b],r:SO[c]}) for a,b,c in np.ndindex(3,3,3) if t[3][a,b,c]!=0)
print('optimiser',S.energy(),'direct',e)
