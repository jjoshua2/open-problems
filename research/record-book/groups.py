"""Best rigorous upper bound and exact value for each instance, and groups that differ in one linear coupling."""
import pickle, collections, math, json
R=pickle.load(open('data/flat.pkl','rb'))
UB_PROJ={'FN-DMC','FN-GFMC','LR-DMC','FP-DMC'}
byid=collections.OrderedDict()
for r in R: byid.setdefault(r['id'],[]).append(r)
def info(i):
    L=[r for r in byid[i] if not r['flag']]
    ex=[r for r in L if r['bt']=='exact']
    ub=[r for r in L if r['bt'] in('variational','exact') or (r['bt']=='projected' and r['method'] in UB_PROJ)]
    va=[r for r in L if r['bt']=='variational']
    pr=[r for r in L if r['bt']=='projected' and r['method'] in UB_PROJ]
    oth=[r for r in L if r['bt'] in('extrapolated','approximate') or (r['bt']=='projected' and r['method'] not in UB_PROJ)]
    m=lambda c:min(c,key=lambda r:r['E']) if c else None
    exb=None
    if ex: exb=min(ex,key=lambda r:(r['s'] or 0, r['E']))
    return dict(ub=m(ub),va=m(va),pr=m(pr),ex=exb,oth=oth,all=L)
INF={i:info(i) for i in byid}
