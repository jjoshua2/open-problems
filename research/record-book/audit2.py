"""Curvature audit of every family with our newest energies; also: which sibling state, moved to another coupling, would beat the listed value there."""
import sys
from audit import *
import csv
P={r['instance_id']:r for r in csv.DictReader(open('data/progress.csv'))}
def ours_total(i):
    q=P.get(i); r0=byid[i][0]; N=r0['N']
    if not q or not q['our_energy']: return None
    e=float(q['our_energy']); s=float(q['our_sigma'] or 0)
    if q['listed_energy']:
        l=float(q['listed_energy']); v=INF[i]['va'] or INF[i]['ub']; f=v['E']/l if l else N
    else: f=N if r0['model'] not in('J1J2','Heisenberg','ShastrySutherland') else 4*N
    # snap the factor to N, 4N or 1
    c=min((N,4*N,1,-N),key=lambda x:abs(math.log(abs(f/x)))) if f else N
    if abs(f/c-1)>0.05: print('odd factor',i,f,N)
    return e*c,s*c
def bp(i,sc):
    E,s,src=best_point(i,sc); o=ours_total(i)
    if o and sc*o[0]<E: return sc*o[0],sc*o[1],'ours'
    return E,s,src
if __name__=='__main__':
    G=fam(); out=[]
    for i in P:
        if i not in INF or not P[i]['our_energy']: continue
        I=INF[i]
        if I['ub'] is None:   # cells with no listed upper bound: add them
            r=byid[i][0]; p=r['params']; N=r['N']; o=ours_total(i)
            I['ub']=dict(r); I['ub'].update(E=o[0],s=o[1],method='ours')
    G=fam()
    for k,L in G.items():
        d={}
        for lam,sc,i in L:
            E,s,src=bp(i,sc)
            if lam not in d or E<d[lam][1]: d[lam]=(lam,E,s,i,src,sc)
        pts=[d[x] for x in sorted(d)]
        if len(pts)<3: continue
        r=lp(pts)
        if r is None: continue
        x,nv=r; rel=max(x)/max(1e-12,abs(np.mean([p[1] for p in pts]))); out.append((rel,k,pts,x,nv))
    for rel,k,pts,x,nv in sorted(out,key=lambda t:-t[0]):
        if k[0] in('Atom','Molecule'): continue
        print(k,'triples',nv)
        for p,xx in zip(pts,x):
            r=byid[p[3]][0]; sc2=1e6 if r['model'].startswith('HEG') else (0.25 if r['model'] in('J1J2','Heisenberg','ShastrySutherland') else 1); u=1/p[5]/r['N']
            if xx>0: print('     %-9g E/N %.6f +- %.1g (%s %s) room >= %.3g per particle/site'%(p[0],p[1]*u*(1 if sc2==1e6 else sc2),p[2]*u,p[4],p[3],xx*u*sc2))
