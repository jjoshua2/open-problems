import sys
from groups import *
import numpy as np, itertools
def fam():
    G=collections.defaultdict(list)
    for i,I in INF.items():
        r=byid[i][0]; p=r['params'] or {}; m=r['model']; N=r['N']
        def add(key,lam,scale): 
            if I['ub'] is not None: G[key].append((lam,scale,i))
        if m in('HEG2D','HEG3D'): add((m,r['lattice'],N,p['N_up'],p['N_dn'],str(p.get('twist'))),p['rs'],p['rs']**2/N)
        elif m in('Hchain','Hsheet'):
            if p.get('basis') in('none',None): add((m,r['lattice'],N,p['N_up'],p['N_dn'],r['bc'],str(p.get('twist'))),p['R'],p['R']**2/N)
        elif m=='J1J2': add((m,r['lattice'],N,r['bc']),p['J2'],1/(4*N))
        elif m=='Heisenberg' and r['lattice'] in('square','triangular','chain'): add(('J1J2',r['lattice'],N,r['bc']),0.0,1/(4*N))
        elif m=='Hubbard':
            if p.get('V1') is None:
                add((m,'U',r['lattice'],N,r['bc'],json.dumps(p['Nf']),p.get('t2')),p['U'],1/N)
                add((m,'t2',r['lattice'],N,r['bc'],json.dumps(p['Nf']),p['U']),p.get('t2') or 0.0,1/N)
        elif m=='ShastrySutherland': add((m,r['lattice'],N,r['bc']),p['J'],1/(4*N))
        elif m=='tJ': add((m,r['lattice'],N,r['bc'],p['N_up'],p['N_dn'],p.get('t2')),p['J'],1/N)
        elif m=='TFIsing': add((m,r['lattice'],N,r['bc']),p['h'],1/N)
        elif m=='tV': add((m,r['lattice'],N,r['bc'],p.get('Nf')),p['V'],1/N)
        elif m in('Holstein','HubbardHolstein'):
            add((m,'g',r['lattice'],N,r['bc'],json.dumps({k:v for k,v in p.items() if k!='g'})),p['g'],1/N)
            add((m,'w',r['lattice'],N,r['bc'],json.dumps({k:v for k,v in p.items() if k!='w'})),p['w'],1/N)
        elif m=='BoseHubbard': add((m,r['lattice'],N,r['bc'],p['N_b']),p['U'],1/N)
        elif m=='QDot2D': add((m,p['N_up'],p['N_dn']),p.get('w',p.get('omega'))**2,1.0)
        elif m=='Atom': add((m,p['N_up'],p['N_dn'],p.get('basis'),p.get('variant')),p['Z'],1.0)
    return G
if __name__=='__main__':
    G=fam(); res=[]
    ng=0
    for k,L in G.items():
        L=sorted(L)
        # merge duplicates of the same lambda
        if len({l[0] for l in L})<3: continue
        ng+=1
        pts=[]
        for lam,sc,i in L:
            I=INF[i]; r=I['ub']
            pts.append((lam,sc*r['E'],sc*(r['s'] or 0),i,I['ex'] is not None,sc))
        for a,b,c in itertools.combinations(pts,3):
            if not a[0]<b[0]<c[0]: continue
            w3=(b[0]-a[0])/(c[0]-a[0]); w1=1-w3
            D=w1*a[1]+w3*c[1]-b[1]; s=math.sqrt((w1*a[2])**2+(w3*c[2])**2+b[2]**2)
            if D>0: res.append((D/s if s>0 else 1e9,D,s,k,a,b,c,w1,w3))
    print('groups with 3+ points',ng,'violating triples',len(res))
    # best per group
    seen=collections.OrderedDict()
    for x in sorted(res,key=lambda x:-x[1]):
        seen.setdefault(x[3],[]).append(x)
    for k,v in sorted(seen.items(),key=lambda kv:-max(x[0] if x[0]<1e8 else 0 for x in kv[1])):
        v=sorted(v,key=lambda x:-(x[0] if x[0]<1e8 else 0))
        x=v[0]
        print(k,'n',len(v)); 
        for x in v[:3]:
            a,b,c=x[4:7]
            print('    signif %.1f D=%.3g +- %.2g  lam %g < %g < %g  w %.2f %.2f  exact %s %s %s'%(x[0],x[1],x[2],a[0],b[0],c[0],x[7],x[8],a[4],b[4],c[4]))
