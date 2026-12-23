"""Target energies (Ha per atom) for open hydrogen chains, from three rules tested in hlaw.py, hlaw2.py and hlaw3.py:
 size: e(N) = e + a/N + b/N^2 through exact 10, 30 and 50-atom energies (minimal basis);
 local basis: the energy a larger basis adds per atom is the same at 10, 30 and 50 atoms for spacings of 1.6 bohr and more;
 constant fixed-node error: the error per atom of the published fixed-node runs is taken from 10 atoms, where the exact energy is known;
 far apart (10 and 15 bohr): van der Waals pull plus spin exchange between free atoms."""
import sys,re
from groups import byid
from hlaw import rows
from hlaw2 import af,dm,RS
from hlaw3 import lr,cbs10
import numpy as np
HEIS={2:-.75,4:-1.6160254038,6:-2.4935771339,8:-3.3749325987,10:-4.2580352073}   # open spin-1/2 chains, sum of S.S
def law(R):
    e={N:dm(N,R,'sto6g')[0] for N in(10,30,50)}; A=np.array([[1,1/n,1/n**2] for n in e]); return np.linalg.solve(A,np.array(list(e.values())))
def far(N,R):
    vd=lambda r:-(6.49902670540/r**6+124.399083583/r**8+3285.82841/r**10+121486/r**12)
    J=1.636*R**2.5*np.exp(-2*R); return -.5+sum((N-k)*vd(k*R) for k in range(1,N))/N+J*(HEIS[N]+0*(N-1)/4)/N
def qz10(R): 
    a=rows(10,R,'ccpvqz','MRCI\\+Q'); b=rows(10,R,'ccpvtz','MRCI\\+Q'); return (a[0][0]-b[0][0]) if a and b else af(10,R,'ccpvqz')[0]-af(10,R,'ccpvtz')[0]
def z510(R):
    a=rows(10,R,'ccpv5z','MRCI\\+Q'); b=rows(10,R,'ccpvqz','MRCI\\+Q'); return (a[0][0]-b[0][0]) if a and b else af(10,R,'ccpv5z')[0]-af(10,R,'ccpvqz')[0]
def dz(N,R):
    r=dm(N,R,'ccpvdz')
    if r: return r[0],3e-5,'published DMRG'
    a=af(N,R,'ccpvdz'); return a[0],1.5e-4,'published AFQMC'
def tz(N,R):
    if N==10: return dm(10,R,'ccpvtz')[0],3e-5,'published DMRG'
    if R>=1.6: d=dz(N,R); return d[0]+dm(10,R,'ccpvtz')[0]-dm(10,R,'ccpvdz')[0],2e-4,'basis gain carried over from 10 atoms'
    return af(N,R,'ccpvtz')[0],2e-4,'published AFQMC'
def qz(N,R):
    if N==10: return dm(10,R,'ccpvtz')[0]+qz10(R),1.5e-4,'published MRCI and AFQMC'
    if R>=1.6: return tz(N,R)[0]+qz10(R),2.5e-4,'basis gain carried over from 10 atoms'
    if N==30: return af(30,R,'ccpvqz')[0],2e-4,'published AFQMC'
    return af(50,R,'ccpvtz')[0]+af(30,R,'ccpvqz')[0]-af(30,R,'ccpvtz')[0],4e-4,'basis gain carried over from 30 atoms'
def z5(N,R): return qz(N,R)[0]+z510(R),(3e-4 if R>=1.6 or N==10 else 3e-3),'basis gain carried over from 10 atoms'
def target(i):
    m=re.fullmatch(r'Hchain/chain_(\d+)_O_R([\d.]+)_(\w+)',i)
    if not m: return None
    N,R,b=int(m[1]),float(m[2]),m[3]
    if b=='none' and R>=10 and N in HEIS: return far(N,R),1e-7,'van der Waals pull and spin exchange between free atoms'
    if b=='none' and N==2 and R==1.4: return -1.174475714220/2,1e-12,'exact two-electron molecule from the literature'
    if R not in RS: return None
    if b=='sto6g':
        if N in(10,30,50): return dm(N,R,b)[0],2e-6,'published DMRG'
        return law(R)@[1,1/N,1/N**2],5e-6,'size law through 10, 30 and 50 atoms'
    if b in('ccpvdz','ccpvtz','ccpvqz','ccpv5z') and N in(10,30,50): return dict(ccpvdz=dz,ccpvtz=tz,ccpvqz=qz,ccpv5z=z5)[b](N,R)
    if b=='none':
        a=lr(N,R); a0=lr(10,R); c=cbs10(R)
        if N==10: return c[0],c[1],'published extrapolated references'
        if a: return a[0]-(a0[0]-c[0]),2e-4,'fixed-node value minus its error per atom at 10 atoms'
if __name__=='__main__':
    import csv
    P={r['instance_id']:r for r in csv.DictReader(open('data/progress.csv'))}
    n=0; out=[]
    for i in sorted(P):
        if not i.startswith('Hchain'): continue
        t=target(i); r=P[i]; e=min([float(x) for x in(r['listed_energy'],r['our_energy']) if x] or [9.])
        out.append((i,r['stage'],r['verifier_can_score'],e if e<9 else None,t))
    print('chains',len(out),'with target',sum(o[4] is not None for o in out),'scorable with target',sum(o[4] is not None and o[2]=='True' for o in out),'of',sum(o[2]=='True' for o in out),'no value on record',sum(o[3] is None for o in out))
    print('no target:',[o[0] for o in out if o[4] is None])
    for b in('sto6g','sto3g','ccpvdz','ccpvtz','ccpvqz','ccpv5z','none'):
        L=[o for o in out if o[0].endswith(b) and o[4] and o[3] is not None]; 
        print(b,len(L),'room %:',' '.join('%s:%.3f%s'%(o[0][13:].replace('_O_R','@').replace('_'+b,''),100*(o[3]-o[4][0])/abs(o[3]),'' if o[2]=='True' else '*') for o in L))
