import sys
from audit import *
from heg import hf
import numpy as np, pickle
def bulk(dim,rs,z):
    """bulk energy per electron, Ha: t+x+c. 3D: PW92 fit (Ceperley-Alder). 2D: Attaccalite et al. 2002."""
    if dim==3:
        t=0.3*(9*np.pi/4)**(2/3)/rs**2*((1+z)**(5/3)+(1-z)**(5/3))/2
        x=-3/(4*np.pi)*(9*np.pi/4)**(1/3)/rs*((1+z)**(4/3)+(1-z)**(4/3))/2
        def G(A,a1,b1,b2,b3,b4): 
            s=np.sqrt(rs); return -2*A*(1+a1*rs)*np.log(1+1/(2*A*(b1*s+b2*rs+b3*rs*s+b4*rs*rs)))
        e0=G(0.031091,0.21370,7.5957,3.5876,1.6382,0.49294)
        e1=G(0.015545,0.20548,14.1189,6.1977,3.3662,0.62517)
        ac=-G(0.016887,0.11125,10.357,3.6231,0.88026,0.49671)
        f=((1+z)**(4/3)+(1-z)**(4/3)-2)/(2**(4/3)-2); f2=8/(9*(2**(4/3)-2))
        c=e0+ac*f/f2*(1-z**4)+(e1-e0)*f*z**4
        return t,x,c
    t=(1+z*z)/2/rs**2
    x=-4*np.sqrt(2)/(3*np.pi)/rs*((1+z)**1.5+(1-z)**1.5)/2
    A=[-0.1925,0.117331,0.0234188];B=[0.0863136,-3.394e-2,-0.037093];C=[0.0572384,-7.66765e-3,0.0163618]
    E=[1.0022,0.4133,1.424301];F=[-0.02069,0,0];G_=[0.33997,6.68467e-2,0];H=[1.747e-2,7.799e-4,1.163099]
    D=[-A[i]*H[i] for i in range(3)]
    al=[A[i]+(B[i]*rs+C[i]*rs**2+D[i]*rs**3)*np.log(1+1/(E[i]*rs+F[i]*rs**1.5+G_[i]*rs**2+H[i]*rs**3)) for i in range(3)]
    beta=1.3386
    ex6=x-(1+3/8*z**2+3/128*z**4)*(-4*np.sqrt(2)/(3*np.pi)/rs)
    c=al[0]+al[1]*z**2+al[2]*z**4+(np.exp(-beta*rs)-1)*ex6
    return t,x,c
def table():
    T=[]
    for i,I in INF.items():
        r=byid[i][0]
        if r['model'] not in('HEG2D','HEG3D') or I['ub'] is None: continue
        p=r['params']; dim=2 if r['model']=='HEG2D' else 3
        if str(p.get('twist')) not in('Gamma','None'): continue
        rs=p['rs']; N=r['N']; E,s,src=best_point(i,1.0/N)
        try: T0,Vx,closed=hf(dim,r['lattice'],N,p['N_up'],p['N_dn'])
        except Exception as e: continue
        z=(p['N_up']-p['N_dn'])/N
        b=bulk(dim,rs,z)
        T.append(dict(id=i,dim=dim,lat=r['lattice'],N=N,nu=p['N_up'],nd=p['N_dn'],z=z,rs=rs,E=E*1e6,s=s*1e6,src=src,T0=T0,Vx=Vx,closed=closed,t=b[0]*rs**2,x=b[1]*rs,c=b[2]*1e6))
    return T
if __name__=='__main__':
    print('bulk checks 3D rs=1,z=0 c=%.5f (−0.0598)  2D rs=1 c=%.5f (−0.1099?) rs=10 %.5f'%(bulk(3,1,0)[2],bulk(2,1,0)[2],bulk(2,10,0)[2]))
    T=table(); pickle.dump(T,open('data/heg_table.pkl','wb')); print(len(T))
    import collections
    print(collections.Counter((t['dim'],t['lat'],t['N'],t['z']) for t in T))
