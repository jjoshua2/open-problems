"""Move each trained 3D state to infinite size with the size formula and compare with modern bulk energies (Spink, Needs, Drummond 2013, twist-averaged DMC)."""
import sys
from mass import *
SP={1:(587800,10),5:(-75881,1),10:(-53511.6,.5),20:(-31768.6,.5)}
BF[10][54]=(-54389,2); BF[5][54]=(-78961,5); BF[1][54]=(530090,30); BF[10].pop(162,None); BF[20]={54:(-31998.4,.8),246:(-31749.9,1.2)}
L={1:(1.086,1.073),5:(1.179,1.058),10:(1.218,0.983),20:(1.22,0.95)}
for rs in(1,5,10,20):
    for nm,l in zip(('1998 factor','new factor'),L[rs]):
        v=[]
        for n in sorted(BF[rs]):
            x=(dT(n)-bulk(3,rs,0)[0]*rs*rs)*1e6/rs**2; v.append(BF[rs][n][0]-sm(3,'sc',n,0.0,rs)-l*x)
        print('rs',rs,nm,l,'bulk from',sorted(BF[rs]),np.round(v).astype(int),'spread %.0f'%np.std(v,ddof=1),'mean %.0f'%np.mean(v),'published',SP[rs])
