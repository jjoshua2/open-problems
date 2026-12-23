"""O-22: spin-resolved conditional pair response for M,A costs (research only).
Screened oscillator (vertex closure) reproduced in continuum; correction split
by pair channel: w_like=(1+z^2)/2, w_unlike=(1-z^2)/2.
dM = I*w_unlike*m_u, dA = I*(w_like*a_l + w_unlike*a_u), coefficients in eighths
at rs=22, scaling (rs/22)^2 (fixed by 37P rs10 dA)."""
import numpy as np, json
from osc import predict
cells=[('45P22',22,1,-43.44,2.89,9.09,4.58,54.38,1.04),
       ('50B22',22,0,-5.94,2.21,-35.01,2.78,52.12,0.94),
       ('37P10',10,1,-104.20,12.67,-50.23,6.13,154.14,3.49)]
def corr(r,z,I):
    s=(r/22)**2; wl=(1+z*z)/2; wu=(1-z*z)/2
    return I*wu*1.25*s, I*(wl*1.75+wu*0.25)*s
out={}
for name,r,z,M,sM,A,sA,I,sI in cells:
    p=predict(r,z,'vertex'); dM,dA=corr(r,z,p[2])
    pred=[p[0]+dM,p[1]+dA,p[2]]
    out[name]=dict(osc=p.round(2).tolist(),pred=np.round(pred,2).tolist(),
        meas=[M,A,I],se=[sM,sA,sI],
        z_M=round((pred[0]-M)/sM,2),z_A=round((pred[1]-A)/sA,2))
    print(name,'osc',np.round(p,1),'pred',np.round(pred,1),'meas',[M,A,I],'z',out[name]['z_M'],out[name]['z_A'])
# spin sweep tension rs22 zeta 0->24/26
I=54.0; dw=(1-(24/26)**2)/2-0.5
print('sweep pred dM %.1f (meas -35.11+-3.85) dA %.1f (meas +20.90+-4.26)'%(I*dw*1.25, I*(-dw)*(1.75-0.25)))
# locked predictions spectral corners
for r in (15,30,40):
    for z in (0,1):
        p=predict(r,z,'vertex'); dM,dA=corr(r,z,p[2])
        print(f'LOCK rs{r} zeta{z}: M {p[0]+dM:.1f} A {p[1]+dA:.1f} I {p[2]:.1f}')
json.dump(out,open('results.json','w'),indent=1)
