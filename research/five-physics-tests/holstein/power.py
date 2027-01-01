"""Rigorous binary powering of the three-block energy transfer. Run in holstein/."""
import numpy as np,sys
sys.argv=['exact.py','trial6.json']
from exact import E,F,H,k
d=len(E);z=E*0
# stacked (norm, sixteen times energy insertion, preceding norm amplified by b)
b=2**55
A=np.block([[b*E,z,z],[b*F,b*E,H],[b*b*np.eye(d,dtype=object),z,z]])
assert all(type(x) is int for x in A.flat)
# Drop a common positive scale. At each squaring, radius bounds all three error products.
lo=hi=A
for i in range(1,16):
    mid=(lo+hi)//2;rad=hi-mid
    m=mid@mid;s=abs(mid)@rad+rad@abs(mid)+rad@rad
    shift=max(0,max(abs(m).flat).bit_length()-280)
    lo=(m-s)//(1<<shift);hi=-((-m-s)//(1<<shift))
    assert np.all(hi>=lo)
    if i>=10:
        L=2**i;assert lo[k,k]>0 and hi[d+k,k]<0
        l=lo[d+k,k]*10**12//(16*L*lo[k,k])
        h=-((-hi[d+k,k]*10**12)//(16*L*hi[k,k]))
        print("power",L,l,h)
        assert h-l<=1
assert (l,h)==(-1411360706152,-1411360706151)
