"""Normalization, off-diagonal sign, crossing magnetization, malformed tiling."""
from verify import check, contract, F

blocks=[['v',[0,1]],['v',[2,3]]]
edges=[(0,1),(1,2),(2,3),(0,3)]
for v,raw in [([0,1],-4),([-1,1],-6),([1,1],2),([-1,3],-2-4*F(3,5)-2*F(4,5)**2)]:
    check(contract({'v':v},blocks,4,edges)==raw)
for v,b in [([0,0],blocks),([0,1],blocks[:1]),([0,1],blocks[::-1]+blocks)]:
    try: contract({'v':v},b,4,edges)
    except ValueError: pass
    else: raise ValueError('invalid control admitted')
print('PASS 4 exact four-cycle cases and 3 malformed witnesses')
