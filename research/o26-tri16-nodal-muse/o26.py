import itertools, json, math
from collections import Counter, defaultdict
# reciprocal lattice coords (i,j), norm2=i^2+ij+j^2 (units)
pts=[]
for i in range(-4,5):
 for j in range(-4,5):
  pts.append((i*i+i*j+j*j,i,j))
shells=defaultdict(list)
for m,i,j in pts: shells[m].append((i,j))
cum=0; shell_info=[]
for m in sorted(shells):
 if cum>25: break
 cum+=len(shells[m]); shell_info.append((m,len(shells[m]),cum,shells[m]))
print(shell_info)
partial=shells[4]
print('partial m=4',partial)
# C6 rotation in (i,j) basis for triangular reciprocal: (i,j)->(-j,i+j) ? check norm preserved
def rot(p):
 i,j=p; return (-j,i+j)
assert all(rot(p)[0]**2+rot(p)[0]*rot(p)[1]+rot(p)[1]**2==4 for p in partial)
choices=list(itertools.combinations(partial,3))
def orbit(c):
 s=set(); x=tuple(sorted(c))
 for _ in range(6):
  s.add(x); x=tuple(sorted(rot(p) for p in x))
 return frozenset(s)
orbits={orbit(c) for c in choices}
print('choices',len(choices),'C6 orbits',[len(o) for o in orbits])
for o in orbits:
 ex=sorted(o)[0]; print('orbit ex',ex,'size',len(o),'momenta',[tuple(sum(p[k] for p in c) for k in range(2)) for c in sorted(o)])
# momentum distribution
print('momentum counts',Counter(tuple(sum(p[k] for p in c) for k in range(2)) for c in choices))
# twist scan: k=(i+tx,j+ty), norm quadratic form; gap between 16th and 17th, degeneracy margin
best=[]
for a in range(101):
 for b in range(101):
  tx,ty=a/100,b/100
  vals=sorted((i+tx)**2+(i+tx)*(j+ty)+(j+ty)**2 for i in range(-4,5) for j in range(-4,5))
  best.append((vals[16]-vals[15],tx,ty,vals[15],vals[16]))
best.sort(reverse=True)
print('best twist gaps',best[:10])
# Gamma gap zero: vals
vals=sorted(m for m,_,_ in pts); print('gamma 13-19th',vals[12:20])

# sign of orbital permutation under 60-degree rotation, orbitals ordered by (m, angle index)
def angle_key(p):
    # cartesian reciprocal coords: i*b1+j*b2, b1=(1,-1/sqrt3), b2=(0,2/sqrt3) up to scale
    x=p[0]; y=(-p[0]+2*p[1])/math.sqrt(3)
    return math.atan2(y,x)
closed=[p for m in (0,1,3) for p in sorted(shells[m],key=angle_key)]
for name,part in [('A',[(-2,0),(0,2),(2,-2)]),('B',[(-2,2),(0,-2),(2,0)])]:
    orbs=closed+sorted(part,key=angle_key)
    image=[rot(p) for p in orbs]
    print(name,'orbs',orbs,'image set eq other',set(image)==set(closed+sorted([(-2,2),(0,-2),(2,0)] if name=='A' else [(-2,0),(0,2),(2,-2)],key=angle_key)))
