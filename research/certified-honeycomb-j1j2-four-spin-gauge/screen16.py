import sys
s=open('qmbl_honeycomb_tdl/screen.py').read()
s=s[:s.index("if __name__")] if "if __name__" in s else s
s=s.replace(" json.dump(dict(name=name,J=J,weights=r.x.tolist(),orbits=[(t,o) for t,o in orbs],pts=pts,value=-r.fun),open(f'{name}_{J}.json','w'))"," print('RESULTJSON',json.dumps(dict(name=name,J=J,weights=r.x.tolist(),orbits=[(t,o) for t,o in orbs],pts=pts,value=-r.fun)),flush=True)")
exec(s)
def shape(name):
 ring=[(0,0,0),(0,0,1),(1,0,0),(1,-1,1),(1,-1,0),(0,-1,1)]
 faces=[{(x+i,y+j,s)for i,j,s in ring}for x,y in product(range(-2,3),repeat=2)]
 tri=[f for f in faces if (0,0,0)in f];pts=set.union(*tri)
 outer={a for a in product(range(-3,4),range(-3,4),range(2))if a not in pts and any(nn(a,b)for b in pts)}
 pts|={a for a in outer if (3*a[0]+a[2])**2+(3*a[1]+a[2])**2+(3*a[0]+a[2])*(3*a[1]+a[2])==27}
 assert len(pts)==16
 return sorted(pts)
for g in (.25,.3):opt('threeface16',g)
