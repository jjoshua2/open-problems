# Candidate-free magnetic quotient structural enumeration only.
def q(x,y):return min((x%6,y%6),((x+3)%6,(y+3)%6))
P={q(x,y) for x in range(6) for y in range(6)}
assert len(P)==18
counts=[]
while P:
 x,y=min(P)
 O={q(a*s,b*t) for a,b in [(x,y),(y,x)] for s in [-1,1] for t in [-1,1]}
 assert O<=P
 counts.append(len(O)); print((x,y),len(O),sorted(O)); P-=O
assert counts==[1,4,4,1,4,4]
