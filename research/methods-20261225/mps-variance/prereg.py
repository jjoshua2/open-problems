from power import two,rd,P
for n,f in(('t-J 4x8',['ramp_4x8.log','ramp_4x8b.log']),('t-J 6x6, 4 holes',['r_6x6.log']),('Hubbard 3x4 U=8 5+5',['tp2.log'])):
    R=rd(f)
    for a,b in list(zip(R,R[1:]))[-2:]: print(f"{n}: states {a[0]},{b[0]}  E {b[1]:.5f}  linear {two((a[2],b[2]),(a[1],b[1]),1):.5f}  p=1.18 {two((a[2],b[2]),(a[1],b[1]),P):.5f}")
