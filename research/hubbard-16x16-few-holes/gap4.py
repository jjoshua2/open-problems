import cells as J
for lam in (8,):
    r=J.Ref(lam)
    for c in ((8,16,58),(8,16,59),(8,16,60),(6,16,45),(12,16,88),(12,16,90),(10,16,74),(10,16,75),(6,32,88),(6,32,90),(16,16,118),(16,16,120)): print(lam,c,'holes',round(1-2*c[2]/c[0]/c[1],4),'gap',round(J.Cell(r,*c).gap,3),flush=True)
