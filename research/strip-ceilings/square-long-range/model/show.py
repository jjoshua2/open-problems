from scan2 import *
H=6; e,p,_=run2(H,mask(H,3,4),mask(H,1,0)); torch.set_printoptions(precision=4,linewidth=160,sci_mode=False)
for d in range(5): print('dx',d,'A row from seam (down) vs B row from seam (across)'); print(p[0][0,d].flip(0)[:3,:3])
print('outer',p[1][0,0].flip(0)[0,0])
