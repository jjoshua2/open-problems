from math import pi, cos
def kappa(L,bc):
    if bc=='P':
        a=[2*pi*i/L for i in range(L)]
    else:
        a=[pi*(i+1)/(L+1) for i in range(L)]
    return 4*sum(sorted((cos(x) for x in a), reverse=True)[:L//2])/L

target=4/pi
for L in [4,6,8,10,14,20,40,80,200,400]:
    if L%2: continue
    print(L, 'O', kappa(L,'O'), 'P', kappa(L,'P'), '4/pi', target)
