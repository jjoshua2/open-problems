import sys; from hub import *; import hub
def cluster(Lx,Ly,px,py,order='n',t=-1.):
    """rings along x; ordering inside a ring: natural or folded"""
    o=list(range(Lx)) if order=='n' else [x for a in range((Lx+1)//2) for x in ((a,Lx-1-a) if a!=Lx-1-a else (a,))]
    pos={}
    for y in range(Ly):
        for i,x in enumerate(o): pos[x,y]=y*Lx+i
    h={}
    for y in range(Ly):
        for x in range(Lx):
            for (a,b,p) in ((x+1,y,px),(x,y+1,py)):
                if (a>=Lx or b>=Ly) and not p: continue
                i,j=pos[x,y],pos[a%Lx,b%Ly]
                if i!=j: h[min(i,j),max(i,j)]=h.get((min(i,j),max(i,j)),0)+t
    return h,pos
if __name__=='__main__':
    kind,order,seed,tmax=sys.argv[1],sys.argv[2],int(sys.argv[3]),float(sys.argv[4])
    Ds=[int(x) for x in sys.argv[5].split(',')]
    Lx,Ly,px,py,N={'cyl':(8,8,1,0,56),'tor':(8,8,1,1,56),'st4':(8,4,1,0,28),'st4y':(4,8,0,1,28)}[kind]
    h,pos=cluster(Lx,Ly,px,py,order); n=Lx*Ly
    if kind=='st4y':      # fold the long periodic direction
        f=[0,7,1,6,2,5,3,4]; rk={y:i for i,y in enumerate(f)}; m={pos[x,y]:rk[y]*Lx+x for x,y in pos}; h={(min(m[i],m[j]),max(m[i],m[j])):t for (i,j),t in h.items()}
    H=Model(n,h,8.); s=State(H,N,seed=seed,m=1,wN=2,Jmax=2); t0=time.time(); last=0
    for D in Ds:
        for it in range(20):
            t=time.time(); E=s.sweep(D,max(8,D//8),3); dt=time.time()-t
            print(kind,order,seed,'D',D,'it',it,'E/n %.6f'%(E/n),'mid',s.dims(n//2),'trunc %.1e'%s.maxerr,'sweep %.1fs total %.0fs'%(dt,time.time()-t0),flush=True)
            if abs(E-last)/n<(3e-4 if D<200 else 5e-4) and it>=1 or time.time()-t0>tmax: last=E; break
            last=E
        if time.time()-t0>tmax: break
