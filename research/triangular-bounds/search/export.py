import os,sys,json; src=open('tlow.py').read().split("if __name__")[0]; exec(src); from lt2 import *
name,four,mu,out=sys.argv[1],int(sys.argv[2]),sys.argv[3],sys.argv[4]; D=10**6; P=cluster(name); C=Dm(P,99,four)
w=exact(C,np.load(f'x_{name}_99_{four}{"_J0.125" if J2 else ""}.npz')['x'],D)
json.dump(dict(model='sum of S.S over neighbours'+(' + 1/8 sum of S.S over second neighbours' if J2 else '')+', spin 1/2, triangular lattice',J2='1/8' if J2 else '0',bound=mu,unit='per site',D=D,sites=P,weights=[[int(w[o])]+[list(map(int,p)) for p in C.orbs[o][0]] for o in range(C.no) if w[o]]),open(out,'w'),separators=(',',':')); print(os.path.getsize(out))
