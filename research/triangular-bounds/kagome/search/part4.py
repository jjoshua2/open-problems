# ---------- numbers ----------
TEMP=@@TEMP@@/2**20          # any positive number gives a valid bound
BETA_X,STEP_X=@@BX@@; BETA_L,STEP_L=@@BL@@
# X_0 and X_1 over T
DATA_X=[@@DX@@]
# a rough approximation of the average of L by operators on two regions of 12 sites, even under the mirror: the starting point of the iteration
STARTS=[[SITES[i] for i in r] for r in ((0,1,2,3,4,5,6,7,12,13,14,15),(0,1,2,3,4,5,8,9,10,11,12,13))]
DATA_L=[@@DL@@]
def main():
    global SECTORS
    assert geometry_ok(); SECTORS={S:sectors(S) for S in paths(N).dim}
    X=[{S:TEMP*x for S,x in unpack(R,classes(R,c,BETA_X,5+j),True,STEP_X*numbers(d)).items()} for j,((R,_),c,d) in enumerate(zip(OVERLAPS,CLASSES,DATA_X))]; say('operators X read')
    A0,err=exponent(X,TEMP); say('operator K'); start=[unpack(R,classes(R,[parity(1,mirror),parity(-1,mirror)],BETA_L,20+j),False,STEP_L*numbers(d)) for j,(R,d) in enumerate(zip(STARTS,DATA_L))]
    A={S:[a+sum(b) for a,*b in zip(A0[S],*(on_cluster(R,x,S) for R,x in zip(STARTS,start)))] for S in A0}; L=improve(A0,TEMP,None,SINGLE,f32,A); L=improve(A0,TEMP,L,DOUBLE,np.float64)
    ev={q:np.linalg.eigh(x) for q,x in L.items()}; lo=certify(A0,err,TEMP,{q:w for q,(w,_) in ev.items()},{q:V for q,(_,V) in ev.items()}); lo=Fraction(math.floor(Fraction(lo)*10**7),10**7); say('proved: energy per site at least',float(lo))
    # upper end: nearest-neighbour singlets on a dimer covering, -3/4 for every two sites
    print(json.dumps({'interval':[str(lo),str(Fraction(-3,8))]}))
@@PLAN@@
if __name__=='__main__': main()
