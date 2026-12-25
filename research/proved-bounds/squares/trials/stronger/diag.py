import sys,pickle,numpy as np,build
o=eval(sys.argv[3]); E=float(sys.argv[4]) if len(sys.argv)>4 else None
P=build.problem(6,sys.argv[2],log=lambda *a,**k:None,**o)
y=pickle.load(open("runs/%s.pkl"%sys.argv[1],"rb"))["y"]; print("energy",P.c@y)
F=build.Forms(P)
t,r,n=build.spin_zero_rows(P); M,g=F.matrix(t,r); v=M@y
print("spin zero rows known",len(g),"of",r); print([(n[i],round(v[i],4)) for i in g][:40])
t,r,n=build.energy_rows(P,E=P.c@y); M,g=F.matrix(t,r); v=M@y
print("energy rows",len(g),"of",r); print([(n[i],round(v[i],5)) for i in g])
