"""Mean-field start with stripes of any spacing for ttrain.py --onebody: start_spacing.py tables.npz out lx ly m V spacing"""
import pickle,sys,cbf,partial
src,_=cbf.load(sys.argv[1]); st,h=partial.build(src,int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[7]),1,float(sys.argv[5]),float(sys.argv[6]),-.2,-.2,"global"); st.save(sys.argv[2]+".npz",it=0)
import meanfield as mf; par=mf.parameters(h,st.geo); pickle.dump(par,open(sys.argv[2]+".h.pkl","wb")); print(st.N,len(par))
