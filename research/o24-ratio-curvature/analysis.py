import numpy as np, json
# series: name, [(rs,M,seM,A,seA,I,seI)]  se=None unknown
series={
 "45P":[(15,-27.26,9.53,-38.88,8.48,92.73,4.13),(30,-18.14,1.71,-8.68,2.48,33.52,0.80),(35,-28.10,1.91,11.35,3.84,30.15,0.75)],
 "50B":[(15,-2.60,7.33,-74.57,7.97,90.43,2.82),(30,-10.51,1.91,-12.79,3.61,34.73,0.76)],
 "29P":[(20,5.44,4.33,-48.43,2.92,61.42,1.32),(40,-2.18,0.76,-16.22,1.28,23.17,0.31)],
 "13P-square":[(14,-23.61,None,-38.80,None,96.60,1.91),(22,-24.39,None,-10.14,None,52.58,0.84),(30,-16.94,None,-4.78,None,35.64,0.57),(42,-14.19,None,-0.02,None,22.21,0.36)],
 "13P-triangle":[(14,-48.02,None,-38.44,None,94.38,2.13),(22,-36.64,None,-4.43,None,54.01,0.83),(30,-23.66,None,2.95,None,35.25,0.57)],
}
out={}
for name,rows in series.items():
    x=np.log([r[0] for r in rows]); res={"rs":[r[0] for r in rows]}
    for idx,label in [(1,"M/I"),(3,"A/I")]:
        y=np.array([r[idx]/r[5] for r in rows])
        # delta-method SE ignoring covariance (upper-ish if cov positive? note)
        se=[]
        for r in rows:
            if r[idx+1] is None: se.append(None)
            else: se.append(abs(y[len(se)])*np.hypot(r[idx+1]/r[idx] if r[idx]!=0 else 0, r[6]/r[5]))
        res[label]={"ratio":y.tolist(),"se_indep":se}
        if len(rows)>=3:
            # quadratic coeff (second derivative/2) exact interp / LS
            c=np.polyfit(x,y,2); res[label]["quad_coeff"]=float(c[0]); res[label]["second_deriv"]=float(2*c[0])
            # slopes between consecutive
            res[label]["segment_slopes"]=[float((y[i+1]-y[i])/(x[i+1]-x[i])) for i in range(len(y)-1)]
            # linear fit residuals
            cl=np.polyfit(x,y,1); res[label]["linear_resid"]=(y-np.polyval(cl,x)).tolist()
    out[name]=res
    print(name, json.dumps(res,indent=1))
json.dump(out,open("/home/hatch/workspace/qmbl-o24-ratio-curvature/results.json","w"),indent=1)
