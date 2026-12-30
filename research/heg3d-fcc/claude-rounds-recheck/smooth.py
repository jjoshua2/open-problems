import numpy as np
pub={30:(-22651.98,.6),40:(-17630.07,.46),50:(-14457.01,.33),60:(-12267.96,.23),70:(-10662.46,.18),80:(-9435.17,.16)}
plain={30:-22622.37,40:-17605.7,50:-14435.65,60:-12247.3,70:-10644.3,80:-9418.02}
def pred(D,R,pw):
    r=np.array(R,float); A=np.array([r**-q for q in pw]).T; s=np.array([D[k][1] for k in R]); y=np.array([D[k][0] for k in R]); b=np.array([40.**-q for q in pw]); W=A/s[:,None]; C=np.linalg.inv(W.T@W); return b@C@W.T@(y/s),(b@C@b)**.5
R=[30,50,60,70,80]
for pw in ((1,1.5,2),(1,1.5,2,2.5)): print('rounds, powers',pw,'predicted at 40: %.2f +- %.2f'%pred(pub,R,pw))
for pw in ((1,1.5,2),(1,1.5,2,2.5)): print('plain, powers',pw,'predicted at 40: %.2f +- %.2f (ours -17605.7)'%pred({k:(v,.3) for k,v in plain.items()},R,pw))
print('gain over plain',{k:round(pub[k][0]-plain[k],1) for k in pub})
