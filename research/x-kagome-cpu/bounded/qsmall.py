import numpy as np, pair, json
sc=json.load(open('scan8.json'))
c=pair.dirac(8,8)
x=np.load('../prior/second/start8.npy')
for q in (sc['q'], 1e-8):
    tw=np.array([0.3, sc['m'], q, 2.0])
    y,o,a,xs=c.run(x.copy(), tw, 11, 20, 30, 2, 1, mode=1)
    e=o[...,3]/c.N
    m,s=pair.mean_se(e)
    print('q',q,'E/N',m,s)
