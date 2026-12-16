# SPDX-License-Identifier: Apache-2.0
from residual_edge import *
def more():
    return dict(t19r30=plan(19,1,30,1792300),s21=plan(21,0,22,1792400))
def vsbase(name):
    n,tri,r,_=fetch(name)
    a=dict(np.load(folder/(name+'_shell.npz')))
    b=options(n,tri,r)['raised']
    z=np.load(root/(name+'_arms.npz'))['s8_8']
    v=cost(z,a['f'],a['s8_8'],a['h8'],b)
    p=json.loads((folder/(name+'_edgepress.json')).read_text())
    return compare([z,v],{0:1,1:-1},safety(name)['ok'] and p['raised']<0 and read(name+'_checks')['pressure']['s8_8']<0)
if __name__=='__main__':save(root/'fifth.json',more())
