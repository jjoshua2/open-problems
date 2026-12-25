import sys; sys.path.insert(0,'.'); sys.path.insert(0,'/home/user/lq/q15')
from train import *
import qstate, jax, jax.numpy as jnp
from state import radial
s,i,p=load(sys.argv[1]); E=Engine(i,p); x=s['x'][:24]; q=dict(np.load(sys.argv[2])); f=jax.jit(qstate.build(i)); n=E.n
z=lambda d,*k:{**d,**{a:0*np.asarray(d[a]) for a in k}}
full=np.array(f(q,x)[1]); mine=E.run(p,x)[0]; print('all', (full-mine).std())
p1=dict(p); q0=z(q,'eta_same','eta_opp','T'); p0=z(p,'e0','V0'); a=np.array(f(q0,x)[1]); b=E.run(p0,x)[0]; print('Jastrow+free det',(a-b).std())
q1=z(q,'eta_same','eta_opp'); p1=z(p,'e0'); print('T part',(np.array(f(q1,x)[1])-a).std(),((np.array(f(q1,x)[1])-a)-(E.run(p1,x)[0]-b)).std())
q1=z(q,'T'); p1=z(p,'V0'); print('backflow part',(np.array(f(q1,x)[1])-a).std(),((np.array(f(q1,x)[1])-a)-(E.run(p1,x)[0]-b)).std())
q1=z(q0,'ps'); p1=z(p0,'cs'); print('ps',(np.array(f(q1,x)[1])-a).std(),((np.array(f(q1,x)[1])-a)-(E.run(p1,x)[0]-b)).std()); q1=z(q0,'pc'); p1=z(p0,'c'); print('pc',(np.array(f(q1,x)[1])-a).std(),(E.run(p1,x)[0]-b).std())
