"""Matched 1000-step ext28 warm continuation without new axial pairs."""
import warm_solve as w
import json,time
R=w.orig.Relaxation(8,8.,56,w.operator_extra(8,'ext28'));w.guard();w.log('control dimensions',R.mx,R.nz,len(R.f),R.no)
S=w.orig.Solver(R);w.guard();w.log('control solver built')
state,X,F=w.state_init(S);rows=[(0,w.certify(S,X,F,'control0'))]
for count in (500,500):
 state=w.advance(S,count,state)
 it,rho,Z,Y,FZ,FY=state
 v=w.certify(S,-rho*Y,[-rho*S.gam*y for y in FY],'control'+str(it));rows.append((it,v))
 (w.P/'control_screen.json').write_text(json.dumps(dict(rows=rows,elapsed=time.time()-w.START,rss_kib=w.rss(),no=R.no,nz=R.nz,neq=len(R.f)),indent=2))
