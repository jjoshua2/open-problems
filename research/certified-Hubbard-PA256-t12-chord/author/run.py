from fractions import Fraction as F
import hashlib, json, math, os, resource, sys
from pathlib import Path
import numpy as np
P=Path('.')
pins={
'source.json':'07bb48778178f2e98e6655c3d8d95fc8163dd750',
'n7_U8_tm03.npz':'420e5dc07e392ed6cca5f04ff075c44f2a036b47',
'n7_U8_tm03.json':'a4ee46e32324346f4b3dcbd2798f11acb5aae225',
'n9_U8_tm02.npz':'588e6d3b31c6908addf944ef4902cef50cfd6e32',
'n9_U8_tm02.json':'c3d0f292d78a4094e00fd51f85da68a562bc0503',
'archive-breaker-checked.txt':'86dbd8bdf336cd82f227e82c10f7359a3fb0bc48',
'archive-breaker-README.md':'881e790ca19188f6db08c00685e3995dc610876d',
'archive-proof.py':'e20ccc37d4a5d2aadb1fdd253791c5c03126efc6',
'archive-floors.py':'2cb984fe47f88242856a7d9cbc984f51926c1eda',
'archive-shapes.py':'505a5c0a971a5fa8f5188e22cedaa73affd90381',
'archive-cellproof.py':'c10bf1772164537bbf37121be810e88fce718e45'}
def git_hash(data):return hashlib.sha1(f'blob {len(data)}\0'.encode()+data).hexdigest()
def sha(data):return hashlib.sha256(data).hexdigest()
def require(c,e):
    if not c:raise ValueError(e)
def f64(x):
    require(type(x) is float and math.isfinite(x),'invalid float')
    return F.from_float(x)
def outward(x):
    f64(x)
    return (f64(math.nextafter(x,-math.inf)),f64(math.nextafter(x,math.inf)))
def intersect(a,b):
    r=max(a[0],b[0]),min(a[1],b[1]);require(r[0]<=r[1],'empty interval');return r
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def mul(a,b):
    c=[x*y for x in a for y in b]; return (min(c),max(c))
def sub(a,b):return add(a,(-b[1],-b[0]))
D=1<<80
def sqrt_iv(r):
    require(r[0]>=0 and r[0]<=r[1],'sqrt range')
    a,b=(x*D*D for x in r)
    l=math.isqrt(a.numerator//a.denominator)
    h=math.isqrt(b.numerator//b.denominator)
    if h*h<b:h+=1
    require(l*l<=a<(l+1)*(l+1) and (h-1)*(h-1)<b<=h*h,'sqrt rounding')
    return F(l,D),F(h,D)
def tick(x):return F(x.numerator*10**6//x.denominator,10**6)
def rec(obj):
    if isinstance(obj,F):return str(obj)
    if isinstance(obj,dict):return {k:rec(v) for k,v in obj.items()}
    if isinstance(obj,(tuple,list)):return [rec(v) for v in obj]
    return obj
def write(name,obj):P.joinpath(name).write_text(json.dumps(rec(obj),indent=2,sort_keys=True)+'\n')
def board():
    edges={}
    signed=[]
    for x in range(16):
      for y in range(16):
        for dx,dy in [(1,0),(0,1),(1,1),(1,-1)]:
          u=(x,y);v=((x+dx)%16,(y+dy)%16)
          wrap=(y+dy-v[1])//16
          sign=(-1 if wrap else 1);label='nn' if dx==0 or dy==0 else 'nnn'
          key=tuple(sorted([u,v]))
          require(u!=v and key not in edges,'duplicate bond')
          edges[key]=(label,sign)
          signed.extend([(u,v,dx,dy,label,sign),(v,u,-dx,-dy,label,sign)])
    second={}
    pts=[(x,y) for x in range(16) for y in range(16)]
    for i,u in enumerate(pts):
      for v in pts[i+1:]:
        ax,ay=abs(u[0]-v[0]),abs(u[1]-v[1])
        rx,ry=min(ax,16-ax),min(ay,16-ay)
        if (rx,ry) in [(0,1),(1,0),(1,1)]:
          second[u,v]=('nnn' if rx==ry==1 else 'nn',-1 if ay==15 else 1)
    require(edges==second,'graph generator mismatch')
    counts={f'{label}_{sign}':sum(g==(label,sign) for g in edges.values()) for label in ['nn','nnn'] for sign in [-1,1]}
    require(counts=={'nn_-1':16,'nn_1':496,'nnn_-1':32,'nnn_1':480},'edge counts')
    for u in pts:
      for label in ['nn','nnn']:
        require(sum(u in pair and v[0]==label for pair,v in edges.items())==4,'degree')
    phase=0
    for u,v,dx,dy,label,s in signed:
      for j in range(16):
        for k in range(16):
          # exp(i*pi/16*((2j)*dx+(2k+1)*dy)); sign times wrapped ratio must match.
          delta=(2*j)*(v[0]-u[0]-dx)+(2*k+1)*(v[1]-u[1]-dy)+(16 if s<0 else 0)
          require(delta%32==0,'wrong momentum sign')
          phase+=1
    write('graph.json',{'counts':counts,'phase_checks':phase,'edges':[[list(u),list(v),label,s] for (u,v),(label,s) in sorted(edges.items())]})
    return counts,phase
def free_control():
    c4=sqrt_iv((F(1,2),F(1,2)))
    half=(F(1,2),F(1,2));one=(F(1),F(1))
    c2=sqrt_iv(mul(add(one,c4),half)); c1=sqrt_iv(mul(add(one,c2),half))
    c=[one,c1]
    for i in range(1,16):
      c.append(intersect(sub(mul((F(2),F(2)),mul(c1,c[i])),c[i-1]),(F(-1),F(1))))
    require(c[0]==one and c[8][0]<=0<=c[8][1] and c[16][0]<=-1<=c[16][1],'cos anchors')
    for i in range(17):
      intersect(c[i],(-c[16-i][1],-c[16-i][0]))
    def cos(m):
      m=m%32;return c[min(m,32-m)]
    modes=[]
    for j in range(16):
      for k in range(16):
        x=cos(2*j);y=cos(2*k+1)
        e=add(mul((F(-2),F(-2)),add(x,y)),mul(x,y))
        modes.append({'j':j,'k':k,'e':e})
    lo=2*sum(sorted(m['e'][0] for m in modes)[:107])/256
    hi=2*sum(sorted(m['e'][1] for m in modes)[:107])/256
    require(F(0)<=hi-lo<F(1,10**12),'control width')
    write('free.json',{'cosine':c,'modes':modes,'per_site':[lo,hi],'total':[256*lo,256*hi],'formula':'-2(cx+cy)+cx*cy','method':'exact dyadic interval sqrt and Chebyshev; 107 modes per spin'})
    return lo,hi
def donor(name,tp,box,nrows,nz):
    d=np.load(name+'.npz',allow_pickle=False)
    require(set(d.files)=={'q','z','lam','rows','scale'},'NPZ keys')
    q=json.loads(str(d['q']))
    require(q.get('U')==8 and type(q.get('U')) is int and q.get('tp')==tp and q.get('density')==.875 and not q.get('side') and not q.get('numbers'),'q mismatch')
    require(max(q['odd']+q['even'])==box and q['only']==['h','h+'] and box<=16,'generic scope')
    z,lam,rows,scale=(d[k] for k in ('z','lam','rows','scale'))
    require(z.shape==(nz,) and lam.shape==(nrows,) and rows.shape==(nrows,) and scale.shape==(424,),'NPZ sizes')
    require(all(x.dtype==np.float64 and np.isfinite(x).all() for x in (z,lam,scale)) and (scale>0).all(),'invalid finite scales')
    require(rows.dtype.kind in 'iu' and rows[0]==0 and (np.diff(rows.astype(np.int64))>0).all() and (rows==0).sum()==1,'density row')
    m=json.loads(P.joinpath(name+'.json').read_text())
    require(m['U']==8 and m['tp']==tp and m['density']==.875 and m['box']==box and 'cell' not in m and '16x16A' in m['lost'],'floor scope')
    require(f64(m['mu'])==f64(float(lam[0])),'mu mismatch')
    receipt=[line for line in P.joinpath('archive-breaker-checked.txt').read_text().splitlines() if line.startswith(name+' ')]
    require(len(receipt)==1 and 'constant' in receipt[0] and 'largest' in receipt[0],'missing identity receipt')
    vb=outward(m['value']); mb=outward(m['mu']); lb=outward(m['lost']['16x16A'])
    require(lb[0]>=0,'negative loss')
    den=F(107,128)-F(7,8); slope=min(m*den for m in mb)
    guard=F(1,10**13)*max(map(abs,mb)); roundguard=F(1,10**12); coeffguard=F(1,10**12)
    t=f64(tp); dec=F(str(tp)); require(4*abs(t-dec)<coeffguard,'parameter guard')
    lower=vb[0]+slope-lb[1]-guard-roundguard-coeffguard
    return {'name':name,'q':q,'rows':rows.tolist(),'z_count':int(z.size),'scale_count':int(scale.size),'tp_literal':t,'tp_decimal':dec,'value_bounds':vb,'mu_bounds':mb,'loss_bounds':lb,'density_difference':den,'slope_term':slope,'slope_guard':guard,'round_guard':roundguard,'coefficient_guard':coeffguard,'lower_per_site':lower,'identity':receipt[0]}
def main():
    require(len(os.sched_getaffinity(0))==1,'CPU affinity')
    require(resource.getrlimit(resource.RLIMIT_AS)[0]<=256*1024**2,'memory cap')
    for k,h in pins.items():require(git_hash(P.joinpath(k).read_bytes())==h,'Git mismatch '+k)
    s=json.loads(P.joinpath('source.json').read_text())
    require({k:s[k] for k in ('model','lattice','n_sites','boundary','params','instance_id')}=={'model':'Hubbard','lattice':'square','n_sites':256,'boundary':'PA','params':{'Nf':107,'U':8,'t1':1,'t2':-.25},'instance_id':'Hubbard/square_256_PA_107_8_t12'},'wrong source')
    require(any('t2 = -0.25 puts +0.25' in c.get('conversion','') for c in s['corrections']),'source sign mismatch')
    # Guard arithmetic without target data.
    require(tick(F(-1,7))==F(-142858,10**6),'negative outward rounding')
    require(sqrt_iv((F(1,2),F(1,2)))[0]**2<=F(1,2)<=sqrt_iv((F(1,2),F(1,2)))[1]**2,'sqrt guard')
    for a in [float('inf'),float('nan'),True,1]:
      try:outward(a)
      except ValueError:pass
      else:raise ValueError('malformed floats accepted')
    counts,phase=board();lo,hi=free_control()
    a=donor('n7_U8_tm03',-.3,7,58,700082)
    b=donor('n9_U8_tm02',-.2,9,73,1294394)
    t=F(-1,4);wa=(b['tp_literal']-t)/(b['tp_literal']-a['tp_literal']);wb=1-wa
    require(0<wa<1 and 0<wb<1 and wa*a['tp_literal']+wb*b['tp_literal']==t,'exact weight')
    raw=wa*a['lower_per_site']+wb*b['lower_per_site'];lower=tick(raw)
    require(0<=raw-lower<F(1,10**6),'floor rounding')
    # Material compared against stronger upper endpoint of *free-only* control.
    gain=lower-hi; verdict='PASS' if gain>=F(1,20) else 'NONWIN'
    write('result.json',{'scope':'literal PA256 Hubbard U8 t1=1 t2=-1/4 fixed107+107; inherited bounded-rounding donor proof, exact downstream arithmetic, no rigorous upper or historical sampled claim','donors':[a,b],'weights':[wa,wb],'raw_lower_per_site':raw,'lower_per_site':lower,'lower_total':256*lower,'free_control_per_site':[lo,hi],'conservative_gain_per_site':gain,'gain_vs_free_lower':lower-lo,'material_gate':F(1,20),'verdict':verdict,'geometry':counts,'phase_checks':phase,'guard':'PASS','git_pins':pins})
    print('verdict',verdict,'lower/site',lower,'total',256*lower,'free interval',float(lo),float(hi),'gain minimum',float(gain),'phase',phase)
if __name__=='__main__':main()
