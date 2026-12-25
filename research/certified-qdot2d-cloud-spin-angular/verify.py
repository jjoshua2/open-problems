
import json,sys,math
from fractions import Fraction as F
from math import isqrt
import hashlib
from pathlib import Path
payload=json.load(sys.stdin,parse_float=F) if len(sys.argv)==1 else json.loads(Path(sys.argv[1]).read_text(),parse_float=F)
D,AUX=payload['targets'],payload['auxiliary']
assert len(D)==20 and len(AUX)==30
sources={x['id']:x for x in payload['sources']}
assert set(sources)=={x['id'] for x in AUX}
for id,x in sources.items():
    assert x['sha']==x['live'] and len(x['sha'])==40
    j={'params':x['params']}
    if len(sys.argv)>2:
        path=Path(sys.argv[2])/(id+'.json')
        raw=path.read_bytes()
        assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\x00'+raw).hexdigest()==x['sha']
        z=json.loads(raw,parse_float=F)
        assert z['instance_id']==id and z['boundary']=='O' and z['model']=='QDot2D' and z['params']==x['params']
    # ID suffix uses O, so parse via split before frequency
    tag=id.split('/')[1].split('_')
    N,A,B=int(tag[1]),int(tag[3]),int(tag[4])
    assert N==A+B and j['params']['N_up']==A and j['params']['N_dn']==B
    exact=F(j['params']['omega'])
    stored=F(tag[5][1:])
    assert exact==stored or (stored==F('0.0277778') and exact<stored and F(1,36)<stored)
for d in D:
    assert d['id'] in sources and d['n']==d['a']+d['b']
    assert any(x['id']==d['id'] and x['l']==d['l'] for x in AUX)
def sqlo(x,Q=10**12):
    assert x>=0
    return F(isqrt(x.numerator*Q*Q//x.denominator),Q)
def squp(x,Q=10**12): return sqlo(x,Q)+F(1,Q)
def shell(n):
    s=k=0
    while n:
        p=min(n,k+1); s+=p*(k+1); n-=p;k+=1
    return s
def fmt(x): return format(float(x),'.9g')
def calc(d):
    N,a,b=d['n'],d['a'],d['b']; w,L,U=map(F,[d['w'],d['l'],d['u']]); l,u=L/w,U/w; A=shell(a)+shell(b)-1; P=N*(N-1)//2; B=F(P**3,N)/w
    # internal dimensionless y=w <sum|r_i-R|²>; c=C/w
    # simple virial controls and Pauli lower
    lo0=F(2,3)*(l-1); hi0=u-1
    lo=max(F(A),lo0); hi=hi0
    # exact root brackets lower: y-A²/y≥sqrt(B/y); and 1+(3y-A²/y)/2≥l
    def fail(y):
        return 1+(3*y-F(A*A)/y)/2 < l or (y-F(A*A)/y<0 or (y-F(A*A)/y)**2*y<B)
    # monotonically fail downward over y>=A
    assert not fail(hi)
    x,z=lo,hi
    for _ in range(60):
        m=(x+z)/2
        if fail(m):x=m
        else:z=m
    lo=max(lo,x)
    # exact upper iteration via sqrt
    for _ in range(100):
        nxt=u-1-sqlo(B/hi)/2
        if nxt>=hi:break
        hi=nxt
    assert lo<=hi
    local_lo,local_hi=lo,hi
    # tighten from whole-state dilation transfer
    witness_lo=witness_hi=None
    for e in AUX:
        if e['id'].split('_w')[0]!=d['id'].split('_w')[0]:continue
        wp=F(e['id'].split('_w')[-1]); Lp=F(e['l'])
        # s is dilation ratio, direct upper via linear in E, total I=(1+y)/w
        # use 1200 grid 0.025..6 plus scale cues (does not affect rigor)
        for i in range(5,1201):
            s=F(i,200)
            C=2/s-1/s**2
            Z=(F(3,2)*w**2/s**2+wp**2*s**2/2-2*w**2/s)/w
            if not Z:continue
            bound=(Lp-C*(U if C>=0 else L))/Z-1
            if Z>0 and bound>lo:lo=bound; witness_lo=(e['id'],str(s),str(bound))
            if Z<0 and bound<hi:hi=bound; witness_hi=(e['id'],str(s),str(bound))
    assert lo<=hi
    # independent bounds c from virial & pair Jensen & Pauli
    c0= max(sqlo(B/hi),2*(l-1-hi))
    c1= min(2*(u-1-lo),hi-F(A*A)/hi)
    assert 0<c0<=c1
    # shell weight and spin sector maximum via Eosc<=U-c0*w.
    osc_hi=min(u-c0,2*hi+2-l)
    # valid ground state in spin S is also eigenstate in highest weight M=S: oscillator shell floor
    # allowed 2S integer; fine even fixed population restrict lower S.
    smax=max(S for S in range(abs(a-b),N+1,2) if shell((N+S)//2)+shell((N-S)//2)<=osc_hi)
    Mmax=math.floor(osc_hi)-N
    # sharpen m_max for closed shell if no oscillator excitation energy budget >=1
    # finite occupied lowest shell angular bound: sum of m on partially filled last shell
    def min_shell_M(n):
        k=s=0
        while n:
            p=min(n,k+1);s+=p*k-p*(p-1);n-=p;k+=1
        return s
    excit=math.floor(osc_hi)-(A+1)
    m_abs_exact=None
    if excit==0:
        Mmax=min_shell_M(a)+min_shell_M(b)
        if (N,a,b)==(3,2,1):m_abs_exact=1
        if (N,a,b)==(6,3,3):m_abs_exact=0
    weight=max(F(0), 1-(osc_hi-(A+1)))
    # radii² per electron absolute & pair separation² mean
    res=dict(id=d['id'],E=[L,U],radius2=[(lo+1)/(N*w),(hi+1)/(N*w)],pairdist2=[N*lo/(P*w),N*hi/(P*w)],C=[w*c0,w*c1],C_fraction=[c0/u,c1/l],oscillator_quanta_max=math.floor(osc_hi)-N,oscillator_bottom_weight_min=weight,spin2_max=smax,Lz_abs_max=Mmax,Lz_abs_exact=m_abs_exact,dimensionless_width_prior=hi0-lo0,local_width=local_hi-local_lo,final_width=hi-lo,transfer_lo=witness_lo,transfer_hi=witness_hi)
    return res
rows=[calc(d) for d in D]

def lower10(x):return F(x.numerator*10**10//x.denominator,10**10)
def upper10(x):return -lower10(-x)
comp=[]
for w in ('0.28','0.5','1'):
    A=next(r for r in rows if r['id'].endswith('40_O_20_20_w'+w))
    B=next(r for r in rows if r['id'].endswith('60_O_30_30_w'+w))
    gap=B['radius2'][0]-A['radius2'][1]
    assert gap>0
    comp.append(dict(w=w,radius2_gap_min=str(lower10(gap)),ratio_of_rms_radii_min_squared=str(lower10(B['radius2'][0]/A['radius2'][1]))))
assert all(r['local_width']>=r['final_width']>0 for r in rows)
for r in rows:
    assert all(r[k][0]<=r[k][1] for k in ('E','radius2','pairdist2','C','C_fraction'))
    assert r['C_fraction'][0]>0 and r['C_fraction'][1]<1
    for k in ('radius2','pairdist2','C','C_fraction'):
        r[k+'_outward10']=[lower10(r[k][0]),upper10(r[k][1])]
    r['oscillator_bottom_weight_outward10']=lower10(r['oscillator_bottom_weight_min'])
    r['transfer_relative_width_gain_outward10']=lower10(1-r['final_width']/r['local_width'])
    r['simple_virial_relative_width_gain_outward10']=lower10(1-r['final_width']/r['dimensionless_width_prior'])
N6=next(r for r in rows if r['id'].endswith('6_O_3_3_w100'))
assert N6['spin2_max']==0 and N6['Lz_abs_exact']==0 and N6['oscillator_bottom_weight_min']>F(64,100)
assert all(next(r for r in rows if r['id'].endswith('3_O_2_1_w'+w))['spin2_max']==1 for w in ('1','1.77778','4'))
result=dict(rows=rows,large_size_comparison=comp)
print(json.dumps(result,default=str,indent=2))
