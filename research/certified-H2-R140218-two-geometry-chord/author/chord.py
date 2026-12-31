import json,csv,hashlib,time,resource,shutil,io
from pathlib import Path
from fractions import Fraction as Q
t0=time.monotonic()
def sha(b):return hashlib.sha256(b).hexdigest()
def gsha(b):return hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()
assert sha(Path('DESIGN.md').read_bytes())=='0bbfe247ac29aaae8201c5d7759d3bc7bc662982e5ec817e0ba110f8858a7186'
pins={'source-a':'e9c58cb7f331dda7cbec8119559f5a449a1b4a91','source-b':'dafe8d464b069e7c3624cac6dd84a3ca989df737','source-target':'d2516e758a08f2b6894ea619d0bccc79d00ad937','anchor-a-peer':'c69cb8073b4a12f43df3fb7760d203de3942abeb','anchor-b-peer':'bb426f43e693dd3f28d13244eeba93f699e01224','upper-target-peer':'c3d99ea54d71fb8226f216300303af0d7b17dd5a','anchor-a-manifest':'00cd03fd00f165527e919ef4424a9678f8ceed65','anchor-b-manifest':'331c7f864cf0c498085f408681f36336fa5a68c1','lower-ledger.csv':'7bcbbf44beb41d1b1c7ea91475fe3ce285ea2c1d','upper-ledger.md':'23b4ba4f3be5c253e29f95dc12590b8877e2405d'}
data={}
for k,v in pins.items():
 b=(Path('inputs')/k).read_bytes();assert gsha(b)==v,(k,gsha(b));data[k]=b
def literal_fraction(v):
    if type(v) not in (int,Q): raise TypeError("literal R must be exact integer or Fraction")
    z=Q(v)
    if z<=0: raise ValueError("literal R must be positive")
    return z
controls={}
for name,v in [('integer',10),('fraction',Q(1402176784427276,10**15)),('binary_float',1.4),('boolean',True),('string','1.4'),('zero',0),('negative',-1),('null',None)]:
    try: z=literal_fraction(v);controls[name]={'accepted':True,'value':str(z)}
    except (TypeError,ValueError) as e:controls[name]={'accepted':False,'error':str(e)}
assert [k for k,v in controls.items() if v['accepted']]==['integer','fraction']
Path('proof/normalization-controls.json').write_text(json.dumps(controls,indent=2)+'\n')
r={}
for k,rr,id_ in [('a',Q(7,5),'Hchain/chain_2_O_R1.4_none'),('b',Q(10),'Hchain/chain_2_O_R10_none'),('target',Q(1402176784427276,10**15),'Hchain/chain_2_O_R1.40218_none')]:
 d=json.loads(data['source-'+k],parse_float=Q)
 assert d['model']=='Hchain' and d['lattice']=='chain' and d['boundary']=='O' and d['n_sites']==2 and d['instance_id']==id_
 assert d['params']==dict(N_up=1,N_dn=1,R=rr,basis='none')
 r[k]=literal_fraction(d['params']['R']);assert r[k]==rr and type(r[k]) is Q
Ra,Rb,R=r['a'],r['b'],r['target']
a,b,star=1/Ra,1/Rb,1/R
assert b<star<a
La=Q(-1236799270552,10**12);Lb=Q(-1000045900315,10**12);U=Q(-1174194575865,10**12)
p1=data['anchor-a-peer'].decode();p2=data['anchor-b-peer'].decode();p3=data['upper-target-peer'].decode()
assert '−1.236799270552' in p1 and 'full ground lower' in p1
assert '−1.000045900315' in p2 and 'ground unique and both-even projected Temple' in p2
assert '−1.174194575865' in p3 and 'Full exchange-even spatial trial' in p3
ma=json.loads(data['anchor-a-manifest']);mb=json.loads(data['anchor-b-manifest'])
assert ma['note']==pins['anchor-a-peer'] and ma['source']==pins['source-a']
assert mb['audit']==pins['anchor-b-peer']
rows=list(csv.reader(io.StringIO(data['lower-ledger.csv'].decode())))
by={row[0]:row for row in rows[1:]}
for name,L in [('Hchain/chain_2_O_R1.4_none',La),('Hchain/chain_2_O_R10_none',Lb)]:
 row=by[name];assert Q(row[2])==L and Q(row[1])*2==L
assert 'Hchain/chain_2_O_R1.40218_none' not in by
assert '−1.174194575865' in data['upper-ledger.md'].decode()
# Sole locked chord. Two independent coefficient identities in common form and physical scaled operators.
theta=(star-b)/(a-b);eta=1-theta
assert 0<theta<1 and eta>0 and theta+eta==1 and theta*a+eta*b==star
gamma=theta*Ra/R;delta=eta*Rb/R
# Equivalent identity H*_scaled = gamma H_a_scaled + delta H_b_scaled, with common dimensionless coordinate
assert gamma/Ra**2+delta/Rb**2==1/R**2
assert gamma/Ra+delta/Rb==1/R
L=(theta*Ra*La+eta*Rb*Lb)/R
assert L==gamma*La+delta*Lb
D=10**12;Lout=Q((L*D).__floor__(),D);width=U-Lout
assert Lout<=L and L-Lout<Q(1,D) and width>=0
av=int(next(x.split()[1] for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable:')))*1024
rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024
assert av>=2.5*2**30 and rss<=256*2**20 and shutil.disk_usage('.').free>=128*2**20 and time.monotonic()-t0<=110
out={'status':'PASS' if Lout>=Q(-5,4) and width<=Q(2,25) else 'NONWIN','reservation':'5766ce6c4492f17584f933b459cc66b76eab5726','audit':'39c5ab42894cbca3d87eaba168a675ac3e0e872a69a2659ee8d21de7137c8c0c','sources':pins,'R_a':str(Ra),'R_b':str(Rb),'R':str(R),'lambda_a':str(a),'lambda_b':str(b),'lambda':str(star),'theta':str(theta),'eta':str(eta),'gamma':str(gamma),'delta':str(delta),'kinetic_identity':str(gamma/Ra**2+delta/Rb**2),'coulomb_identity':str(gamma/Ra+delta/Rb),'anchor_a_total':str(La),'anchor_b_total':str(Lb),'literal_exact_chord_total':str(L),'literal_lower_total':str(Lout),'lower_total_ticks':int(Lout*D),'literal_lower_per_electron':str(Lout/2),'literal_upper_total':str(U),'interval_width':str(width),'interval_width_ticks':int(width*D),'material_L_ge_minus_1p25':Lout>=Q(-5,4),'material_width_le_0p08':width<=Q(2,25),'elapsed':time.monotonic()-t0,'rss':rss,'avail':av,'scope':'first literal full continuum ground infimum lower from two authenticated anchor proofs; no fit/eigensolve'}
Path('proof/result.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
