from fractions import Fraction as F
from pathlib import Path
import itertools,json,hashlib,subprocess
I=Path('inputs/inputs')
def req(v,m):
 if not v: raise ValueError(m)
def gh(p):
 b=p.read_bytes();return hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()
for name,sha in [('official-source.json','331226c334a704341beebb4e10f3acb8eef4ec42'),('N1-peer.md','33065edff195d41bf16e87e90e2513cb24805f7d'),('N2-peer.md','6e19b2df60c56f5cba7f2e8d2c49b73b345ea876'),('N3-result.md','9a8cf405517b65cbf6d1314ba7203f91acb3c042'),('N3-peer.md','d86becc73d82943acf2b39f08518496c77b4941b')]:
 req(gh(I/name)==sha,'source pin '+name)
src=json.loads((I/'official-source.json').read_text())
req(src['model']=='Holstein' and src['lattice']=='chain' and src['n_sites']==6 and src['boundary']=='P' and src['params']=={'t':1,'w':1,'g':1.5,'spinless':True,'N':3},'literal source')
n1=(I/'N1-peer.md').read_text();n2=(I/'N2-peer.md').read_text();n3=(I/'N3-result.md').read_text()
for body,needle in [(n1,'E1 [−3.146900000000,−3.145855201729]'),(n2,'E2∈[−6,−5.883572106275]'),(n3,'[-8.584423625567,-8.584423625423]'),(n1,'E3=[−8.584636000000,−8.583800140734]'),(n1,'B [−.270344657537,−.035608212550]'),(n1,'Δ2 [1.873800281468,1.877561596542]'),(n2,'[.667600281468,.902127787450]')]:req(needle in body,'literal archived endpoints '+needle)
def ints(a,b):return (F(a),F(b))
def bounds(ivs,coefs,c=F(0)):
 # Enumerate independent corner endpoints rather than shared directed formula.
 vals=[c+sum(a*b for a,b in zip(coefs,x)) for x in itertools.product(*ivs)]
 return min(vals),max(vals)
def shift(x,s):return tuple(v+s for v in x)
E={0:ints(0,0),1:ints('-3.1469','-3.145855201729'),2:ints('-6','-5.883572106275'),3:ints('-8.584423625567','-8.584423625423')}
k=F(9,4)
for n in range(3): E[6-n]=shift(E[n],(2*n-6)*k)
req(E[6]==ints('-13.5','-13.5'),'filled')
for n in range(7):req(E[6-n]==shift(E[n],(2*n-6)*k),'PH all seven')
req(E[6]!=ints(-16,-16),'wrong spinful shift rejected')
old3=ints('-8.584636','-8.583800140734')
def diag(x):
 return (bounds([E[2],E[1],x],[2,-1,-1]),bounds([E[4],E[2],x],[1,1,-2]),bounds([E[5],E[1],x],[1,1,-2]))
old=diag(old3);new=diag(E[3])
req(old==(ints('-.270344657537','-.035608212550'),ints('.667600281468','.902127787450'),ints('1.873800281468','1.877561596542')),'old exact')
inside=lambda a,b:b[0]<=a[0]<=a[1]<=b[1]
req(inside(E[3],old3) and all(inside(x,y) for x,y in zip(new,old)),'nesting')
req(all(-F('.05')<v[0][1]<0 for v in [old,new]),'old/new .05 nonwin')
A={j:bounds([E[j+1],E[j]],[1,-1]) for j in range(6)}
W={j:bounds([E[j+1],E[j-1],E[j]],[1,1,-2]) for j in range(1,6)}
Win={j:(A[j-1][1],A[j][0]) for j in range(1,6)}
CW={j:A[j][1]-A[j][0] for j in range(6)}
req(all(0<=v<=F('.12') for v in CW.values()),'all six width gates')
req(all(W[j][0]==Win[j][1]-Win[j][0] and W[j][0]>=F('.03') and A[j-1][1]<A[j][0] for j in range(1,6)),'all five material and strict disjoint')
req(all(A[5-j]==tuple(-2*k-x for x in reversed(A[j])) for j in range(6)),'crossing reflection')
req(all(W[6-j]==W[j] for j in range(1,6)),'width reflection')
req(W[3]==new[1] and W[2]==tuple(-x for x in reversed(new[0])),'diagnostic links')
# Independent all-N affine comparison at a strictly interior representative in each certified window.
mids={0:A[0][0]-1,6:A[5][1]+1,**{j:sum(Win[j])/2 for j in Win}}
witness={}
for j,mu in mids.items():
 margin={str(m):bounds([E[m],E[j]],[1,-1],-mu*(m-j))[0] for m in range(7) if m!=j}
 req(all(v>0 for v in margin.values()),'all-N representative')
 witness[str(j)]={'mu':str(mu),'guaranteed_other_min':str(min(margin.values())),'all6':{m:str(v) for m,v in margin.items()}}
# Independent corner comparisons ensure crossing bracket excludes all nonadjacent charges throughout bracket.
cross_witness={}
for j,muiv in A.items():
 # For m<j compare with lower j (or for m>j+1 compare with j+1), using electron counts.
 margins={}
 for m in range(7):
  if m in (j,j+1):continue
  base=j if m<j else j+1
  v=bounds([E[m],E[base],muiv],[1,-1,-(m-base)])[0]
  # Direct pair bound may be pessimistic when m adjacent elsewhere; strict slope gap proves this too.
  req(v>0,'nonadjacent across entire crossing enclosure')
  margins[str(m)]=str(v)
 cross_witness[str(j)]=margins
D=10**12
def rec(x):
 req((x*D).denominator==1,'12-tick exact')
 integer=x.numerator*D//x.denominator
 s=str(abs(integer)).zfill(13)
 return {'fraction':f'{x.numerator}/{x.denominator}','decimal':('-' if integer<0 else '')+s[:-12]+'.'+s[-12:]}
def obj(x):return {str(k):[rec(v) for v in val] if isinstance(val,tuple) else rec(val) for k,val in x.items()}
expected={'E':obj(E),'crossings':obj(A),'cross_width':obj(CW),'plateau_width':obj(W),'guaranteed_windows':obj(Win),'extreme_guards':{'N0_mu_lt':rec(A[0][0]),'N6_mu_gt':rec(A[5][1])},**{key:[rec(x) for x in value] for key,value in zip(['oldB','oldD1','oldD2','newB','newD1','newD2'],old+new)},'old_binding_05_gate':'NONWIN preserved','gates':'PASS'}
P=Path('AUTHOR.json');auth=json.loads(P.read_text());req(auth==expected,'independent all fields differ')
# Execute exact published JS and compare byte output separately.
out=subprocess.check_output(['node','-e','const fs=require("fs");console.log(JSON.stringify(new Function(fs.readFileSync("author.js","utf8"))(),null,2))'],text=True)
req(json.loads(out)==auth and out.rstrip('\n')==P.read_text(),'author replay equality')
Path('AUTHOR-REPLAY.json').write_text(out)
Path('INDEPENDENT.json').write_text(json.dumps(expected,indent=2,sort_keys=True)+'\n')
Path('CROSS-CONTROLS.json').write_text(json.dumps({'all_N_guaranteed_midpoints':witness,'crossing_all_nonadjacent_margins':cross_witness,'old05_and_new05_nonwin':True,'all5_material':True,'all6_transition_width':True,'PH_both_directions':True,'author_every_field_equal':True,'author_checker_byte_equal_excluding_trailing_LF':True},indent=2,sort_keys=True)+'\n')
print('FULL PASS; every Fraction and decimal, six crossing gates and five strict material widths; 42 all-N midpoint and 30 crossing nonadjacent inequalities, historical controls and nesting; exact author JS byte replay.')
