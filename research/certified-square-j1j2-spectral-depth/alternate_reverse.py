import pathlib,json,sys
s=open("verify.py").read()
# Reverse order to change orbit representatives and matrix ordering, conventional Z|0>=+|0>, Y|0>=i|1>.
s=s.replace('nstate=np.array([i for i in range(1<<(2*N))if i.bit_count()==N],dtype=np.int32)','nstate=np.array([i for i in reversed(range(1<<(2*N)))if i.bit_count()==N],dtype=np.int32)')
s=s.replace('2*((s>>i)&1)-1','1-2*((s>>i)&1)')
# Alternate dot kernel from Pz product and direct X/Y flips; Pz diagonal and Y offdiag sign combine.
s=s.replace('return compress(s,1-2*f,m)+compress(dest,2*f,m)','return compress(s,(1-2*((s>>i)&1))*(1-2*((s>>j)&1)),m)+compress(s^((1<<i)|(1<<j)),1-(1-2*((s>>i)&1))*(1-2*((s>>j)&1)),m)')
# The above sends zero-coefficient columns outside Mz=0; compress excludes unassigned destinations.
def compare(path,content,*a,**k):
 old=json.loads(path.read_text());new=json.loads(content)
 assert len(old)==len(new)==1512
 for x,y in zip(old,new):
  assert all(x[k]==y[k]for k in ('N','p','J','par','alpha'))
  assert y['margin']>0 and y['route']=='int64'
 print('PASS reverse orbit alternate all',len(new),'min margin',min(x['margin']for x in new))
pathlib.Path.write_text=compare
sys.argv+=['--int']
exec(compile(s,'alternate_reverse.py','exec'))
