import pathlib,json
s=open("verify.py").read()
s=s.replace('nstate=np.array([i for i in range(1<<(2*N))if i.bit_count()==N],dtype=np.int32)','nstate=np.array([i for i in reversed(range(1<<(2*N)))if i.bit_count()==N],dtype=np.int32)')
s=s.replace('2*((s>>i)&1)-1','1-2*((s>>i)&1)')
s=s.replace('return compress(s,1-2*f,m)+compress(dest,2*f,m)','return compress(s,(1-2*((s>>i)&1))*(1-2*((s>>j)&1)),m)+compress(s^((1<<i)|(1<<j)),1-(1-2*((s>>i)&1))*(1-2*((s>>j)&1)),m)')
def compare(path,c,*a,**kw):
 old=json.loads(path.read_text());new=json.loads(c);assert len(new)==len(old)==8
 for x,y in zip(old,new):
  assert all(x[k]==y[k]for k in ('N','p','par','alpha')) and y['margin']>0
 print('PASS reverse orbit all8 exact SPD minimum',min(v['margin']for v in new))
pathlib.Path.write_text=compare
exec(compile(s,'alternate_reverse.py','exec'))
