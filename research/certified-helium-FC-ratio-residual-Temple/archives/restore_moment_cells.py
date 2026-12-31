"""Check preserved exact proposal-matrix streams or reconstruct them from frozen basis.
No eigensolve or new wavefunction is performed. Requires Python/SymPy as the archived proof.
Usage: python restore_moment_cells.py AUTHOR_DIR --check
       python restore_moment_cells.py AUTHOR_DIR --regenerate --output DIR
"""
import argparse,gzip,hashlib,json,sys,pathlib,tarfile
from fractions import Fraction as F
sys.set_int_max_str_digits(0)
here=pathlib.Path(__file__).resolve().parent
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def checked_extract(src,dest):
 with tarfile.open(src)as t:
  for m in t.getmembers():
   p=pathlib.PurePosixPath(m.name);assert not p.is_absolute()and '..'not in p.parts and (m.isfile()or m.isdir())
  t.extractall(dest,filter='data')
def pack(d):return [[*k,str(v)]for k,v in sorted(d.items())]
def read(p):return {tuple(row[:4]):F(row[4])for row in p}
def verify_stream(path,receipt):
 dig=hashlib.sha256();count=0;n=0
 with gzip.open(path,'rb')as fin:
  for row in receipt['rows']:
   line=fin.readline();assert line
   x=json.loads(line);assert [x['i'],x['j'],hashlib.sha256(line).hexdigest()]==row
   dig.update(line);count+=1;n+=len(line)
  assert not fin.read()
 assert count==receipt['count']and n==receipt['uncompressed_bytes']and dig.hexdigest()==receipt['uncompressed_sha256']
 print(path,'all exact uncompressed cells match',count,'original compressed blob:',sha(path)==receipt['compressed_sha256'])
def main():
 ap=argparse.ArgumentParser();ap.add_argument('author_dir',type=pathlib.Path);g=ap.add_mutually_exclusive_group(required=True);g.add_argument('--check',action='store_true');g.add_argument('--regenerate',action='store_true');ap.add_argument('--output',type=pathlib.Path);a=ap.parse_args()
 d=a.author_dir.resolve();digest=json.load(gzip.open(here/'moment-cell-digests.json.gz','rt'))
 assert sha(d/'basis.json')==digest['basis_sha256'] and sha(d/'candidate-prelock.sha256')==digest['candidate_prelock_sha256']
 names=('pilot-cells.jsonl.gz','remaining-cells.jsonl.gz')
 if a.check:
  for name in names:verify_stream(d/name,digest[name])
  return
 assert a.output is not None
 out=a.output.resolve();out.mkdir(parents=True,exist_ok=True)
 prior=d/'archive/qmbl_helium_angular_refinement'
 if not prior.exists():
  assert sha(d/'inputs/proof.tar.gz')=='066573ad340788049ce811c19c18e1550473878e43e01ef2ec053ee20b437ae0'
  checked_extract(d/'inputs/proof.tar.gz',d/'archive')
 for row in (prior/'SHA256SUMS').read_text().splitlines():
  h,p=row.split();assert sha(prior/p)==h
 sys.path.insert(0,str(prior));import log_moments as lm
 b=json.load(open(d/'basis.json'))['directions'];assert len(b)==179
 data=[(F(x['zeta']),read(x['poly']),read(x['shifted_Q']))for x in b]
 for name in names:
  dest=out/name;assert not dest.exists()
  with dest.open('wb')as fo:
   with gzip.GzipFile(fileobj=fo,mode='wb',mtime=0,compresslevel=3)as f:
    for i,j,h in digest[name]['rows']:
     (z,p,q),(w,r,s)=data[i],data[j];lam=z+w
     row=dict(i=i,j=j,lam=str(lam),S=pack(lm.integral(lm.mul(p,r),lam,'norm')),R=pack(lm.integral(lm.mul(q,s),lam,'residual')))
     line=(json.dumps(row,separators=(',',':'))+'\n').encode()
     assert hashlib.sha256(line).hexdigest()==h,(name,i,j)
     f.write(line)
  verify_stream(dest,digest[name])
if __name__=='__main__':main()
