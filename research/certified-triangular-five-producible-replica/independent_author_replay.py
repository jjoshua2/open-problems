import os,runpy,json
from pathlib import Path
os.chdir('qmbl_triangular_open_clipped')
old=Path.write_text
def check_write(self,data,*a,**k):
 assert json.loads(self.read_text())==json.loads(data),str(self)
 print('frozen result equality',self,flush=True);return len(data)
Path.write_text=check_write
for p in ("verify_class.py","threecopy.py","trial.py","geometry.py"):
 print("START",p,flush=True);runpy.run_path(p,run_name="__main__")
