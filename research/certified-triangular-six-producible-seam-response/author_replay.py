import os,runpy,json
from pathlib import Path
os.chdir('qmbl_triangular_seam_response/class6')
def check(self,data,*a,**k):
 assert json.loads(self.read_text())==json.loads(data);print('frozen rows exact equality',self,flush=True);return len(data)
Path.write_text=check
runpy.run_path('verify6.py',run_name='__main__')
