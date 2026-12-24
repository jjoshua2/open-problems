import json,re,glob,numpy as np,subprocess,hashlib,io
W='/mnt/project-files/heg3d-fcc-checks/'; b=json.load(open('bars.json'))
for d in (30,40,50,60,70,80,100):
    iid=f'fcc_137_P_137_0_{d}'; D=glob.glob(W+f'submissions/HEG3D/{iid}/*')[0]; rd=open(D+'/README.md').read(); md=open(D+'/metadata.yaml').read(); lg=open(D+'/log.txt').read()
    r=[(float(a),float(s)) for a,s in re.findall(r'\| seed \d+ \|.*?\| (-0\.\d+) ± (0\.\d+) \| qualified',rd)]; E=np.array(r); w=1/E[:,1]**2; e=(E[:,0]*w).sum()/w.sum(); s=w.sum()**-.5
    me=float(re.search(r'energy_per_site: (\S+)',md)[1]); ms=float(re.search(r'sigma_per_site: (\S+)',md)[1]); sha=re.search(r'sha256: "(\w+)"',md)[1]; u=re.search(r'raw/(\w+)/(\S+params.npz)',md)
    raw=subprocess.run(['gh','api',f'repos/jjoshua2/open-problems/contents/{u[2]}?ref={u[1]}','-H','Accept: application/vnd.github.raw'],capture_output=True).stdout; p=np.load(io.BytesIO(raw)); q=np.load(f'params/h137p_{d}.npz'); same=max(abs(np.asarray(p[k])-np.asarray(q[k])).max() if np.size(p[k]) else 0 for k in q); fin=re.findall(r'65536 E (\S+) \+- (\S+)',lg)
    print(d,'entry',me,ms,'recombined',round(e,8),round(s,8),'bar ok',f"{b[iid][0]:.7f}"[1:] in rd,'low',re.search(r'so this is (\S+)',rd)[1],round((b[iid][0]-me)*1e6,1),'sha',hashlib.sha256(raw).hexdigest()==sha,'same state',same,'log',fin,'trapped 0' , 'trapped 0 of 128' in lg,'own',re.search(r'gradient-guided moves: (\S+)',rd)[1])
