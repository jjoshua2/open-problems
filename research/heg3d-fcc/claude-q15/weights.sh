# small parameter files (coefficients only) of every finished fit
cd /home/claude/q15; mkdir -p params; /home/claude/vver/bin/python - <<'P'
import glob,os,numpy as np,export
for f in glob.glob('runs/h*.npz'):
    if not os.path.exists(f[:-4]+'.done') or os.path.exists('params/'+os.path.basename(f)): continue
    z=np.load(f); g=export.gas((int(z['nu']),int(z['nd'])),float(z['rs'])); np.savez('params/'+os.path.basename(f),**export.params(g,z['avg']))
P
mkdir -p /home/claude/q15b/research/heg3d-fcc/claude-q15/params; cp -u params/*.npz /home/claude/q15b/research/heg3d-fcc/claude-q15/params/
