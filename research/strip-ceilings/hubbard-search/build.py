"""build.py state.pkl small.pkl UPPER PLAN CUT out.py: joins the parts and packs gates and couplings of state.pkl and the start state small.pkl"""
import sys,pickle,json,zlib,base64,numpy as np
def parts(): return ''.join(open(f'/home/user/hub/run/part{i}.py').read() for i in range(1,6))
def fill(s,upper,plan,cut,data): return s.replace('@UPPER@',upper).replace('@PLAN@',plan).replace('@CUT@',cut).replace('@DATA@',data)
def pack(big,small):
    ns={'__name__':'x'}; exec(compile(fill(parts(),'0','[]','0','').split('DATA="""')[0],'parts','exec'),ns); keys=ns['string_list'](); first=lambda k: next((q for q in ((ns['OPS'][a][0]-ns['OPS'][a][1]) for _,a,_ in k) if q),0) if k[-1][0]<8 else ns['OPS'][k[-1][1]][1]-ns['OPS'][k[-1][1]][0]; st={k:x for k,x in big['strings'].items() if first(k)>=0}; miss=[k for k in st if k not in set(keys)]; assert not miss,miss[:3]
    A=[{q:np.asarray(v) for q,v in a.items()} for a in small['A']]; head={'gate':big['th'].shape[1],'A':[[[list(l),list(r),*v.shape] for (l,r),v in a.items()] for a in A],'C':[[list(r),*c.shape] for r,c in small['C'].items()]}
    h=json.dumps(head,separators=(',',':')).encode(); q=lambda x: np.round(np.clip(x,-1,1)*32767).astype('<i2').tobytes()
    raw=len(h).to_bytes(4,'little')+h+np.round(big['th']*1e6).astype('<i4').tobytes()+np.round(np.array([st.get(k,0.) for k in keys])*1e4).astype('<i4').tobytes()+b''.join(q(v) for a in A for v in a.values())+b''.join(q(c) for c in small['C'].values())
    b=base64.b85encode(zlib.compress(raw,9)).decode(); return '\n'.join(b[i:i+160] for i in range(0,len(b),160))
if __name__=='__main__':
    big,small=(pickle.load(open(f,'rb')) for f in sys.argv[1:3]); d=pack(big,small); s=fill(parts(),*sys.argv[3:6],d); open(sys.argv[6],'w').write(s); print('data',len(d),'file',len(s))
