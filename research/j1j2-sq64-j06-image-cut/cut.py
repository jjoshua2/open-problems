import struct, sys
src='/workspace/hub183/j06/research/effort-trial-entries/j1j2-8x8-j06/params.bin'
b=open(src,'rb').read()
K,=struct.unpack_from('<i',b,0)
keep=int(sys.argv[1]); stride=int(sys.argv[2]) if len(sys.argv)>2 else 1
out=bytearray(b[:20])
off=20
N=64
for k in range(K):
    G,H=struct.unpack_from('<ii',b,off); off+=8
    perm=b[off:off+G*N]; off+=G*N
    rest_n=(N*N + N*N + H*N)*8
    rest=b[off:off+rest_n]; off+=rest_n
    idx=list(range(0,G,stride))[:keep]
    out += struct.pack('<ii', len(idx), H)
    for g in idx:
        out += perm[g*N:(g+1)*N]
    out += rest
    print('comp',k,'G',G,'kept',len(idx),'H',H)
path=sys.argv[3]
open(path,'wb').write(out)
print('wrote', path, len(out))
