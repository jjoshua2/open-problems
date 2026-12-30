import numpy as np
from pyscf import ao2mo
def translated(m):
    """Packed exact radial ERIs. Translate the lower atom of the two pairs to 0."""
    n=m.natm
    assert m.nbas==n and m.nao_nr()==2*n
    assert abs(np.diff(m.atom_coords(),axis=0)-m.atom_coords()[1]).max()<1e-10
    # Shell zero carries two s functions, as does every other center.
    tab=m.intor("int2e",aosym="s2kl",shls_slice=(0,1,0,n,0,n,0,n))
    return pack(tab,n)

def pack(tab,n):
    i,j=np.tril_indices(2*n)
    out=np.empty(len(i)*(len(i)+1)//2)
    for k,(a,b) in enumerate(zip(i,j)):
        # pairs (a,b) and (c,d), a>=b, c>=d
        c,d=i[:k+1],j[:k+1]
        take=b<=d
        off=(np.minimum(b,d)//2)*2
        x=np.where(take,b,d)-off
        y=np.where(take,a,c)-off
        z=np.where(take,c,a)-off
        w=np.where(take,d,b)-off
        out[k*(k+1)//2:(k+1)*(k+2)//2]=tab[x,y,z*(z+1)//2+w]
    return out
