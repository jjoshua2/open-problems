from engine import *
def frontier():
    m=Trial('interpfluid64_32',32)
    m.lib=ct.CDLL('./response/frontier.so')
    m.lib.fermion.argtypes=fn.argtypes;m.lib.fermion.restype=None
    m.p=np.array(result('alt'+m.tag)[-1]['params'])
    m.s.site=np.r_[m.s.site,m.s.site[30:32]]
    m.A=m.s.site[30:32].copy();m.B=np.array([3.5,2])@m.s.recip
    m.s.site[33:49]=m.p[-16:]
    m.p=m.p[:-16];m.key='frontier'
    return m
def setocc(m,k):
    m.s.site[30:32]=m.B if k in ('BB','BA') else m.A
    m.s.site[49:51]=m.B if k in ('BB','AB') else m.A
def draw():
    m=frontier()
    y=bank('alt2'+m.tag)
    a,b,c=m.evalenergy(m.p,y[:1,:16])
    np.testing.assert_allclose(a,y[:1,:16,0],atol=1.e-8)
    np.testing.assert_allclose(c,y[:1,:16,5],atol=1.e-6)
    setocc(m,'AB');seed=94270300
    z=m.draw(m.p,seed,20,896,3400,6)
    np.save(cache/'opposite32',z)
    rec=m.details(m.p,z,seed);dump('opposite32',rec);print(rec['stats'],flush=True)
if __name__=='__main__':draw()
