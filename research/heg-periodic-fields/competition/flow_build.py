"""Insert G,R,P with independent couplings. Reuse the existing analytic Jacobian and trace."""
from pathlib import Path
import inspect,guide_transfer as gt
def build(crowd=False):
    code=inspect.getsource(gt.build).replace("lowq/mix{name}","competition/flow{name}")
    # Use the flow-only slots of the old Padé kernel. p[123] still selects the final gate.
    z="""i=s.index(' if(add[124]!=0.)');j=s.index(' for(int off:{0,u})',i)
        sub=s[i:j].replace('if(add[124]!=0.)','if(add[124]!=0.||add[125]!=0.||add[126]!=0.)')
        a=sub.index('double alpha=');b=sub.index('bool full=true;',a)
        sub=sub[:a]+'double alpha=1.,b0=2.5,cut=0.,eps=.3;'+sub[b:]
        a=sub.index('   if(b0<0)');b=sub.index('   for(int a=0;a<D;a++){',a)
        sub=sub[:a]+'''   double G=exp(-2*T),g=G*add[124],h=G*add[125],z=f*add[126];
   a1=z*a1-2*g+2*h*(1-2*T);a2=z*a2+4*g+4*h*(2*T-2);f=z+g+2*T*h;
'''+sub[b:]
        sub=sub.replace('a1*v[a]','a1*v[a]').replace('alpha*f*(r[a]+','alpha*(f*r[a]+').replace('alpha*f*((a==b?v[a]:0.)','alpha*((a==b?f*v[a]:0.)')
        assert 'alpha*(f*r[a]' in sub and 'alpha*((a==b?f*v[a]' in sub
        s=s[:i]+sub+s[j:]
        """
    code=code.replace("a=s.index(' v+=p[31]",z+"a=s.index(' v+=p[31]")
    if crowd:
        code=code.replace('competition/flow{name}', 'competition/direct{name}').replace('add+135+5','add+138+5').replace("Path('lowq/polar.h').read_text()","Path('lowq/polar.h').read_text().replace(' return value;',Path('competition/crowd.h').read_text()+' return value;')")
    env=vars(gt).copy();exec(code,env);env['build'](True)
if __name__=='__main__':build();build(True)
