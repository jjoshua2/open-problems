from pathlib import Path
import tri_build,subprocess,inspect
def source():
    env=vars(tri_build).copy()
    exec(inspect.getsource(tri_build.build).split('    subprocess.run(')[0]+'    return s',env)
    return env['build']()
def compile_cpp(s,name):
    subprocess.run(('g++ -Ilattice -std=c++17 -march=native -O3 -fopenmp -fno-math-errno -fPIC -shared -x c++ - -o spinsector/'+name+'.so').split(),input=s,text=True,check=True)
def geminal():
    s=source()
    s=s.replace(' double det(',Path('spinsector/geminal.h').read_text()+' double det(')
    s=s.replace('double z=det(y,0,g,lap,sign,p[0]);z+=det(y,1,g,lap,sign,p[0]);','double z=geminal(y,g,lap,sign);')
    s=s.replace('double c=r/(D+s)','double c=p[105]>0?r:r/(D+s)')
    s=s.replace('a+=p[95+k]*e.w[k];b+=p[95+k]*e.q[k];tr+=2*p[95+k]*','double h=p[95+k]+p[106+k]*(((i<up)==(j<up))?1:-1);a+=h*e.w[k];b+=h*e.q[k];tr+=2*h*')
    assert 'double z=geminal' in s and 'p[105]' in s and 'p[106+k]' in s
    compile_cpp(s,'paired')
if __name__=='__main__':geminal()
