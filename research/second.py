"""Re-run the same equations with an alternative directed endpoint arithmetic kernel. x86-64 Linux, GCC."""
from pathlib import Path
import tempfile,subprocess,sys,shutil
def makecode():
 s=Path('box.cpp').read_text()
 s=s[:s.index('// Midpoint')]+Path('endpoints.inc').read_text()+s[s.index('constexpr int D'):]
 edits=[
 ('tail+=c.a[j].norm();','tail=upadd(tail,c.a[j].norm());'),
 ('int segment(I* data','int segment(Pair* data'),
 ('n=degree;k=count;', 'Guard guard; n=degree;k=count;'),
 ('b.v[j].a[l]=data[(i*k+j)*(n+1)+l];','{Pair d=data[(i*k+j)*(n+1)+l];b.v[j].a[l]=I::make(d.x,d.r);}'),
 ('if(!(t.norm()<1e10 && t.r>=0))throw 4;', 'if(!(-t.l<=t.h && t.norm()<1e10))throw 4;'),
 ('data[(i*k+j)*(n+1)+l]=t;', 'data[(i*k+j)*(n+1)+l]=t.out();')]
 for a,b in edits:
    if s.count(a)!=1: raise ValueError(a)
    s=s.replace(a,b)
 return s
if __name__=='__main__':
 with tempfile.TemporaryDirectory() as d:
    for p in Path('.').glob('*.py'):shutil.copy(p,d)
    shutil.copy('atlas.json',d)
    shutil.copy("transport.cpp",d)
    subprocess.run([sys.executable,"build.py"],cwd=d,check=True)
    Path(d,'box.cpp').write_text(makecode())
    print('Independent arithmetic backend, shared transport and equations',flush=True)
    subprocess.run([sys.executable,'-u','continuum.py'],cwd=d,check=True)
    subprocess.run([sys.executable,'-u','falsify.py'],cwd=d,check=True)
