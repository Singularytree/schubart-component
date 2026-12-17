from pathlib import Path
import tempfile,subprocess,time,resource,re
root=Path(__file__).resolve().parent
t=time.perf_counter()
print(subprocess.check_output(['lean','--version'],text=True),flush=True)
cases=[('Branch.lean','a*d-b*c < -5.35','a*d-b*c < -6.00','linarith failed'),
       ('Component.lean','LinearMap.id + (factor','0 + (factor','error:')]
with tempfile.TemporaryDirectory() as d:
 for name,a,b,expected in cases:
  for bad in (False,True):
    s=(root/name).read_text()
    if s.count(a)!=1 or re.search(r'\b(sorry|admit|axiom)\b',s):raise RuntimeError('source check')
    if bad:s=s.replace(a,b)
    f=Path(d)/name
    f.write_text(s)
    r=subprocess.run(['lean',f.name],cwd=d,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    if bad:
        if r.returncode==0 or expected not in r.stdout:raise RuntimeError('wrong control result '+r.stdout)
        print('Rejected mutant',name,next(x for x in r.stdout.splitlines() if 'error:' in x),flush=True)
    else:
        print(r.stdout,flush=True)
        if r.returncode or 'sorry' in r.stdout or r.stdout.count('depends on axioms')+r.stdout.count('does not depend on any axioms')!=5:raise RuntimeError('check failed')
print('elapsed both files with controls',time.perf_counter()-t,'peak child KiB',resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
