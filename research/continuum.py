import os,platform,sys,multiprocessing as mp,json,time,subprocess,resource,contextlib,io
from pathlib import Path
def inner(row):
 import panels,folds
 f=io.StringIO()
 with contextlib.redirect_stdout(f):
    a,b,p,r,d,m,o,claim=row
    result=panels.certify(a,b,p,r,d,m,o)
    target='stable' if b<=410 or a>=719 else 'unstable' if a>=411 and b<=717 else 'open'
    if result!=target or result!=claim:raise ArithmeticError((row[:2],result,target,claim))
    if result=='open':
        if (a,b) not in [(410,411),(717,719)]:raise ValueError('transition')
        folds.fold(*row[:-1])
 return f.getvalue()
def outer(row):
 import outer,tail_test
 f=io.StringIO()
 with contextlib.redirect_stdout(f):
    outer.panel(*row)
    tail_test.spectrum(*row[:4],4,155,40)
 return f.getvalue()
def launch(job):
 return (inner if job[0]=='L' else outer)(job[1])
def main():
 t=time.perf_counter()
 print('continuation',platform.platform(),platform.python_version(),next(l for l in open('/proc/cpuinfo') if 'model name' in l),flush=True)
 cc=['g++','-std=c++17','-O3','-march=native','-ffp-contract=off','-fno-fast-math','-fPIC','-shared','box.cpp','-o','box.so']
 print(*cc,flush=True)
 subprocess.run(cc,check=True)
 import join
 L,R=json.loads(Path('atlas.json').read_text())
 join.connect(L,R)
 jobs=[('L',row) for row in L]+[('H',row) for row in R]
 n=int(os.environ.get('SCHUBART_WORKERS','6'))
 print('jobs',len(jobs),'workers',n,flush=True)
 with mp.get_context('fork').Pool(n) as pool:
    for s in pool.imap_unordered(launch,jobs):print(s,end='',flush=True)
 print('PASS 41 inner and 9 outer panels, bridge, two folds and tail',time.perf_counter()-t,'seconds',resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,'max child KiB')
if __name__=='__main__':main()
