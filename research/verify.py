from pathlib import Path
import tempfile,subprocess,sys,resource,shutil,time,hashlib,platform,os
src=Path(__file__).resolve().parent
def run():
 started=time.perf_counter()
 if (src/'SHA256SUMS').exists():
    for row in (src/'SHA256SUMS').read_text().splitlines():
        h,f=row.split('  ',1)
        if hashlib.sha256((src/f).read_bytes()).hexdigest()!=h:raise RuntimeError('digest '+f)
    print('Manifest passed',flush=True)
 with tempfile.TemporaryDirectory() as d:
    for f in src.iterdir():
        if f.suffix in ('.py','.cpp') or f.name=='atlas.json':shutil.copy(f,d)
    print(platform.platform(),sys.version,subprocess.check_output(['g++','--version'],text=True).splitlines()[0],flush=True)
    for name in ['build','main','twist','reversal','other_root','controls','continuum','falsify']+(['diagnostic','check_physical'] if '--diagnostic' in sys.argv else []):
        print('RUN',name,flush=True)
        t=time.perf_counter()
        subprocess.run([sys.executable,'-u',name+'.py'],cwd=d,env=dict(os.environ,OPENBLAS_NUM_THREADS='1'),check=True)
        print('elapsed',time.perf_counter()-t,flush=True)
        if name=='main':
            import json,flint
            flint.ctx.prec=220
            a,b=[json.loads((x/'return.json').read_text()) for x in [src,Path(d)]]
            if len(a)!=len(b) or any(len(u)!=len(v) or any(not flint.arb(x).overlaps(flint.arb(y)) for x,y in zip(u,v)) for u,v in zip(a,b)):raise ArithmeticError('certificate mismatch')
            print('regenerated enclosures overlap stored certificate',flush=True)
 print('PASS computations, elapsed',time.perf_counter()-started,'peak child KiB including compiler',resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
if __name__=='__main__':run()
