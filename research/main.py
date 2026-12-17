from section import *
import platform,resource,json,flint
if __name__=='__main__':
 t=time.perf_counter()
 print(platform.platform(),platform.python_version(),flint.__version__,next(l for l in open('/proc/cpuinfo') if 'model name' in l))
 root()
 G=transport(5,3,200,53)
 A=stats(G)
 mons=mon(4,3)
 Path('return.json').write_text(json.dumps([[enc(z[m]) for m in mons] for z in G],indent=1)+'\n')
 print('seconds',time.perf_counter()-t,'KiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
