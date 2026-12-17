"""Finite exact arithmetic stress tests for both arithmetic backends, separate from proof."""
import ctypes as ct, random, math, tempfile, subprocess, time
from pathlib import Path
from fractions import Fraction as F
def run():
 started=time.perf_counter()
 for second in [False,True]:
    src=Path('box.cpp').read_text()
    before=src[:src.index('// Midpoint')]
    spec=Path('endpoints.inc').read_text() if second else src[len(before):src.index('constexpr int D')]
    cpp=before+spec+"""
extern "C" int check(double a,double b,double c,double d,double* result) {
 try{
  SETUP
  I ans[]={x+y,x-y,x*y,x.inv(), z.rsqrt()};
  int i=0;
  for(I t : ans) {auto u=OUTPUT;result[i++]=u.x;result[i++]=u.r;}
  return 0;
 }catch(...){return 1;}
}
"""
    setup='Guard guard; I x=I::make(a,b), y=I::make(c,d), z=a>0?x:-x;' if second else 'I x(a,b), y(c,d),z=a>0?x:-x;'
    cpp=cpp.replace('SETUP',setup).replace('OUTPUT','t.out()' if second else 't')
    with tempfile.TemporaryDirectory() as d:
      p=Path(d)/'check.cpp';p.write_text(cpp)
      so=p.with_suffix('.so')
      subprocess.run(['g++','-std=c++17','-O3','-march=native','-ffp-contract=off','-fno-fast-math','-fPIC','-shared',p,'-o',so],check=True)
      f=ct.CDLL(str(so)).check
      f.argtypes=[ct.c_double]*4+[ct.POINTER(ct.c_double)]
      out=(ct.c_double*10)()
      rng=random.Random(4411)
      for i in range(12000):
        a=(-1)**i*rng.choice([1.0001e-5,99999.,1.,math.ldexp(1+rng.random(),rng.randint(-15,14))])
        b=abs(a)*rng.choice([0.,.49999999999,2.**-54,rng.random()/2])
        c=rng.choice([-a,math.nextafter(-a,0),0.,5e-324,-5e-324,rng.uniform(-50,50)])
        r=rng.choice([0.,5e-324,1.0,abs(c)*rng.random()])
        if f(a,b,c,r,out):raise ArithmeticError('input')
        A,B,C,D=map(F,[a,b,c,r])
        x=[A-B,A+B];y=[C-D,C+D]
        exact=[[x[0]+y[0],x[1]+y[1]],[x[0]-y[1],x[1]-y[0]],[u*v for u in x for v in y],[1/v for v in x]]
        for k in range(5):
            m,w=map(F,out[2*k:2*k+2]);l,h=m-w,m+w
            ok=l<=min(exact[k]) and max(exact[k])<=h if k<4 else (h>=0 and max(l,0)**2*(abs(A)+B)<=1 and h*h*(abs(A)-B)>=1)
            if w<0 or not ok:raise ArithmeticError((i,k,a,b,c,r))
      print('PASS', 'SSE endpoints' if second else 'midpoint radius',12000*5,'enclosures')
 print('seconds',time.perf_counter()-started)
if __name__=='__main__':run()
