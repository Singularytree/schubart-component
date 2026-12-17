from models import *
def at(e,x):
 a,b,c,r=e[:4]
 t=(2000*x-a-b)/(b-a)
 need(abs(t)<1+B('1e-5'),'chart')
 def val(z):
    w=B(0)
    for k in z[::-1]:w=w*t+B(int(k))/10**15
    return w
 return [val(z) for z in c]
def ends(a,s):return [sum(B(int(k))*s**i/10**15 for i,k in enumerate(z)) for z in a[2]]
def connect(L,R):
 for cells,bound in [(L,1400),(R,540)]:
    need(cells[0][0]==0 and cells[-1][1]==bound,'range')
    for cell in cells:
        need(cell[0]<cell[1] and len(cell[2])==3 and all(len(z)==10 for z in cell[2]),'format')
    for l,r in zip(cells,cells[1:]):
        need(l[1]==r[0] and l[3]==r[3],'mesh')
        need(all(abs(x-y)<B(l[3])/2 for x,y in zip(ends(l,1),ends(r,-1))),'link')

 print('linked' ,len(L),len(R))
 b=B(7)/5
 a,L0,T=[z+rad(B(L[-1][3])/2) for z in ends(L[-1],1)]
 A=B(3)/4+(b/a)**2;k=b*L0/a**2
 U=(L0/a)**2-H-1/a-2/(a*a/4+b*b).sqrt()
 f=(-k-(k*k-A*U).sqrt())/A
 e=(L0+b*f)/a
 q=(a/b).sqrt()
 need(q>B('.48') and q<B('.54'),'join q')
 actual=[-e*a.sqrt(),-f*b.sqrt(),T*b/(a*a.sqrt())]
 expected=at(R[-1],q)
 print('bridge',q,actual,'errors',[x-y for x,y in zip(actual,expected)])
 need(all(abs(x-y)<B(R[-1][3]) for x,y in zip(actual,expected)),'bridge')
 need(all(abs(x-y)<B(R[0][3]) for x,y in zip(ends(R[0],-1),[B(2).rsqrt(),2*B(3).rsqrt(),B.pi()/(2*B(2).sqrt())])),'kepler')
