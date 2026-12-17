from twist import *
import contextlib,io
def reject(G,name):
 try:
    with contextlib.redirect_stdout(io.StringIO()):twist(G)
 except ValueError as ex:print('REJECT',name,str(ex));return
 raise ArithmeticError('accepted '+name)
G=read()
reject([f.degree(1) for f in G],'erase all twist terms')
bad=read();bad[0].z[(1,)]=B(1)
reject(bad,'break reflection')
bad=read();bad[0].z[(0,)]=B(3)
reject(bad,'nonelliptic trace')
bad=read();bad[0].z[(0,)]=-bad[2][(2,)]
reject(bad,'fourth order resonance')
# canonical rotations with independent angle shears J_1 and 2 J_2.
# For q=e+ebar and p=i(e-ebar) one has J=2 e ebar.
F=[None]*4
for i,c in enumerate([B(1)/3,B(2)/5]):
 s=(1-c*c).sqrt();q=var(i);p=var(i+2);a=(q*q+p*p)*(i+1)/2
 F[i]=(c-s*a)*q+(s+c*a)*p
 F[i+2]=(c-s*a)*p-(s+c*a)*q
T=twist(F)
need(T[0,0].contains(2) and T[1,1].contains(4) and T.det().contains(8),'positive control')
print('PASS analytic test map and four corruptions')
