"""Independent symbolic checks of the q = 0 linearization and the count argument.
Uses SymPy 1.14.0 for exact arithmetic. No numerical fitting.
"""
from sympy import symbols, sqrt, Rational as R, Matrix, diag, eye, simplify, expand, pi
from math import gcd
from time import perf_counter
t0=perf_counter()
def need(x,msg):
    if not x:raise ArithmeticError(msg)
x,b,y,g,z=symbols('x b y g z',real=True)
nu=sqrt(3)
tau=pi/(2*sqrt(2))
# In the fixed outer angular-momentum chart b=|Z| and M=Z cross P.
M=2/nu
omega=3*M/(2*b**2)
# At the limit: x,y are projections of the constant eccentricity
# in the instantaneous frame, and the other pair is b,g.
rhs=Matrix([omega*y,-omega*x,3*g/2,3*M**2/(2*b**3)-2/b**2])
base={x:0,b:1,y:0,g:0}
need(rhs.subs(base)==Matrix.zeros(4,1),'base')
D=(b*rhs).jacobian([x,b,y,g]).subs(base)*tau
print('limiting integrated derivative over tau',D/tau)
Q0=Matrix([[0,0,-1,0],[0,1,0,0],[1,0,0,0],[0,0,0,1]])
# z stands for q^3 and Q here retains only the constant and linear terms in z.
# The four integral rows are (radial, transverse, b, g), while the
# section input order is (radial, b, transverse, g).
perm=eye(4)
perm.row_swap(1,2)
Q=Q0*(eye(4)+z*perm*D)
need(Q==Q0+z*Matrix.vstack(-D[1,:],D[2,:],D[0,:],D[3,:]),'frame and output order')
S=diag(1,1,-1,-1)
need(Q0.det()==1,'constant determinant')
def leading(sign,U):
    P=expand((U+sign*S*U*S).det())
    print('determinant at sign',sign,P)
    need(P.coeff(z,0)==0 and P.coeff(z,1)==0,'order')
    return simplify(P.coeff(z,2)/16/tau**2)
v=[leading(s,Q) for s in [1,-1]]
print('two scaled coefficients divided by tau squared',v)
need(v==[3,3],'leading')
wrong=Q0*(eye(4)+z*D)
need([leading(s,wrong) for s in [1,-1]]==[0,0],'order control')
print('REJECT misordered rows')
bad=Q.copy();bad[3,1]=-bad[3,1]
need(leading(-1,bad)!=3,'negative control')
print('REJECT outer tidal sign mutation')
# Independently count primitive pairs by inclusion-exclusion and brute force.
from itertools import product
from sympy import divisors, mobius
def eligible(n,a,b,m):
    def hits(x,d):return (x+m-1)//d-(x-1)//d
    return sum(int(mobius(d))*hits(a,d)*hits(b,d) for d in divisors(n))
ncase=0
for n in list(range(2,95))+[105,210,2310,30030,510510]:
 for m in (1,4,13,39):
    for a,b0 in [(-m,0),(3,-1),(n-7,1-n),(-31,57)]:
        cnt=eligible(n,a,b0,m)
        brute=sum(gcd(i,j,n)==1 for i,j in product(range(a,a+m),range(b0,b0+m)))
        need(cnt==brute,'inclusion exclusion')
        need(4*cnt>=m*m-4*(2*m+1)*(n.bit_length()-1),'lower bound')
        ncase+=1
print('PASS exact lattice comparisons',ncase)
print('elapsed',perf_counter()-t0)
