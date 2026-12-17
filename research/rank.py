"""Exact polynomial sanity checks for sections 22 and 23, independent of the integrator.
This assumes a symplectic quarter derivative and the reversal formula. It does
not certify that the supplied Taylor data implement them.
"""
from sympy import Matrix,diag,eye,symbols,zeros,simplify,expand,Symbol
import time
start=time.perf_counter()
def need(c,msg):
    if not c:raise ArithmeticError(msg)
S=diag(1,1,-1,-1)
def block(t):return Matrix(2,2,symbols(t+'0:4'))
A,B,C,D=map(block,'abcd')
Q=A.row_join(B).col_join(C.row_join(D))
L=Matrix(symbols('p0:4'))
# F(z,L) = (Q(Sz,L)-S Q(z,L))/2. Q is the quarter map, Q below its derivative.
J=((Q*S-S*Q)/2).row_join((eye(4)-S)*L/2)
minor=J[:,[2,3,0,4]]
def poly(x):return expand(x)
need(poly(minor.det()-B.det()*C[:,0].row_join(L[2:4,0]).det())==0,'rank minor')
print('PASS four by four fold minor = det(B) times section minor in a,L')
# Verify the determinant formula reducing det(I+M) to the lower spectral sign
# without numerical eigenvalues. Use a free generating family.
def symmetric(t):
    x,y,z=symbols(t+'0:3')
    return Matrix([[x,y],[y,z]])
U,V=symmetric('u'),symmetric('v')
# For an invertible top-left block A, Q = lower(V) diag(A,A^-t) upper(U).
# Set A=I using left multiplication by diag(A^-1,A^t), commuting with S.
Q=eye(2).row_join(U).col_join(V.row_join(eye(2)+V*U))
J0=zeros(2).row_join(eye(2)).col_join((-eye(2)).row_join(zeros(2)))
need((Q.T*J0*Q-J0).applyfunc(poly)==zeros(4),'canonical')
M=(S*(-J0*Q.T*J0)*S*Q).applyfunc(poly)
W=M[:2,:2]
h=W.trace()/2
delta=(W[0,0]-W[1,1])**2/4+W[0,1]*W[1,0]
t=Symbol('t')
# Exploit det(Q)=1 to compute the characteristic polynomial in a different way.
need(poly((Q-t*S*Q*S).det(method='berkowitz')-((t**2-2*t*h+1)**2-4*t*t*delta))==0,'polynomial')
need(poly((1+h)**2-delta-4*(eye(2)+V*U).det())==0,'minus one')
print('PASS palindromic polynomial and minus-one sign on generating chart')
# The dynamics require the minus-one guard: G=-I has isolated fixed point
# despite G^2=I on the whole section. Also exhibit a hyperbolic direction.
Z=eye(4)
Z[0,0]=Z[2,2]=0
Z[0,2]=1
Z[2,0]=-1
Z[1,3]=1
Z[3,1]=eye(2)[0,0]/8
Z[3,3]=9*Z[3,1]
test=S*Z.inv()*S*Z
need(Z.T*J0*Z==J0 and S*test*S==test.inv(),'reversible')
need(test.T*J0*test==J0 and (test-eye(4)).det()!=0 and (test**2-eye(4)).det()==0,'control')
need(test.eigenvals()=={-1:2,2:1,eye(2)[0,0]/2:1},'hyperbolic')
print('PASS reversible counterexample to dropping the -1 check on an unstable panel')
print('seconds',time.perf_counter()-start)
