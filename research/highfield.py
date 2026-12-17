def field(U):
 x,y,c,d,a,b,p,z,w,q=U
 u=q*q;t=u*q
 def force(m,n):
    r=(m*m+n*n).rsqrt()
    f=r*r*r
    return m*f,n*f,(m*m+n*n)*r
 h,i,_=force(x,y)
 f,g,_=force(a-u*x/2,b-u*y/2)
 j,k,r=force(a+u*x/2,b+u*y/2)
 return [r*v for v in [c*2,d*2,-h+u*u*(f-j)/2,-i+u*u*(g-k)/2,t*3*p/2,t*3*z/2,-t*(f+j),-t*(g+k),(p*p+z*z)*3/2-a*(f+j)-b*(g+k)]]
