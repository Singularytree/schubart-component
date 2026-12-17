// Reference interval backend. Store -infimum, supremum. All arithmetic
// on endpoints is rounded upward, including every intermediate product.
#pragma STDC FENV_ACCESS ON
static inline double upadd(double a,double b){
 asm volatile("addsd %1,%0" : "+x"(a) : "x"(b));return a;
}
static inline double upmul(double a,double b){
 asm volatile("mulsd %1,%0" : "+x"(a) : "x"(b));return a;
}
static inline double updiv(double a,double b){
 asm volatile("divsd %1,%0" : "+x"(a) : "x"(b));return a;
}
static inline double upright(double a){
 asm volatile("sqrtsd %0,%0" : "+x"(a));return a;
}
struct Guard{
 unsigned old;
 Guard():old(_mm_getcsr()){_mm_setcsr((old & ~0x6000u)|0x4000u);}
 ~Guard(){_mm_setcsr(old);}
};
struct Pair{double x,r;};
struct I{
 double l=0,h=0;
 I()=default;
 I(double a):l(-a),h(a){}
 I(double a,double b):l(a),h(b){}
 static I make(double x,double e){return {upadd(-x,e),upadd(x,e)};}
 Pair out() const {
   double x=upmul(0.5,upadd(h,-l));
   return {x,max(upadd(h,-x),upadd(l,x))};
 }
 I operator-()const{return {h,l};}
 I operator+(I b)const{return {upadd(l,b.l),upadd(h,b.h)};}
 I operator-(I b)const{return {upadd(l,b.h),upadd(h,b.l)};}
 I operator*(I b)const{
   // candidates ll, hh, lh, hl with signs for lower and upper endpoints
   return {max(max(upmul(-l,b.l),upmul(-h,b.h)),max(upmul(l,b.h),upmul(h,b.l))),
           max(max(upmul(l,b.l),upmul(h,b.h)),max(upmul(-l,b.h),upmul(-h,b.l)))};
 }
 double norm()const{return max(l,h);}
 I widen()const{return {norm(),norm()};}
 I inv()const{
    if(!(l<0 || h<0))throw 1;
    return {updiv(-1,h),updiv(-1,l)};
 }
 I rsqrt()const{
    if(!(l<0))throw 2;
    // For the upper endpoint use sqrt(roundUp(1/lo)).
    return {updiv(-1,upright(h)),upright(updiv(-1,l))};
 }
};
