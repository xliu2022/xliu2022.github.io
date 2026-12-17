#include <cinttypes>
// A second verifier for the right side. Uses the decimal arithmetic of independent.cpp.
// The independent variables here are d, b (width of N), H1 (width of A1) and g2.
#define ARITHMETIC_ONLY
#include "independent.cpp"
bool exclude_right(Box y){
 R d=y[0],b=y[1],h=y[2],g=y[3];
 R l=d-b,t=2*d-b,f=1-2*d;
 if(!l.narrow(span(R(270)/1000,R(370)/1000))||!t.narrow(span(R(714)/1000,R(765)/1000)))return true;
 R v=l-h,r=f-g;
 if(!v.narrow(span(R(1)/6,l))||!r.narrow(span(0,f)))return true;
 R D=d*(d/2-b),B=D+b*l,C=l*d*d/2;
 if(lt(D,f/6)||lt(v*f,D)||lt(K,d*B)||lt(B,R(7)/100))return true;
 if(lt(f*(C+d*D-K),sq(D))||lt(K+J,C+(b-R(1)/6)*D+l*f/6))return true;
 R X=0,upper=0,lower=0;
 if(goal==4){
   if(lt(g*v+2*g*r,D))return true;
   R denom=b+h; if(denom.a<=0)return false;
   R size=pos(g-R(1)/12),cap=12*J*pos(2*g-R(1)/6)*pos(3*K-B)*size;
   X=span(0,low(srmax(cap)/denom,size*pos(v-R(1)/6)));
   upper=pos(v-R(1)/12)*12*J;lower=12*J*pos(g-R(1)/6);
 }
 R C2=sq(2*d-v)/2-b*d;
 R D2=v*(2*d-v)-C2,Y=D-g*v+X;
 if(!Y.narrow(span(r/6,low(v*r,low(D2,2*v*(h+b)-D)))))return true;
 if(goal==5){
   if(lt(r,R(1)/12))return true;
   if(lt(2*sq(r),Y)&&lt(R(62)/1000,h+b)&&lt(v,R(333)/1000))return true;
 }
 R E=pos(D2-Y);
 if(lt(r*(v*C2+(v+g)*Y+lower-K),Y*Y))return true;
 if(lt(K+high(J,upper),v*C2+g*Y+(v*r-Y)/6))return true;
 R F=C+(h+b-g)*D+g*g*v-v*C2;
 if(lt(F+pos(v-g)*X+upper,0)||lt(g*X+lower,F))return true;
 R z=low(g,R(1)/12),rho=pos(2*g-v)/2,loss=2*sq(rho)*(v+rho)/v;
 R N=low(z*(2*v-z)/2,low((z+rho)*(2*v-z-rho)/2,f*(2*v-f)/2)-loss);
 return lt(v*v*v+27*r*pos(0-N),27*z*E);
}
void prove_right(Box y,int depth=0){
 ++cells;
 if(exclude_right(y))return;
 if(depth>146){for(R i:y)fprintf(stderr," %.10f",double(i.a)/scale);exit(1);}
 int i=0;const int w[4]={9,5,4,2};
 for(int k=1;k<4;k++)if((y[i].b-y[i].a)*w[i]<(y[k].b-y[k].a)*w[k])i=k;
 Z m=y[i].a+(y[i].b-y[i].a)*51/100;
 Box t=y;t[i].b=m;y[i].a=m;prove_right(t,depth+1);prove_right(y,depth+1);
}
int main(){
 for(goal=4;goal<=5;goal++){
   cells=0;
   prove_right({span(R(377)/1000,R(469)/1000),span(R(15)/1000,R(1)/5),span(0,R(21)/100),
                span(goal==4?R(1)/12:R(0),R(246)/1000),R(0)});
   printf("PASS independent right side %d nodes %" PRIu64 "\n",goal-3,cells);fflush(stdout);
 }
}
