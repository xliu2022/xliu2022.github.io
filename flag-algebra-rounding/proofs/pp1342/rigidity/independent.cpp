#include <cinttypes>
// Independent decimal-grid certificate. Work with (l,d,g) rather than (t,d,g).
// In the second pass use E=D-Y and linear bounds in E, no choice of Y endpoint.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cassert>
#include <cstdint>
#include <cstdlib>
using namespace std;
using Z=int64_t;
using W=__int128_t;
constexpr Z scale=1000000000000LL;
Z fl(W num, Z den=scale) {
 assert(den>0 && num>=-W(den)*1024*scale && num<=W(den)*1024*scale);
 return num/den-(num%den<0);
}
struct R {
 Z a,b;
 R(Z n=0):a(n*scale),b(n*scale){}
 R(Z l,Z r):a(l),b(r){}
 bool narrow(R other) {
   a=max(a,other.a);b=min(b,other.b);return a<=b;
 }
};
R operator+(R x,R y){return {x.a+y.a,x.b+y.b};}
R operator-(R x,R y){return {x.a-y.b,x.b-y.a};}
R operator*(R x,R y){
 W A=W(x.a)*y.a,B=W(x.a)*y.b,C=W(x.b)*y.a,D=W(x.b)*y.b;
 return {fl(min(min(A,B),min(C,D))),-fl(-max(max(A,B),max(C,D)))};
}
R operator/(R x,R y){
 assert(y.a>0);return {fl(W(x.a)*scale,x.a>0?y.b:y.a),-fl(-W(x.b)*scale,x.b>0?y.a:y.b)};
}
R high(R x,R y){return {max(x.a,y.a),max(x.b,y.b)};}
R low(R x,R y){return {min(x.a,y.a),min(x.b,y.b)};}
R pos(R x){return high(0,x);}
R sq(R x){return pos(x*x);}
R span(R x,R y){return {x.a,y.b};}
bool lt(R x,R y){return x.b<y.a;}
bool inside(R x,int lo,int hi){return x.a>=lo*(scale/1000)&&x.b<=hi*(scale/1000);}
R srmax(R x){
 Z h=sqrt(double(max(x.b,Z(0)))*scale)+2;
 while(W(h)*h<W(x.b)*scale)++h;
 return {h,h};
}
using Box=array<R,5>;
const R K=R(33139431666,33139500000),A=3*K,J=R(2885000,2885000);
uint64_t cells;
int goal;
bool test(const Box &xy){
 auto [l,d,g,k,c]=xy;
 R t=d+l,s=1-t,f=s-g;
 if(!t.narrow(span(R(66)/100,R(785)/1000))||f.b<0)return true;
 R V=sq(s*t)-4*s*K;
 if(V.b<0)return true;
 R B=span(R(7)/100,low(l*s,K/d));
 if(!B.narrow((s*t+span(-1,1)*srmax(V))/2))return true;
 R C=l*sq(d)/2;
 if(lt(C+f*sq(l+g)/4,K))return true;
 R Y=span(high(f/6,B-g*l),low(l*f,B-g/6));
 if(Y.a>Y.b || lt((A-B)*(A-Y),sq(pos(l*d-A))))return true;
 if(goal==1)return inside(t,710,780)&&inside(l,250,500)&&inside(g,0,225);
 R D=d*(2*l-d)/2,b=low(g,R(1)/12);
 R q=b*(l-R(1)/6)+g/6, loss=2*J*pos(6*g-1);
 if(!Y.narrow(span(0,low(D,B-q))))return true;
 if(!Y.narrow(span(0,(C+loss-d*q)/(d-g))))return true;
 if(g.b<=scale/12 && !Y.narrow((C-d*g*l)/(d-g)))return true;
 if(lt(f*(C+loss+(l+g)*Y-K),sq(Y)))return true;
 if(goal==3){
  if(!Y.narrow(D))return true;
  R e=sq(d)*(l+g-d)/2,P=12*J;
  if(lt(e+P*l,0)||lt((A-B)*pos(2*g-R(1)/6)*pos(g-R(1)/12)*P,sq(pos(e-loss))))return true;
  if(lt(f*(C+loss+(l+g)*Y-K),sq(Y))||lt(K+J+P*l,C+g*Y+(l*f-Y)/6))return true;
  if(!inside(g,15,200))return false;
  if(g.b<=scale/12)return inside(t,714,765)&&inside(l,270,370)&&inside(d,377,469);
  return inside(t,714,742)&&inside(l,270,335)&&inside(d,395,469)&&inside(f,60,205)&&inside(d+R(4)/1000-l-g,1,5);
 }
 if(!k.narrow(span(0,l))||!c.narrow(span(0,f)))return true;
 R r=pos(2*g-l)/2,m=b+c,pen=2*sq(r)*(l+r)/l;
 R N=low(m*(2*l-m)/2,low((m+r)*(2*l-m-r)/2,s*(2*l-s)/2)-pen);
 R E=pos(D-Y),xx=sq(l-k),R0=xx/4,free=f-c;
 if(lt(k*R0,m*E+c*N))return true;
 auto drop=[&](R gain,R factor){
    R h=R0-gain,coef=m-factor*k;
    if(coef.a>=0&&h.b<0&&N.a>0)return true;
    return lt(k*h,coef*E+c*N);
 };
 if(drop(D-c*l-free*(k/4+pos(l-d)),1))return true;
 if(lt(l,d)){
   R w=pos(D-l*c-free*(2*l+k)/3);
   if(drop(D-c*l-free*k+low(xx/36,w*(d-l)/l),d/l))return true;
 }
 return false;
}
void explore(Box x,int depth=0){
 ++cells;
 if(test(x))return;
 if(depth>145){for(R v:x)fprintf(stderr," %.12f",double(v.a)/scale);fprintf(stderr,"\n");exit(1);}
 int j=0;const int weight[5]={10,13,10,1,1};
 for(int i=1;i<(goal==2?5:3);i++)
   if((x[i].b-x[i].a)*weight[i]>(x[j].b-x[j].a)*weight[j])j=i;
 Z split=x[j].a+(x[j].b-x[j].a)*49/100;
 Box left=x;left[j].b=split;x[j].a=split;explore(left,depth+1);explore(x,depth+1);
}
// The suffix bound uses tail length x=s-e instead of s.
bool endpoint(R e,R a,R x){
 R s=e+x,d=R(307)/1000,l=1-d-s;
 if(s.a>scale*34/100||s.b<scale*215/1000||lt(l,a)||lt(e,a))return true;
 R V=e*low(sq(e)/6,9*sq(pos(e-a))/8),T=V+a*(sq(1-e-a)/2-d*x);
 R cap=R(19883)/600000;
 if(lt(T,cap))return true;
 return lt(e*(T-cap),d*(a*(R(7)/100-x*l-e*a)-V));
}
void edge(R e,R a,R x,int depth=0){
 ++cells;if(endpoint(e,a,x))return;
 assert(depth<95);
 R &arg=depth%3==0?e:depth%3==1?a:x;
 R old=arg; Z m=(arg.a+arg.b)/2;
 arg.b=m;edge(e,a,x,depth+1);arg={m,old.b};edge(e,a,x,depth+1);
}
#ifndef ARITHMETIC_ONLY
int main(){
 R v=span(0,R(34)/100);edge(v,v,v);
 printf("endpoint, %" PRIu64 " nodes\n",cells);
 for(goal=1;goal<=3;goal++){
   cells=0;
   explore({span(R(1)/6,R(48)/100),span(R(307)/1000,R(474)/1000),goal==1?v:span(0,R(225)/1000),span(0,R(48)/100),span(0,R(29)/100)});
   printf("PASS independent %d, %" PRIu64 " nodes\n",goal,cells);fflush(stdout);
 }
}
#endif
