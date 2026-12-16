// Exhaustive rational interval proof for the two rooted estimates.
// Masses are in thousandths. Heights use 4*N^3 and rooted values use 4*N^5.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
using I=int64_t;
using Z=__int128_t;
using namespace std;
constexpr I N=1000, N2=N*N, N3=N*N2, N5=N3*N2;
I sq(I a){return a*a;} I cube(I a){return a*a*a;} I fourth(I a){return sq(sq(a));}
I height(I x,I a) {
 a=min(a,x);
 return 2*a<=x?12*a*a*(x-a):3*a*x*x;
}
I inside(I x,I A,I a,I m,I h) {
 return 288*a*fourth(min(m,A))/25+1+10*min(min(h,3*cube(m))*sq(A),h*sq(m));
}
I envelope(I a,I t,I h) {
 I z=0;
 for(I r=5;r<=15;r++) {
  Z w=Z(120)*a*fourth(t)*(r-1)*(r-2)+Z(10)*h*t*t*r*r*(r==15?r:r-1);
  z=max(z,(I)(w/cube(r))+1);
 }
 return z;
}
struct Row {I boxes=0,live=0,maxm=0,maxb=0,mina=N,spare=4*N5;};
int main(){
 for(int step=1;step<=2;step++){
  vector<Row> rows(565);
  #pragma omp parallel for schedule(dynamic)
  for(I l=435;l<565;l++) {
   auto& row=rows[l]; I x=l+1,y=N-l;
   I dist=max(I(0),max(l-500,500-x));
   I e=750000-180*sq(dist); // one billionth
   I target=4*(217000000-20*e)*(N5/1000000000);
   I M=step==1?x:245, V=step==1?y:245;
   for(I a=0;a<x;a++){
    I A=x-a,ha=height(x,a+1),IA=inside(x,A,a+1,M,ha);
    I upper=min(y-1,a+1+24);
    for(I b=0;b<=upper;b++){
     ++row.boxes;
     I B=y-b,hb=height(y,b+1);
     I rest=target-IA-inside(y,B,b+1,V,hb)-envelope(b+1,A,hb);
     if(envelope(a+1,B,ha)<rest)continue;
     ++row.live;
     row.mina=min(row.mina,a);row.maxm=max(row.maxm,A);row.maxb=max(row.maxb,b+1);
     if(step==2){
      I critical=4*N3*(5200+45*(x-500))/100000; // 0.052 + 0.45*(x-0.5)
      row.spare=min(row.spare,rest-envelope(a+1,B,critical));
     }
    }
   }
  }
  Row s;
  for(auto& r:rows){
   s.boxes+=r.boxes;s.live+=r.live;s.maxm=max(s.maxm,r.maxm);
   s.maxb=max(s.maxb,r.maxb);s.mina=min(s.mina,r.mina);s.spare=min(s.spare,r.spare);
  }
  cout<<"Pass "<<step<<" boxes "<<s.boxes<<" surviving "<<s.live<<" min internal degree "<<s.mina<<"/1000 max internal nondegree "<<s.maxm<<"/1000 max crossing degree "<<s.maxb<<"/1000"<<endl;
  if(step==1 && s.maxm>245)throw runtime_error("first pass");
  if(step==2){
   cout<<"Height contradiction margin >= "<<s.spare<<"/"<<4*N5<<endl;
   if(s.maxm>165||s.maxb>77||s.mina<320||s.spare<=0)throw runtime_error("second pass");
  }
 }
}
