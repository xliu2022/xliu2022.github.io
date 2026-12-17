#include "grid.hpp"
I maxI(I x,I y){return {max(x.l,y.l),max(x.h,y.h)};}
I minI(I x,I y){return {min(x.l,y.l),min(x.h,y.h)};}
I p(I x){return maxI(x,0);}
I sq(I x){return p(x*x);}
I hull(I x,I y){return {x.l,y.h};}
I sqrtup(I x){return root(I(max(L(0),x.h),max(L(0),x.h)))+I(1,1);}
bool neg(I x){return x.h<0;}
I K=hull(R(19883659,600000000),R(198837,6000000)),J=R(2885,1000000000),a=R(1,6),b0=R(1,12);
using Box=array<I,4>;
long long n=0;
int stage;
int test(Box z){
 auto [d,l,v,g]=z; I t=d+l,b=d-l,f=1-2*d,r=f-g;
 if(!t.trim(hull(R(714,1000),R(765,1000)))||!b.trim(hull(R(15,1000),R(200,1000)))||!v.trim(hull(a,l))||!r.trim(pos))return 1;
 I C=l*d*d*half,D=d*(l-d*half),B=D+l*b;
 if(neg(D-a*f)||neg(l*f-D)||neg(B-R(7,100))||neg(K-d*B)||neg(v*f-D))return 2;
 if(neg(C+d*D-ratio(sq(D),f)-K)||neg(K+J-C-(b-a)*D-a*l*f))return 3;
 I H=p(l-v);
 I C2=half*sq(d+H)+b*H+b*b*half;
 I D2=v*(2*d-v)-C2;
 I X=0,ep=12*J*p(g-a),err=J*p(12*v-1);
 if(stage==1){
   if(neg(g*(v+2*r)-D))return 8;
   if((d-v).l<=0)return -1;
   X=minI(p(g-b0)*p(v-a),ratio(sqrtup(p(3*K-B)*p(2*g-a)*p(g-b0)*12*J),d-v));
   X=I(0,X.h);
 }else{if(r.h<b0.l)return 8;ep=0;err=0;}
 I Y=D-g*v+X;
 if(stage==2 && neg(2*r*r-Y)&&(d-v).l>R(62,1000).h&&v.h<R(333,1000).l)return 8;
 if(!Y.trim(hull(a*r,minI(minI(v*r,D2),2*v*(d-v)-D))))return 4;
 if(neg(r*(v*C2+(v+g)*Y+ep-K)-Y*Y)||neg(K+maxI(J,err)-v*C2-(g-a)*Y-v*a*r))return 5;

 I S=(d-v*half)*sq(H)-v*b*H-v*b*b*half+b*D+g*(g*v-D);
 if(neg(g*X+ep-S)||neg(S+p(v-g)*X+err))return 6;
 I E=p(D2-Y);
 I rho=p(g-v*half),penalty=2*rho*rho*(1+ratio(rho,v));
 I base=minI(b0,g);
 I N=minI(minI(base*(v-base*half),(base+rho)*(v-(base+rho)*half)-penalty),f*(v-f*half)-penalty);
 // base+c in old expression: minimise over m>=base+U, m<=f.
 if(neg(v*v*v*R(1,27)+p(-N)*r-E*base))return 7;
 return -1;
}
int cnt[10];
void run(Box z,int dep=0){
 ++n;
 int j=test(z);
 if(j>=0){++cnt[j];return;}
 if(dep>86){for(auto x:z)cerr<<double(x.l)/M<<" ";cerr<<"nodes "<<n<<endl;exit(1);}
 int i=0;
 int wt[4]={4,4,3,1};
 for(int k=1;k<4;k++)if((z[k].h-z[k].l)*wt[k]>(z[i].h-z[i].l)*wt[i])i=k;
 L m=(z[i].l+z[i].h)/2;Box y=z;z[i].h=m;y[i].l=m;
 run(z,dep+1);run(y,dep+1);
}
int main(){
 for(stage=1;stage<=2;stage++) {n=0;
 run({hull(R(377,1000),R(469,1000)),hull(R(270,1000),R(370,1000)),hull(a,R(370,1000)),hull(stage==1?b0:I(0),R(246,1000))});
 cout<<"PASS right side "<<stage<<" nodes "<<n<<endl;
 }
}
