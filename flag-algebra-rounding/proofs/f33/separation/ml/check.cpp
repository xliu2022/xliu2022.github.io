#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
using namespace std;
using I=long long;
using L=__int128_t;
const I S=1000000000000LL;
const int N=5;
struct F {
 I c=0,x[N]={},e=0;
 F(I y=0): c(y*S) {}
 I d() const {I r=e; for(auto a:x) r+=abs(a);return r;}
 I lo()const{return c-d();} I hi()const{return c+d();}
};
F pt(I y){ F a;a.c=y;return a;}
// The digits before and after the decimal point are consumed as written.
template<char... ch> F operator ""_q(){
 I z=0,d=0;
 for(char c:{ch...}){
  if(c=='.'){ assert(!d); d=1; continue; }
  assert('0'<=c && c<='9'); z=10*z+(c-'0');d*=10;
 }
 assert(d>0 && S%d==0);
 return pt(z*(S/d));
}
I checked(L z){assert(-L(1LL<<62)<z && z<L(1LL<<62));return (I)z;}
F box(I l,I u){F a;a.c=(u+l)/2;a.e=max(a.c-l,u-a.c);return a;}
F operator+(F a,F b){a.c+=b.c;for(int i=0;i<N;i++)a.x[i]+=b.x[i];a.e+=b.e;return a;}
F operator-(F a){a.c=-a.c;for(auto&x:a.x)x=-x;return a;}
F operator-(F a,F b){return a+(-b);}
F operator*(F a,F b){
 F z;z.c=checked(L(a.c)*b.c/S);
 for(int i=0;i<N;i++)z.x[i]=checked((L(a.c)*b.x[i]+L(b.c)*a.x[i])/S);
 z.e=checked((L(a.d())*b.d()+L(abs(a.c))*b.e+L(abs(b.c))*a.e)/S+N+2);
 return z;
}
F sq(F a){return a*a;}
F high(F a,F b){if((a-b).lo()>=0)return a;if((b-a).lo()>=0)return b;return box(max(a.lo(),b.lo()),max(a.hi(),b.hi()));}
F low(F a,F b){return -high(-a,-b);}
F pos(F a){return high(a,0);}
F root(F a){
 // Evaluate an upper tangent at p/S. The tangent is valid for every p>0.
 L w=L(max<I>(a.c,a.hi()/2))*S;
 I p=1,u=1LL<<60;
 while(u-p>1){
   I m=(p+u)/2;
   if(L(m)*m<=w)p=m;
   else u=m;
 }
 F z;z.c=checked((L(a.c)*S+L(p)*p)/(2*p));
 for(int j=0;j<N;j++)z.x[j]=checked(L(a.x[j])*S/(2*p));
 z.e=checked(L(a.e)*S/(2*p)+N+2);
 return z;
}
const I R0=6400000000LL,H0=17500000000LL;
F O=.00259_q,J=.00332_q;
bool audit(const array<F,N>&w){
 auto [a,t,n,v,y]=w;
 F l=1-a-t,m=t-n,b=a-v,k=l-y;
 if(min({b.hi(),(.25_q-v-y).hi(),(.4564_q-a-n).hi(),(a+n+pt(R0)-.415_q).hi(),(J-v*y).hi()})<0)return true;
 if((a+m-.4086_q).hi()<0 || (m-.232_q).lo()>0 || (m-.153_q).hi()<0)return true;
 F shape=sq(a-.24575_q)+.5_q*sq(t-.37530_q)+.5_q*sq(high(0,high(2*n-t,t-2*n-.018_q)));
 F E0=.00086_q-shape;
 if(E0.hi()<0)return true;
 F h=pt(min(H0,(.25_q-v-y).hi()));
 F P=n*(2*t-n),X=.16816_q,W=.002_q*sq(a),D0=.00306_q;
 F slope=.23_q*(a+n+t)+.825_q*y;
 for(int bin=0;bin<2;bin++){
   F gcap=bin?.0064_q:.0028_q,rcap=bin?.0036_q:.0064_q;
   F r=pt(min({rcap.c,(.45_q-a-n+gcap).hi(),(.45_q-a-n).hi()/2+R0/2+1}));
   if(r.c<0 || (a+n+rcap-.415_q).hi()<0)continue;
   F AA0=b*v*(.5_q*sq(pos(.2406_q-m+.5_q*h))+m*r);
   F rest=y.hi()<=F(.06_q).c?.000060_q:.000117_q;
   F C=a*P*r*.5_q+rest+.000026_q+.000008_q+gcap*(.92_q*J+.76_q*sq(y)+.02645_q*v);
   for(int j=0;j<3;j++){
   F h1=j==1?h:0,h0=j==0?h:0;
   F R=P-O-t*h1-n*h0;
   F NN=n*n+2*r*h1+r*r;
   F q=R*X-NN*(k-X),d=R+NN;
   F V=high(m+l-2*(n-h1),2*(n+b)-2*(n-h1)*low(1,pos((l-.23_q-y)*4.34782608695_q)));
   F A=R-O-h0*(m+y)-r*(V+2*y+3*r);
   F B=2*(n-h1)+h0;
   F D=m-h0-n+h1+y-h0-r;
   F X0=.19_q;
   F H=(A-B*X)*(k-X)-B*sq(X-X0);
   F Hx=2*B*X0-A-B*k;
   F Z=.25_q*(2*k+B-2*D);
   F Hz=low(A-2*k*D-2*sq(Z),A-2*k*D-2*sq(Z+1.5_q*y)+(4*k-2*D)*y+4*sq(y));
   F Zcost=low(high(-Hz,d)*D0,low(pos(-Hz)*D0+pos(d+Hz)*b*y,low(d*D0+pos(-Hz-d)*v*y,(pos(-Hz)*v+d*b)*y)));
   F GK=(y*y*y*.25_q+sq(h1+r)*(n+r)+.5_q*h1*sq(n+r)+sq(r+h)*(y+h)+.5_q*r*sq(y+h))*(m+k);
   F F0=q*b+H*v-AA0-GK-C-Zcost-gcap*pos(high(q,H));
   F C1=root(W*(v*sq(Hx)+b*sq(d))),C2=root(W*v*sq(Hx));
   F B1=F0-C1-pos(slope-250*C1)*E0;
   F B2=F0-C2-b*d*pos(X-l+.23_q)-pos(slope-250*C2)*E0;
   if(max(B1.lo(),B2.lo())<=10000000)return false;
   }
 }
 return true;
}
long long nodes=0;
void run(array<F,N> w){
 nodes++;
 if(audit(w))return;
 I scale[N]={5,7,4,1,3};
 int z=0;
 for(int i=1;i<N;i++)if(w[i].x[i]*scale[i]>w[z].x[z]*scale[z])z=i;
 if(w[z].x[z]<=10000) {
  puts("unresolved");
  for(auto x:w)printf("%lld ",x.c);
  printf("nodes %lld\n",nodes);
  exit(1);
 }
 I dx=w[z].x[z]=(w[z].x[z]+1)/2;
 w[z].c-=dx;run(w);
 w[z].c+=2*dx;run(w);
}
int main(){
 array<F,N> w;
 F l[N]={.22825_q,.35689_q,.1433_q,0,0},u[N]={.26325_q,.39371_q,.223_q,.25_q,.25_q};
 for(int i=0;i<N;i++){w[i].c=(l[i].c+u[i].c)/2; w[i].x[i]=(u[i].c-l[i].c)/2; assert(w[i].lo()==l[i].c && w[i].hi()==u[i].c);}
 run(w);
 printf("PASS %lld\n",nodes);
}
