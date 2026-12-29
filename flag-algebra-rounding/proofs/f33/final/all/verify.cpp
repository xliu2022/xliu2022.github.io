#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <algorithm>
#include <array>
#include <cassert>
using namespace std;
using I=long long; using J=__int128;
constexpr I S=100000000000LL;
template<char... c> constexpr I operator""_q(){
 I n=0,d=0;for(char x:{c...})if(x=='.')d=1;else{n=n*10+(x-'0');d*=10;}return n*(S/(d?d:1));
}
constexpr I p(I x){return max(x,0LL);}
inline I cv(J x){assert(x>-9000000000000000000LL&&x<9000000000000000000LL);return I(x);}
inline I m(I x,I y){return cv(J(x)*y/S)-1;}
inline I M(I x,I y){return cv(J(x)*y/S)+1;}
inline I d(I x,I y){assert(y>0);return cv(J(x)*S/y)-1;}
inline I D(I x,I y){assert(y>0);return cv(J(x)*S/y)+1;}
inline I sq(I x){assert(x>=0);I y=sqrt((double)x*S);while(J(y)*y>J(x)*S)--y;while(J(y+1)*(y+1)<=J(x)*S)++y;return y;}
struct T{I l,h;};
constexpr I C=.56_q,s=.0028_q,Z=.000325_q,cut=.01_q;
struct P{I x,X,v,V,mc,cr,pl,loss,tl,th,av,w,L;};
struct A{I l,h,r,R,k,K,p0,p1;};
A pack(T a){
 return {a.l,a.h,m(.000625_q,a.l),M(.000625_q,a.h),63.945_q-360*(M(a.h,.0755_q)-m(.23_q,s)),63.945_q-360*(m(a.l,.0755_q)-M(.23_q,s)),a.h<=.238_q?.01143_q:.01124_q,a.h<=.238_q?.0648_q:.064_q};
}
I bonus(I u,I w,bool hi){
 if(!w)return 0;
 I t=hi?p(d(m(2.14_q,u),.0153966_q)):D(M(2.14_q,u),.0153966_q);
 I b=S;
 for(int j=6;j>=2;--j)b=S+(hi?(M(t,b)+j-1)/j:m(t,b)/j);
 if(hi)return M(2.14_q/804+1,M(w,D(b,S+m(t,b))));
 return p(m(2.14_q/804,m(w,d(b,S+M(t,b)))));
}
P node(A a,T b){
 I x=b.l,X=b.h,u=p(m(x,a.l)),U=M(X,a.h);
 I v=min({.081_q,d(.00252_q,U),max(.002_q,.25_q-U)});
 I V=min({.081_q,u?D(.00252_q,u):S,max(.002_q,.25_q-u)});
 I w=p(S-d(u,.1276_q)),wl=p(S-D(U,.1276_q));w=M(w,w);wl=p(m(wl,wl));
 I mc=M(82.8_q,M(.75_q,M(V,V))+2*min(.00252_q,M(U,V))+.0006_q+M(s,4*V+3*s));
 I pl=max({0LL,x-.55075_q,.55074_q-X}),ph=max({0LL,X-.55074_q,.55075_q-x});
 I cp=p(m(.006791_q,m(pl,pl))),cP=M(.006791_q,M(ph,ph));
 I cr=X<=.78_q?0:p(m(x,d(cp,V)));
 I fee=X<=.445_q?.000188_q:0;
 I Plo=X<=.78_q?p(d(d(cp,a.h)+bonus(U,wl,false)-fee,2*a.R)):0;
 I Phi=X<=.78_q?D(D(cP,a.l)+bonus(u,w,true)-fee,2*a.r):0;
 I dl=p(m(sq(p(d(m(C,x),a.h))),S-X)),dh=M(1+sq(D(M(C,X),a.l)),S-x);
 I loss=min(M(82.8_q,.77_q-u),a.K),ls=min(m(82.8_q,.77_q-U),a.k);
 auto factor=[](I t){return .78_q+min(.07_q,p(.58_q-t))+min(.14_q,p(.47_q-t)*98/100);};
 I tl=dh>0?p(m(factor(X),min(d(m(v,dl),a.R),d(ls-2*Phi,2*dh)))):0;
 I th=loss<=2*Plo?0:p(M(factor(x)+1,min(D(M(V,dh),a.r),dl<.001_q?10000_q:D(loss-2*Plo,2*dl))));
 I av=M(M(V,V),V);
 return {x,X,v,V,mc,cr,Plo,loss,tl,th,av,w,x>=.285_q?M(15.69_q,90*av):0};
}
struct Edge{I g,h,H;};
I mixed(const P&x,const P&y){
 return M(15.69_q,135*x.av+90*y.av+360*M(Z,M(3.75_q,x.V)+2*y.V));
}
I extra(const P&x,const P&y){
 if(x.x>=.285_q)return x.L;
 if(y.x>=.445_q)return M(15.69_q,450*x.av);
 return 0;
}
Edge edge(A a,const P&x,const P&y,T b){
 I h=p(min(x.x,y.x)-b.h),H=min(x.X,y.X)-b.l;
 if(H<0||b.l>S-max(x.x,y.x))return {S,-1,-1};
 I h0=m(h,a.l),H0=M(H,a.h);
 I a1=m(a.l,p(S-max(x.X,y.X)-b.h));
 I G=360*(a.p0+m(a.p1,p(a1-s)))-M(9.522_q,H0)-M(4.28_q,M(x.w,y.w));
 I X=G-x.mc-mixed(x,y),Y=G-y.mc-mixed(y,x);
 I gx=m(X,X>0?p(m(a.l,p(x.x-y.X)+b.l)):M(a.h,p(x.X-y.x)+b.h));
 I gy=m(Y,Y>0?p(m(a.l,p(y.x-x.X)+b.l)):M(a.h,p(y.X-y.x)+b.h));
 I cc=p(h-M(x.X,y.X));
 I g=gx+gy+2*m(2.448_q,m(h0,p(h0-s)))+2*m(C,m(cc,cc))+x.cr+y.cr;
 g-=M(H0,M(a.R,M(x.th,x.th)+M(y.th,y.th))+extra(x,y)+extra(y,x));
 I corr=clamp(m(4.3_q,m(y.x-x.X,y.x>x.X?a.l:a.h)),-.2_q,.2_q);
 I cf=S+m(2*corr,corr>0?d(y.v,x.V+y.v):D(y.V,x.v+y.V));
 return {g<=0?g:m(d(g,x.V+y.V),cf),h,H};
}
using Box=array<T,6>;
bool good(const Box&w, bool two){
 auto a=pack(w[0]);P x=node(a,w[1]),y=node(a,w[2]);
 if(two&&max(x.X,y.X)<=cut){assert(x.th==0&&y.th==0);return true;}
 auto e=edge(a,x,y,w[3]);
 if(e.H<0)return true;
 if(two)return e.g>0;
 P z=node(a,w[4]);
 auto f=edge(a,x,z,w[5]);
 if(f.H<0)return true;
 if(y.X<z.x)return true;
 I l=p(e.h+f.h-x.X),u=min(e.H,f.H),b=M(y.X,z.X);
 if(l>u)return true;
 if(!u||x.loss<=y.pl+z.pl)return true;
 I r=clamp(b,l,u);
 I alpha=M(a.h,p(x.loss-y.pl-z.pl));
 I beta=p(m(x.tl*2,sq(p(m(m(C,a.l),l)))));
 I rhs=max({M(alpha,l)-m(beta,p(l-b)),M(alpha,r)-m(beta,p(r-b)),M(alpha,u)-m(beta,p(u-b))});
 return p(e.g)+p(f.g)>2*rhs;
}
I rec(Box w,bool two){
 if(good(w,two))return 1;
 int b=0;I m=0;
 constexpr I factors[6]={2,3,2,3,2,3};
 for(int i=0;i<(two?4:6);i++){I x=(w[i].h-w[i].l)*factors[i]; if(x>m){m=x;b=i;}}
 if(m<5000){for(auto t:w)printf("%lld %lld ",t.l,t.h);puts("unresolved");fflush(stdout);exit(2);}
 auto z=w;z[b].l=w[b].h=(w[b].h+w[b].l)/2; return rec(w,two)+rec(z,two);
}
int main(int argc,char**argv){
 I total=0; int start=argc>=2?atoi(argv[1]):0,end=argc>=3?atoi(argv[2]):1000;
 #pragma omp parallel for schedule(dynamic,1) reduction(+:total)
 for(int n=start;n<end;n++){T x{n*.001_q,(n+1)*.001_q};
 I count=0; const I cuts[]={0,cut,.285_q,.445_q,.78_q,S};
 for(T a:{T{.232_q,.238_q},T{.238_q,.26_q}})for(int yi=1;yi<=5;++yi){T y{cuts[yi-1],cuts[yi]},b{0,min({.5_q,x.h,y.h,S-x.l,S-y.l})};
 count+=rec({a,x,y,b,y,b},true);for(int zi=1;zi<=yi;++zi){T z{cuts[zi-1],cuts[zi]},c{0,min({.5_q,x.h,z.h,S-x.l,S-z.l})};count+=rec({a,x,y,b,z,c},false);}}
 printf("PASS %d %lld\n",n,count);fflush(stdout);total+=count;} printf("Total %lld\n",total);}
