#include "grid.hpp"
I low(I a){return {a.l,a.l};} I high(I a){return {a.h,a.h};}
I mx(I a,I b){return {max(a.l,b.l),max(a.h,b.h)};}
I mn(I a,I b){return {min(a.l,b.l),min(a.h,b.h)};}
bool ge(I a,I b){return a.l>=b.h;}
bool bad(I a){return a.h<0;}
I full(I a,I b){return {a.l,b.h};}
I K=full(R(19883659,600000000),R(198837,6000000)),A=3*K,a=R(1,6),u=R(1,12),J=R(2885,1000000000);
I sq(I x){return mx(x*x,0);}
I pq(I x,I y,I v){return x*v - ratio(sq(v),y);} // v>=0, y>0
using Box=array<I,5>;

int mode=0;
bool check(Box box){
 I t=box[0],d=box[1],g=box[2],s=1-t,l=t-d,f=s-g;
 if(!f.trim(pos)||!l.trim(full(a,1)))return true;
 I B=full(R(7,100),mn(s*l,ratio(K,d)));
 if(B.l>B.h||bad(half*half*s*t*t-K))return true;
 // parabola on the interval of possible B
 I dis=mx(sq(s*t)-4*K*s,0); I y=high(dis); y=root(y)+I(2,2);if(!B.trim(full((s*t-y)*half,(s*t+y)*half)))return true;
 I x=mx(low(B),mn(high(B),s*t*half));
 if(bad(pq(t,s,x)-K))return true;
 I Y=full(mx(a*f,B-l*g),mn(f*l,B-a*g));
 if(Y.l>Y.h||bad(l*d*d*half+f*sq(l+g)*half*half-K))return true;
 if(bad((A-B)*(A-Y)-sq(mx(d*l-A,0))))return true;
 if(mode==0)return ge(t,R(71,100))&&ge(R(78,100),t)&&ge(l,R(25,100))&&ge(R(225,1000),g);
 // Stage 1. Bounds valid after concentrating the top clean layer.
 I b=mn(g,u),D=d*(l-d*half);
 if(!Y.trim(full(0,D)))return true;
 I Gmin=b*l+(g-b)*a, err=12*J*mx(0,g-a);
 if(d.l>g.h&&!Y.trim(full(0,mn(B-Gmin,ratio(mx(0,l*d*d*half+err-d*Gmin),d-g)))))return true;
 if(bad(B-Y-Gmin))return true;
 if(bad(l*d*d*half+err-(d-g)*Y-d*Gmin))return true; // negative part of H bounded by err

 
 if(ge(u,g)){
    if(!Y.trim(ratio(l*d*(d*half-g),d-g)))return true;
 }

 if(f.l>0&&bad(l*d*d*half+err+(l+g)*Y-ratio(sq(Y),f)-K))return true;
 // Stage 2. Original layers are pure, Y=D, use the previous bound for J.
 if(mode==2){
   I delta=d*d*half*(g-d+l),h=mx(0,g-u),P=12*J;
   if(bad(delta+l*P)||bad(mx(0,A-B)*mx(2*g-a,0)*h*P-sq(mx(0,delta-err))))return true;
   if(!Y.trim(D)||bad(Y+g*l-B))return true;
   if(f.l>0&&bad(l*d*d*half+err+(l+g)*Y-ratio(sq(Y),f)-K))return true;
   if(bad(K-l*d*d*half-(g-a)*Y-a*l*f+J+l*P))return true;
   auto btw=[](I q,int lo,int hi){return ge(q,R(lo,1000))&&ge(R(hi,1000),q);};
   if(ge(u,g))return btw(t,714,765)&&btw(l,270,370)&&btw(d,377,469)&&btw(g,15,200);
   return btw(t,714,742)&&btw(l,270,335)&&btw(d,395,469)&&btw(g,15,200)&&btw(f,60,205)&&btw(d-l-g+R(4,1000),1,5);
 }
 I c=box[3],k=box[4];
 if(!c.trim(full(0,f))||!k.trim(full(0,l)))return true;
 I r=mx(g-l*half,0),alpha=2*r*(1+ratio(r,l));
 I m=b+c;
 I N=mn(mn(m*(l-m*half),(m+r)*(l-(m+r)*half)-r*alpha),s*(l-s*half)-r*alpha);
 I rise=mx(l-d,0)+k*R(1,4);
 I loss=sq(l-k)*R(1,4)-mx(0,Y-l*c-(f-c)*rise);
 I E=mx(0,D-Y);
 // The upper bound for k*loss-m*E is nondecreasing in Y when k<=m. For the bonus use k*d<=m*l.
 if(ge(m,k))loss=sq(l-k)*R(1,4)-mx(0,mn(D,high(Y))-l*c-(f-c)*rise);
 if(ge(m*l,k*d)&&ge(d,l)){ I z=mn(D,high(Y))-l*c; I bonus=ratio((d-l)*mx(0,z-(f-c)*(2*l+k)*R(1,3)),l); loss=mn(loss,sq(l-k)*R(1,4)-z+(f-c)*k-mn(bonus,sq(l-k)*R(1,36)));}
 if(ge(-loss,R(1,10000000)) && N.l>0)return true;
 if(bad(k*loss-E*m-c*N))return true;
 
 return false;
}
long long nodes=0;
void tree(Box box,int depth=0){
 ++nodes;
 if(check(box))return;
 int j=0;
 for(int i=1;i<(mode==1?5:3);i++)if((box[i].h-box[i].l)*(i<3?8:1)>(box[j].h-box[j].l)*(j<3?8:1))j=i;
 if(depth>=116){for(auto x:box)cerr<<double(x.l)/M<<" ";cerr<<"nodes "<<nodes<<endl;exit(1);}
 L m=(box[j].l+box[j].h)/2;Box y=box; y[j].h=m;box[j].l=m;tree(y,depth+1);tree(box,depth+1);
}
int main(){
 for(mode=0;mode<=2;mode++){
 nodes=0;tree({full(R(66,100),R(785,1000)),full(R(307,1000),R(474,1000)),full(0,R(34,100)),full(0,R(29,100)),full(0,R(48,100))});
 cout<<"PASS "<<mode<<", nodes "<<nodes<<endl;
 }
}
