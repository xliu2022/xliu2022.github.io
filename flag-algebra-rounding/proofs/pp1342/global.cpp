#include "grid.hpp"
const I half=rat(1,2),qr=rat(1,4),six=rat(1,6),a=six,
 k=rat(198836597027729LL,6000000000000000LL),
 K=range(k,rat(198836959771LL,6000000000000LL)),
 eta=rat(464101615137755LL,1000000000000000LL),
 rho=rat(367,1000),sq34=rat(434,1000);
// Domain of the independent variables: v/d, j/d, m/d.
using Box=array<I,3>;
I P(I x){return 1+half-2*x+half*sq(x);}
I gap(I x,I y,I R,I z){
 I U=x*y+R*z;
 return k*qr*(fourth(2+y+R)-fourth(z))-rat(1,8)-half*sq(U)
       -x*y*P(x)-R*z*(P(z)+y*(x-z)+half*sq(y))-eta*six*z*cub(R);
}
// Mean value form of gap/d^4 with K, eta set to their adverse endpoints.
I taylor(I x,I y,I R,I z){
 I X=mid(x),Y=mid(y),T=mid(R),Z0=mid(z);
 I B=gap(X,Y,T,Z0);
 I U=x*y+R*z,n=2+y+R,A=P(x)+U,H=P(z)+U+y*(x-z)+half*sq(y);
 return B-(x-X)*y*(A+x*(x-2)+R*z)
   +(y-Y)*(k*cub(n)-x*A-R*z*(x-z+y))
   +(R-T)*(k*cub(n)-z*H-eta*half*z*sq(R))
   -(z-Z0)*(k*cub(z)+R*(H+z*(z-2-y))+eta*six*cub(R));
}
// For a whole box choose H by its upper endpoint and c0, slope by lower endpoints.
bool test_weight(I v,I r,I m,I G,I alpha){
 if(!lt(v,rat(1,3))||r.l<s/1000||v.l<=a.h+s/200)return false;
 I w=K*sq(m),H=hi(1/r+alpha*r/w),Q=1-r-v;
 if(!lt(H*sq(v+m),16*Q)||!lt(H*(v-m),2))return false;
 I e=v-a;
 if(e.l<=0)return false;
 I limit=mn(H,4*Q/sq(v)),base=lo(mn(limit,2/e));
 if(!lt(1,r*base))return false;
 I rate=lo(mn(2/sq(e),pos(limit-base)/e));
 I sum=lo(r*(base+rate*(m-a)));
 if(sum.l<=s+s/1000)return false;
 I N=hi(mx(1+sq(alpha*sq(r)/w)/3,H*r/(sum-1)));
 I L=0;
 if(!lt(H*e,2))L=2*sq(H/(2+root(4-2*H*(v-m))));
 if(!lt(H*sq(v),4*Q))L=mx(L,2*H/(v+m));
 if(!lt(alpha*rho*sq(r),w))return false;
 I t=pos(alpha-w/sq(r))/(1-rho);

 I margin=Q-half*v-(1+half)*K*sq(v)*H-sq34*m*sq(t)*N-K*cub(m)*L*root(N);
 return margin.l>0 && (alpha.l==s||lt(sq(1-alpha)*sq(m)*cub(r),12*margin*G));
}
bool crude(I v,I r,I m,I G){
 if(!lt(v,rat(1,3)))return false;
 I Q=1-r-v,e=v-a;
 I cost=lo(4*Q/sq(v));
 if(e.h>0)cost=lo(mn(cost,2/hi(mx(e,rat(1,1000)))));
 I f=lo(mn(1,cost*r));
 I U=G-(1-f)*qr*K*(fourth(v)-fourth(m));
 if(U.l<=0)return false;
 I margin=Q-half*v-(1+half)*K*sq(v)*cost;
 if(r.l>s/1000)margin=Q-half*v-(1+half)*K*sq(v)*mn(cost,1/r);
 return lt(sq(m)*cub(r),12*margin*U);
}
thread_local uint64_t cases[30],nodes=0;
thread_local int deep=0;
int verify(Box box){
 auto [x,y,z]=box;
 if(!z.trim(range(0,x)))return 0;
 I A=1+half-2*x,D=A-y,F=x*A*(1-y)+half*cub(x)-qr;
 I T=range(0,half);
 if((F-D*T).l>0||(F-D*T).h<0)return 1;
 if((D.l>0||D.h<0)&&min(abs(D.l),abs(D.h))>s/1000){
  if(!T.trim(F/D))return 2;
  {
   // Exact F(x,y)-F(u,w) = (C-w)(T-Tc) - [2(x-u)+(y-w)]T.
   I u=mid(x),w=mid(y);
   I C=1+half-2*u;
   I Tc=(u*C*(1-w)+half*cub(u)-qr)/(C-w);
   if(!T.trim(Tc+((x-u)*((1+half-4*x)*(1-y)+(1+half)*sq(x)+2*T)+(y-w)*(T-x*A))/(C-w)))return 3;
  }
 }
 I R=T/z;
 if(!R.trim(range(0,rat(66,100))))return 4;
 I n=2+y+R,U=x*y+T,L=half+U,b=half-U;
 if(!n.trim(range(1/rat(469,1000),1/rat(377,1000))))return 5;
 I d=1/n,r=R*d,m=z*d,v=x*d;
 if(!m.trim(range(a,v))||!v.trim(range(m,rat(370,1000))))return 6;
 if(!L.trim(range(rat(27,100)*n,rat(37,100)*n))||lt(L,x)||!b.trim(range(rat(15,1000)*n,rat(2,10)*n)))return 7;
 // Necessary row and two-point conditions. No use of any bound on J here.
 I K3=K*cub(n), c=P(x)+U;
 if(lt(2*x*(1-x),U+T))return 8;
 I W=x*c+T*(x+y-z)-K3;
 if(W.h<0)return 9;
 I gn=taylor(x,y,R,z),G=gn*fourth(d);
 if(crude(v,r,m,G))return 10;
 if(test_weight(v,r,m,G,1))return 11;
 for(int i:{90,95,80,70,60,50,40,30,20,10,24,23,22,21,19,18,17,16,98,85,75,65,55,45,35,25,15})
   if(test_weight(v,r,m,G,rat(i,100)))return 12;
 return -1;
}
void run(Box z,int depth=0){
 ++nodes;deep=max(deep,depth);
 int j=verify(z);
 if(j>=0){cases[j]++;return;}
 if(depth>=96){
  cerr.precision(14);for(auto t:z)cerr<<t<<" ";cerr<<"nodes "<<nodes<<endl;exit(2);
 }
 int i=0;
 int w[3]={2,1,2};
 for(int k=1;k<3;k++)if((z[i].h-z[i].l)*w[i]<(z[k].h-z[k].l)*w[k])i=k;
 Z t=(z[i].l+z[i].h)/2;
 Box zz=z;z[i].h=t;zz[i].l=t;run(z,depth+1);run(zz,depth+1);
}
int main(){
 uint64_t totals[30]={},visits=0;
 int depth=0;
 #pragma omp parallel
 {
 #pragma omp for schedule(dynamic)
 for(int i=0;i<64*32*16;i++){
  int u=i%64,t=i/64%32,w=i/2048;
  run({range(rat(35*64+65*u,6400),rat(35*64+65*(u+1),6400)),
       range(rat(66*t,3200),rat(66*(t+1),3200)),
       range(rat(35*16+65*w,1600),rat(35*16+65*(w+1),1600))},15);
 }
 #pragma omp critical
 {
  for(int i=0;i<13;i++)totals[i]+=cases[i];
  visits+=nodes;depth=max(deep,depth);
 }
 }
 uint64_t leaves=0;
 for(int i=0;i<13;i++)leaves+=totals[i];
 assert(leaves*2==visits+64*32*16);
 for(int i=0;i<13;i++)cout<<i<<" : "<<totals[i]<<"\n";
 cout<<"PASS nodes "<<visits<<" depth "<<depth<<endl;
}

