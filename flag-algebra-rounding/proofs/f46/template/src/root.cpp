// Root code enumeration for the triangular graph T(8). Terms are scaled
// by 28^5/120. Coefficients at repeated positions carry a factor 96.
#include "deck.hpp"
#include <numeric>
#include <cassert>
#include <omp.h>
using namespace std;
using M=unsigned;
using Z=int64_t;
using Vec=array<int,28>;
M adj[28],pt[28];
int pc(M v){return __builtin_popcount(v);}
int ok[32768];
struct Term{M h,v,b;};
vector<Term> sky;
struct Fee {M h,v;int val,t,partner=-1;};
vector<Fee> fees[28];
template<class F>void bits(M h,F f){for(;h;h&=h-1)f(__builtin_ctz(h));}
void init(){
 int c=0;for(int j=1;j<8;j++)for(int i=0;i<j;i++)pt[c++]=(1u<<i)|(1u<<j);
 for(int i=0;i<28;i++)for(int j=0;j<28;j++)adj[i]|=(unsigned(i!=j&&bool(pt[i]&pt[j]))<<j);
 array<int,6> p{0,1,2,3,4,5};
 do{
  int h=0;for(int e:{1,2,3,13,15,45})h|=1<<pos(p[e/10],p[e%10]);
  ok[h]=1;
 }while(next_permutation(p.begin(),p.end()));
 auto bg=[&](array<int,5>a){
  int h=0;for(int j=1;j<5;j++)for(int i=0;i<j;i++)h|=((adj[a[i]]>>a[j])&1)<<pos(i,j);
  return h;
 };
 // root + 5 different cells
 for(int a=0;a<28;a++)for(int b=0;b<a;b++)for(int d=0;d<b;d++)for(int e=0;e<d;e++)for(int f=0;f<e;f++){
  array<int,5> u{a,b,d,e,f};int h=bg(u);
  for(int s=0;s<32;s++)if(ok[h|(s<<10)]){
   M mask=0,v=0;for(int j=0;j<5;j++){mask|=1u<<u[j];v|=M((s>>j)&1)<<u[j];}
   M hit=0;for(int i=0;i<28;i++)if(!(mask>>i&1)&&(adj[i]&mask)==v)hit|=1u<<i;
   sky.push_back({mask,v,hit});
  }
 }
 for(int u=0;u<28;u++){
  // 2111  distinguish the two in u.  Their internal edge has conditional mean t_u.
  for(int a=0;a<28;a++)if(a!=u)for(int b=0;b<a;b++)if(b!=u)for(int d=0;d<b;d++)if(d!=u){
   int h=bg({u,u,a,b,d});
   for(int t=0;t<2;t++)for(int s=0;s<8;s++)if(ok[h|t|1024|(s<<12)]){
    M mask=(1u<<a)|(1u<<b)|(1u<<d),v=(M(s&1)<<a)|(M((s>>1)&1)<<b)|(M(s>>2)<<d);
    fees[u].push_back({mask,v,96,t});
   }
  }
  // 311  mixed triple: one distinguished satellite sees exactly one of
  // its two opposite-status classmates, conditional probability <= 1/2.
  for(int a=0;a<28;a++)if(a!=u)for(int b=0;b<a;b++)if(b!=u){
   int h=bg({u,u,u,a,b});
   for(int s=0;s<4;s++){
    bool can=false;
    for(int r:{1,6})for(int l=0;l<8;l++)if(ok[h|l|(r<<10)|(s<<13)]){
     assert(pc(l&3)==1);can=true;
    }
    if(can)fees[u].push_back({(1u<<a)|(1u<<b),(M(s&1)<<a)|(M(s>>1)<<b),24,2});
   }
  }
  // 221  two mixed doubles. z_u z_a <= (z_u+z_a)/8.
  for(int a=0;a<28;a++)if(a!=u)for(int b=0;b<28;b++)if(b!=u&&b!=a){
   int h=bg({u,u,a,a,b});
   for(int s=0;s<2;s++){
    bool can=false;
    for(int j:{0,1,32,33})if(ok[h|j|(5<<10)|(s<<14)])can=true;
    if(can)fees[u].push_back({1u<<b,M(s)<<b,12,2,a});
   }
  }
  // 32 and 41. For each disjoint a, triple in u costs <= z_u/16,
  // and quadruple in u costs <= z_u q_a/6.
  for(int a=0;a<28;a++)if(a!=u&&!(adj[u]>>a&1)){
   fees[u].push_back({0,0,6,2,a});fees[u].push_back({1u<<a,1u<<a,16,2});
  }
 }
 cout<<"sky "<<sky.size()<<" fees "<<fees[0].size()<<endl;
}
M nearest(M s,int&d){
 M u=0;d=28;
 for(int i=0;i<28;i++){int r=pc((s^adj[i])&~(1u<<i));if(r<d)d=r,u=0;if(r==d)u|=1u<<i;}
 return u;
}
#include "orbit.hpp"
