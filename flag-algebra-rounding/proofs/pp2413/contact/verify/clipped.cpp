#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
using namespace std;
using i64=int64_t; using i128=__int128;
constexpr i64 S=100000, Q=100000000;
i64 upperM(i64 A,i64 t,i64 V){
 // 4 V m = (V+r)^2 if r<=V, otherwise m=r.
 // Max over r in [0,t] of A m(V,r)+(t-r)r, clipping the unique peak.
 i64 n,d;
 if((t<=V && 2*V*t>A*(V+t)) || (t>V && 2*V>A+t)){
   assert(4*V>A);
   n=A*V*(4*V-A)+V*(A+2*t)*(A+2*t);
   d=4*(4*V-A);
 }else if(t<=V){
   n=A*(V+t)*(V+t); d=4*V;
 }else if(A>=t){
   n=A*t; d=1;
 }else{
   n=(A+t)*(A+t); d=4;
 }
 return (i128(576)*Q*n + i128(100)*d*S*S-1)/(i128(100)*d*S*S);
}
bool passes(i64 m,i64 n,i64 v,i64 V){
 if(2*m<=n)return true;
 i64 z=max<i64>(v-S,0);
 if(!z)return false;
 i64 l=Q*37*z/(100*V); // .37 z/V
 i64 q=Q*1000*z/(105*S); // z/.105
 if(n<=2*l)
  return i128(m)*4*l*Q<=i128(n)*(i128(4)*l*Q+i128(q)*(4*l-n));
 i128 a=2*m-n+2*l;
 return a*a*Q<=i128(4)*m*l*(2*Q+q);
}
struct Range{int lo,hi;};
using Box=array<Range,3>; // v,u,V
long long check(Box box){
 auto [v,u,V]=box;
 if(u.lo>=v.hi||V.lo>=u.hi)return 0;
 int A=u.hi-V.lo,t=v.hi-u.lo;
 i64 m=upperM(A,t,V.hi);
 i64 n=Q-34*Q*(A+t)/(100*S);
 i64 m0=m;
 if(t>2*V.hi && 7*A>8*t) m0-=(i128(576)*Q*(7*A-8*t)*t)/(800*S*S);
 if(passes(m0,n,v.lo,V.hi)&&passes(m,n+34*Q*t/(100*S),v.lo,V.hi))return 1;
 int j=0;
 for(int i=1;i<3;i++)if(box[i].hi-box[i].lo>box[j].hi-box[j].lo)j=i;
 int z=(box[j].hi+box[j].lo)/2;
 if(z==box[j].lo){
   fprintf(stderr,"FAIL v=%d u=%d V=%d\n",v.lo,u.lo,V.lo);
   abort();
 }
 Box l=box; l[j].hi=box[j].lo=z;
 auto left=check(l);
 auto right=check(box);
 return left+right;
}
int main(){
 long long total=0;
 for(int i=100;i<148;i++){

  long long cnt=check(Box{{{1000*i,1000*(i+1)},{96000,96000},{0,1000*(i+1)}}});
  total+=cnt;
 }
 printf("passed %lld clipped boxes\n",total);
}
