#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
using namespace std;
using i64=int64_t; using i128=__int128;
constexpr i64 S=100000, Q=100000000;
constexpr int A100[] = {
2,2,2,2,2,2,3,5,5,7,7,8,10,10,12,13,15,17,17,20,
22,22,25,27,28,30,32,35,37,38,40,42,45,47,50,52,53,57,58,60,
63,65,68,70,73,77,78,82,83,87,90,92,95,97,100,103,105,108,112,115,
117,120,123,127,130,133,137,140,145,148,152,157,162,165,170,175,180,185,190,197,
203,210,217,225,235,245,255,265,278,292,307,325,343,365,390,397,245,217,202,192,
183,177,170,165,160,157,152,150,145,142,140,137,135,132,130,127,125,123,122,120,
118,117,115,113,112,110,108,107,105,103,102,100,98,97,95,93,92,90,88,87,
85,83,82,80,78,77,75,73,72,70,67,65,63,62,60,58,57,55,52,50,
48,47,45,42,40,38,37,35,32,30,28,27,25,22,20,18,17,15,12,10,
8,7,5,2,};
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
long long check(Box box,int coeff){
 auto [v,u,V]=box;
 if(u.lo>=v.hi||V.lo>=u.hi)return 0;
 int A=u.hi-V.lo,t=v.hi-u.lo,d=max<int>(0,S-u.hi);
 i64 m=upperM(A,t,V.hi);
 i64 n=Q-34*Q*A/(100*S)+i128(coeff)*Q*d*d/(100*S*V.hi);
 if(passes(m,n,v.lo,V.hi))return 1;
 int j=0;
 for(int i=1;i<3;i++)if(box[i].hi-box[i].lo>box[j].hi-box[j].lo)j=i;
 int z=(box[j].hi+box[j].lo)/2;
 if(z==box[j].lo){
   fprintf(stderr,"FAIL v=%d u=%d V=%d coeff=%d\n",v.lo,u.lo,V.lo,coeff);
   abort();
 }
 Box l=box; l[j].hi=box[j].lo=z;
 auto left=check(l,coeff);
 auto right=check(box,coeff);
 return left+right;
}
int main(){
 long long total=0,integral=0;
 for(int i=360;i<740;i++){
  int a=(405<=i&&i<=588?A100[i-405]:0);
  long long cnt=check(Box{{{200*i,200*(i+1)},{72000,200*(i+1)},{0,200*(i+1)}}},a);
  total+=cnt;integral+=a;
 }
 printf("passed %lld boxes with integral %lld / 50000\n",total,integral);
}
