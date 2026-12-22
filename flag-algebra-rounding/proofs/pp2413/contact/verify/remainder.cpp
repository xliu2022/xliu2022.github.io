#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cassert>
using namespace std;
using i64 = int64_t;
using I = __int128;
constexpr i64 S=100000,Q=100000000;
bool passes(i64 m,i64 n,i64 z){
 if(2*m<=n)return true;
 if(!z)return false;
 i64 l=Q*5*z/(100*S);
 i64 q=Q*1000*z/(105*S);
 if(n<=2*l)
  return I(m)*4*l*Q<=I(n)*(4*l*Q+I(q)*(4*l-n));
 I a=2*m-n+2*l;
 return a*a*Q<=I(4)*m*l*(2*Q+q);
}
int main(){
 i64 integral=0;
 for(i64 r=0;r<48000;r+=100){
  i64 beta=0;
  for(i64 u=4000;u<28000;u+=50){
   i64 w=r+100+u+50;
   I top=I(576)*Q*w*w*min(4*w,27*(u+50-4000)),bot=I(10800)*S*S*S;
   i64 m=(top+bot-1)/bot;
   while(!passes(m,(I(Q)*beta*u*u)/(1000*S*S),r)){
    ++beta;
    assert(beta<5000);
   }
  }
  integral+=beta;
 }
 printf("Remainder fee %lld/1000000\n",(long long)integral);
}
