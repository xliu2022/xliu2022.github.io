// Convert a matrix of coefficient vectors to normalized, directed Taylor bounds.
// Compile with signed overflow checks. dot products below are 128 bit.
#include <cstdint>
#include <cassert>
#include <cmath>
#include <algorithm>
using I=std::int64_t;
using L=__int128;
extern "C" void evaluate(int n,int m,int degree,I den,const I* polys,const I* expo,const I* mat,I* ans,int sgn){
  assert((degree==3 || degree==4)&&den>0&&m>0&&(sgn==1||sgn==-1));
  #pragma omp parallel for schedule(static) if(n>500)
  for(int i=0;i<n;++i){
    const I*a=polys+m*i;
    I*o=ans+14*i;
    L sum=0;
    for(int j=0;j<m;++j)sum+=a[j];
    auto floor_div=[](L v,I c)->I{L q=v/c-(v%c<0);assert(q>=-100000000&&q<=100000000);return I(q);};
    o[0]=sgn*floor_div(sum*10000*sgn,den);
    for(int k=0;k<10;k++){
      L t=0;for(int j=0;j<m;j++)t+=a[j]*expo[j*10+k];
      o[4+k]=floor_div(t*10000,den);
    }
    L delta=L(den)*den*72; // 2!*60000^2 / 10^8
    for(int k=2;k<=degree;k++){
      const I* b=mat+(k-2)*m*m;
      L sum2=0;
      for(int x=0;x<m;x++)if(a[x]){
        L x1=0;
        for(int y=0;y<m;y++)x1+=L(a[y])*b[x*m+y];
        sum2+=x1*a[x];
      }
      assert(sum2>=0&&(sum2+delta-1)/delta<10000000000000000LL);I s=(sum2+delta-1)/delta;
      assert(s>=0&&s<10000000000000000LL);
      I q=(I)sqrt((double)s);while(q*q<s)++q;
      assert(L(q)*q*delta>=sum2);
      o[k-1]=q;
      if(k<degree)delta=delta*60000*(k+1);
    }
    if(degree==3)o[3]=0;
  }
}
