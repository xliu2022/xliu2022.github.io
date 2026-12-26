#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
#ifdef NDEBUG
#error checks
#endif
using I=long long;
using Int=__int128;
constexpr int M=16;
struct term{int p; I w;int f[8][8];int g[M],c[8];};
int main(){
 int n,l,h;I L;
 cin>>n>>l>>h>>L;assert(h==M&&L>0&&(n==3||n==7));
 vector<term> terms(l);int N=1;
 for(int i=0;i<8;i++)N*=n+1;
 for(auto &t:terms){
  cin>>t.p>>t.w;assert(t.w>0);
  for(auto&row:t.f)for(int j=0;j<=n;j++)cin>>row[j];
  for(int&x:t.g)cin>>x;for(int&x:t.c)cin>>x;
  assert(cin);
 }

 I best[M]={};int ct=0;
 #pragma omp parallel
 {
  I a[M]={};int counts=0;
  #pragma omp for schedule(dynamic,64)
  for(int w=0;w<N;w++){
   int u[8];int z=w;
   for(int&x:u){x=z%(n+1);z/=n+1;}
   if(n==7){
    bool first=true;
    for(int i=1;i<8&&first;i++)for(int j=0;j<8;j++){
      if(u[(i+j)%8]==u[j])continue;
      if(u[(i+j)%8]<u[j])first=false;
      break;
    }
    if(!first){counts++;continue;}
   }
   Int sums[16][M]={};
   I den=L,vec[8]={};
   for(auto&t:terms){
    I b=t.w;
    for(int i=0;b&&i<8;i++)b*=t.f[i][u[i]];
    if(!b)continue;
    if(n==3){
     for(int i=0;i<M;i++)sums[t.p][i]+=Int(b)*t.g[i];
    }else{
     if(!t.p)for(int j=0;j<8;j++)vec[j]+=b*(8*t.c[j]-6);
     for(int i=0;i<M;i++){
      Int p=Int(b)*t.g[i];
      
      if(t.p<=0)sums[0][i]+=p;
      if(t.p)sums[abs(t.p)][i]+=t.p<0?-p:p;
     }
    }
   }
   assert(den>=0&&den<=L);
   // 7/2 times p_i^2 times (ell_i-.239+.210*beta). The coefficient of a wrong
   // bit under the two prescribed successes is the wrong count over 5.
   Int sq=0;
   for(I c:vec)sq+=Int(c)*c;
   I nv=sqrtl((long double)sq)+1;
   while(nv>0&&Int(nv-1)*(nv-1)>sq)nv--;
   while(Int(nv)*nv<=sq)nv++;
   assert(nv>0&&Int(nv)*nv>=sq);
   I m=0,d=1,mm=0;
   if(n==7){
    d=20000;for(int j=0;j<7;j++)d*=42;
    for(int i=0;i<8;i++){
     I a=1;int e=0;
     for(int j=0;j<8;j++)if(i!=j){
      int c=(abs(i-j)==1||abs(i-j)==7)?u[j]:7-u[j];
      a*=c*(c-1);e+=7-c;
     }
     m+=a*e;mm+=a;
    }
   }
   for(int i=0;i<M;i++){
    Int r=sums[0][i];
    if(n==7)for(int j=1;j<=8;j++)r+=max(Int(0),sums[j][i]);
    else for(int j=1;j<16;j++)r=max(r,sums[j][i]);
    if(n==7){


     int g[]={0,2,4,6,8,10,13,16,20,25,30,35,40,50,60,70};
     r+=(Int(nv)*100*g[i]+7)/8;I term=7*(2000*m-(2390-21*g[i])*mm);
     r+=(Int(term)*10000*L+d-1)/d;
     if(r>0)a[i]=max(a[i],(I)((r+L-1)/L));
     continue;
    }
    assert(r<Int(100000000)*den);
    if(r>0)a[i]=max(a[i],(I)((r+den-1)/den));
   }
   counts++;
  }
  #pragma omp critical
  {for(int i=0;i<M;i++)best[i]=max(a[i],best[i]);ct+=counts;}
 }
 assert(ct==N);
 for(auto z:best)cout<<z<<" ";
 cout<<endl;
}
