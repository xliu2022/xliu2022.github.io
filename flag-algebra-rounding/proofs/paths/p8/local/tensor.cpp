#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
#ifdef NDEBUG
#error checks
#endif
using I=long long;
using Int=__int128;
constexpr int M=16;
struct term{int p; I w;int f[9][5];int g[M];};
int main(){
 int n,l,h;I L;
 cin>>n>>l>>h>>L;assert(h==M&&L>0&&(n==3||n==4));
 vector<term> terms(l);int N=1;
 for(int i=0;i<9;i++)N*=n+1;
 for(auto &t:terms){
  cin>>t.p>>t.w;assert(t.w>0);
  for(auto&row:t.f)for(int j=0;j<=n;j++)cin>>row[j];
  for(int&x:t.g)cin>>x;
  assert(cin);
 }
 I best[M]={};int ct=0;
 #pragma omp parallel
 {
  I a[M]={};int counts=0;
  #pragma omp for schedule(dynamic,64)
  for(int w=0;w<N;w++){
   int u[9];int z=w;
   for(int&x:u){x=z%(n+1);z/=n+1;}
   Int sums[16][M]={};
   I den=L;
   for(auto&t:terms){
    I b=t.w;
    for(int i=0;b&&i<9;i++)b*=t.f[i][u[i]];
    if(!b)continue;
    if(n==3){
     for(int i=0;i<M;i++)sums[t.p][i]+=Int(b)*t.g[i];
    }else{
     if(t.p==99)den-=b;
     for(int i=0;i<M;i++){
      Int p=Int(b)*t.g[i];
      if(t.p==99){sums[0][i]-=8*p;continue;}
      if(t.p<=0)sums[0][i]+=p;
      if(t.p)sums[abs(t.p)][i]+=t.p<0?-p:p;
     }
    }
   }
   assert(den>=0&&den<=L);
   for(int i=0;i<M;i++){
    Int r=sums[0][i];
    if(n==4)for(int j=1;j<=9;j++)r+=max(Int(0),sums[j][i]);
    else for(int j=1;j<16;j++)r=max(r,sums[j][i]);
    if(!den){assert(r<=0);continue;}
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
