#include <algorithm>
#include <cstdlib>
#include <vector>
#include <array>
#include <iostream>
#include <cassert>
#include <cmath>
#include <map>
#include <omp.h>
using namespace std;
using I=long long;using U=__int128;using A=array<int,5>;using T=array<int,6>;
constexpr int N=210;using B=array<I,N>;
constexpr I scale=10000000000000000LL, lambda=655364332136150LL;
T tup[N]; A counts[N]; int id[1000000],num=0;int times[N];
int indexof(T v){sort(v.begin(),v.end());int k=0;for(int x:v)k=10*k+x;return id[k];}
void gen(T v,int l,int a){
 if(l==6){int k=0;for(int x:v){k=10*k+x;counts[num][x]++;}id[k]=num;tup[num++]=v;return;}
 for(int i=a;i<5;i++){v[l]=i;gen(v,l+1,i);}
}
struct Step {int from,to;};vector<Step> moveidx[5][5];
int idx[N][5][5];int first[5][5][7];
void init(){
 gen(T{},0,0);assert(num==N);
 for(int n=0;n<N;n++)for(int i=0;i<5;i++)if(counts[n][i])for(int j=0;j<5;j++){
  T v=tup[n];*find(v.begin(),v.end(),i)=j;idx[n][i][j]=indexof(v);
 }
 for(int i=0;i<5;i++)for(int j=0;j<5;j++)if(i!=j)for(int k=6;k>0;k--){
  first[i][j][k]=moveidx[i][j].size();
  for(int n=0;n<N;n++)if(counts[n][i]==k)moveidx[i][j].push_back({idx[n][i][j],n});
 }
 for(int n=0;n<N;n++){times[n]=1;for(int k:tup[n])times[n]*=k+1;}
}
inline void change(B& b,int i,int j,bool avg){
 // Replace v_i by v_i+v_j or their midpoint
 auto& ar=moveidx[i][j];
 for(int k=1;k<=6;k++){
  for(int r=0;r<(k==1?int(ar.size()):first[i][j][k-1]);r++){
   auto s=ar[r];I x=b[s.from]+b[s.to];b[s.to]=avg? (x+1)/2:x;
  }
 }
}
B initb(A ord){
 B b{};A p;for(int i=0;i<5;i++)p[ord[i]]=i;
 for(int i=0;i<5;i++)for(int k:{1,4})
   b[indexof(T{p[i],p[i],p[i],p[(i+2)%5],p[(i+3)%5],p[(i+k)%5]})]+=3;
 for(int i=1;i<5;i++)change(b,i,i-1,false);
 for(int n=0;n<N;n++)b[n]=(U(b[n])*scale+4*times[n]-1)/(4*times[n]);
 return b;
}
constexpr I unit=1000000000000LL;
struct V{I x[5];I& operator[](int a){return x[a];}I operator[](int a)const{return x[a];}};
using C=array<V,5>;
long long nodes=0,failed=0;int maxd=0;
thread_local int iters;
bool near(const B& b,const C& c,int depth,int m){
 if(b[m]>lambda+1000000000LL)return false;
 // If a putative maximizer is outside the box then one of 10 linear inequalities holds.
 for(int i=0;i<5;i++)for(int sign:{1,-1}){
  constexpr I center[5]={114119290178LL,395072400312LL,83456453306LL,218049322611LL,189302533593LL};
  I ctr=center[i];
  I vals[5],hi=-unit;for(int j=0;j<5;j++){vals[j]=sign*(c[j][i]-ctr)-1000000+depth+1;hi=max(hi,vals[j]);}
  if(hi<0)continue;
  I lower=0,den=1;
  for(int h=0;h<N;h++)if(b[h]>lambda){
   I z=0;for(int a:tup[h])z+=vals[a];
   if(z>=0)return false;
   if(U(b[h]-lambda)*den>U(lower)*(-z)){lower=b[h]-lambda;den=-z;}
  }
  for(int h=0;h<N;h++){
   I z=0;for(int a:tup[h])z+=vals[a];
   if(U(b[h]-lambda)*den+U(z)*lower>0)return false;
  }
 }
 return true;
}
bool visit(const B& b,const C& c,int d){
 ++iters;
 int m=max_element(b.begin(),b.end())-b.begin();if(b[m]<=lambda)return true;
 if(near(b,c,d,m))return true;
 if(d>=220||iters>2000000)return false;
 int i=-1,j=-1;I best=-(I(1)<<60);
 for(int a:tup[m])for(int f:tup[m])if(a<f){
  I sc=2*b[m]-b[idx[m][a][f]]-b[idx[m][f][a]];
  if(sc>best){i=a;j=f;best=sc;}
 }
 if(i<0)return false;
 for(int q=0;q<2;q++){
  B u=b;C v=c;
  change(u,i,j,true);for(int k=0;k<5;k++)v[i][k]=(c[i][k]+c[j][k])/2;
  if(!visit(u,v,d+1))return false;
  swap(i,j);
 }
 return true;
}
int main(){
 init();vector<A> os;A p{1,0,2,3,4};
 do{if(find(p.begin(),p.end(),0)<find(p.begin(),p.end(),2))os.push_back(p);
 }while(next_permutation(p.begin()+1,p.end()));
 cout<<os.size()<<endl;
 int n=os.size();assert(n==12);long long bad=0;
 #pragma omp parallel for schedule(dynamic,5) reduction(+:nodes,failed,bad) reduction(max:maxd)
 for(int q=0;q<n;q++){
  A o=os[q];B b=initb(o);C c{};
  for(int i=0;i<5;i++)for(int j=0;j<=i;j++)c[i][o[j]]=unit/(i+1);
  iters=0;if(!visit(b,c,0)){
   failed++;
   if(failed<=3){
    #pragma omp critical
    {cout<<"FAIL "<<q<<" "<<iters<<" ";for(int x:o)cout<<x;cout<<endl;}
   }
  }
  if(iters>1)bad++;
  nodes+=iters;maxd=max(maxd,iters);
 }
 cout<<"nodes "<<nodes<<" maxiter "<<maxd<<" chambers_split "<<bad<<" fail "<<failed<<endl;
 assert(failed==0);
}
