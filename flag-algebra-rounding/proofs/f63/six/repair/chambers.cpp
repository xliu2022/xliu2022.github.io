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
using I=long long;using U=__int128;using A=array<int,10>;using T=array<int,6>;
constexpr int N=5005;using B=array<I,N>;
constexpr I scale=10000000000000000LL;I box,lambda;
T tup[N]; A counts[N]; int id[1000000],num=0;int times[N];
int indexof(T v){sort(v.begin(),v.end());int k=0;for(int x:v)k=10*k+x;return id[k];}
void gen(T v,int l,int a){
 if(l==6){int k=0;for(int x:v){k=10*k+x;counts[num][x]++;}id[k]=num;tup[num++]=v;return;}
 for(int i=a;i<10;i++){v[l]=i;gen(v,l+1,i);}
}
struct Step {int from,to;};vector<Step> moveidx[10][10];
int idx[N][10][10];int first[10][10][7];
void init(){
 gen(T{},0,0);assert(num==N);
 for(int n=0;n<N;n++)for(int i=0;i<10;i++)if(counts[n][i])for(int j=0;j<10;j++){
  T v=tup[n];*find(v.begin(),v.end(),i)=j;idx[n][i][j]=indexof(v);
 }
 for(int i=0;i<10;i++)for(int j=0;j<10;j++)if(i!=j)for(int k=6;k>0;k--){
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
 B b{};A p;for(int i=0;i<10;i++)p[ord[i]]=i;
 for(int z:{0,5})for(int i=0;i<5;i++)for(int j=0;j<5;j++)if(j!=i)for(int k=0;k<5;k++)if(k!=i&&k!=j)for(int l=0;l<5;l++)if(l!=i&&l!=k&&l!=j)
  b[indexof(T{p[z+i],p[z+j],p[z+k],p[z+k],p[5-z+i],p[5-z+l]})]++;
 for(int i=1;i<10;i++)change(b,i,i-1,false);
 for(int n=0;n<N;n++)b[n]=(U(b[n])*scale+times[n]-1)/times[n];
 return b;
}
constexpr I unit=1000000000000LL;
struct V{I x[10];I& operator[](int a){return x[a];}I operator[](int a)const{return x[a];}};
using C=array<V,10>;
long long nodes=0,failed=0;int maxd=0;
thread_local int iters;
I hi=899420000000000;
thread_local I penalty[5005];
void newpen(const C& c,int d) {
   // x coordinates scaled by 10^12 with at most d+1 lost units
   I V[10][10];
   for (int i=0;i<10;i++)for(int j=0;j<10;j++) {
   U v=0;
   for(int h=0;h<10;h++){
       I ctr=h==0?188876622000LL:h==5?0:h<5?80845031000LL:121935813000LL;
       v+=U(c[i][h]-ctr)*(c[j][h]-ctr)+U(3*unit)*(d+1);
   }
   V[i][j]=(v+99999999)/100000000;
   }
   for(int i=0;i<N;i++) {
       I w=0;
       for(int j=0;j<6;j++)for(int k=0;k<j;k++)w+=V[tup[i][j]][tup[i][k]];
       penalty[i]=(w+1499)/(1500)*box; // coeff box/100, upper if w negative too
   }
}
bool visit(const B& b,const C& c,int d){
 ++iters;
 int m=max_element(b.begin(),b.end())-b.begin();if(b[m]<=lambda)return true;
 I best0=b[m];
 if(best0<=hi+2000000000000LL){
   newpen(c,d);
   I num=0,den=1;
   for(int h=0;h<N;h++)if(b[h]<lambda&&b[h]+penalty[h]>hi){
     I u=b[h]+penalty[h]-hi,v=lambda-b[h];
     if(U(u)*den>U(num)*v){num=u;den=v;}
   }
   int v=-1; U worst=0; int alt=-1; U bestalt=0;
   for(int e=0;e<N;e++){
     U ex=U(b[e]+penalty[e]-hi)*den+U(num)*(b[e]-lambda);
     if(ex>worst){worst=ex;v=e;}
     if(tup[e][0]!=tup[e][5] && ex>bestalt){bestalt=ex;alt=e;}
   }
   if(v==-1)return true;
   m=(alt!=-1)?alt:v;
 }
 if(d>=320||iters>22000)return false;
 int i=-1,j=-1;I best=-(I(1)<<60);
 for(int a:tup[m])for(int f:tup[m])if(a<f){
  int e=idx[m][a][f],h=idx[m][f][a];I sc=2*b[m]-b[e]-b[h];
  if(sc>best){i=a;j=f;best=sc;}
 }
 if(i<0||best<=0){
  int a=tup[m][0];i=a;j=-1;best=-1;
  for(int f=0;f<10;f++)if(f!=a){
    I d=0; for(int k=0;k<10;k++)d+=abs(c[a][k]-c[f][k]);
    if(d>best){best=d;j=f;}
  }
 }else if(d>240){best=-1;
   for(int a=0;a<10;a++)for(int f=a+1;f<10;f++){
    I d=0;for(int k=0;k<10;k++)d=max(d,abs(c[a][k]-c[f][k]));
    if(d>best){i=a;j=f;best=d;}
   }
 }
 for(int q=0;q<2;q++){
  B u=b;C v=c;
  change(u,i,j,true);for(int k=0;k<10;k++)v[i][k]=(c[i][k]+c[j][k])/2;
  if(!visit(u,v,d+1))return false;
  swap(i,j);
 }
 return true;
}
int main(){ box=15;lambda=898357359900000LL;
 init();vector<A> os;A p{0,1,2,3,4,5,6,7,8,9};
 do{int next=0;for(int x:p){if(x%5>next)break;if(x%5==next)next++;}
  if(next==5)os.push_back(p);
 }while(next_permutation(p.begin()+1,p.end()));
 cout<<os.size()<<endl;
 int n=os.size();assert(n==15120);long long bad=0;
 #pragma omp parallel for schedule(dynamic,5) reduction(+:nodes,failed,bad) reduction(max:maxd)
 for(int q=0;q<n;q++){
  A o=os[q];B b=initb(o);C c{};
  for(int i=0;i<10;i++)for(int j=0;j<=i;j++)c[i][o[j]]=unit/(i+1);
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
