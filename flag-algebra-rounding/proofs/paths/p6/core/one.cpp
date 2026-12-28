// Check the one-blank one-error bound over all product Bernstein indices.
// All coefficients and gradients are in units of 1/54.
#include <array>
#include <vector>
#include <iostream>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <omp.h>
using namespace std;
using L=long long;
constexpr int Z[10]={19477,1477,-8603,-8603,1477,-9973,-5173,7547,7547,-5173};
int gram(int i,int j){return Z[5*((i/5)^(j/5))+(10+i-j)%5];}
int edge(int i,int j){return abs(i-j)==5 || (i/5==j/5 && (abs(i-j)==4||abs(i-j)==1));}
using Id=array<int,8>;
struct Term{
 int i,j,k;int dep[3]{},n=0,den=1;int val[3][20]{};
 int weight(int* x)const{
  int p=54/den;
  for(int q=0;q<n;q++)p*=val[q][x[dep[q]]];
  return p;
 }
 void read(int b,const vector<Id>* states){
  Id cnt[10]{};
  int ix[3];
  for(int &t:ix){int m;cin>>t>>m;assert(0<=t&&t<10&&0<=m&&m<8);cnt[t][m]++;}
  i=ix[0];j=ix[1];k=ix[2];
  for(int u=0;u<10;u++){
   int d=0;for(int y:cnt[u])d+=y;
   if(!d)continue;
   dep[n]=u;den*=(d==1?3:6); // (3)_d
   auto C=[](int a,int x){return x>a?0:x==0||x==a?1:a;};
   int h=0;
   for(auto &s:states[u]){
    int prod=1;
    for(int f=0;f<8;f++)prod*=C(s[f],cnt[u][f]);
    val[n][h++]=prod;
   }
   n++;
  }
  assert(54%den==0);
 }
};
struct Sum{
 int f=0;int g[10]{};
 void add(const Term&u,int* x){int w=u.weight(x);f+=w;g[u.i]+=w;g[u.j]+=w;g[u.k]+=w;}
 void check()const{
   assert(f>=0&&f<=2160);
   if(f<=24*54)return; // the crude per-monomial estimate suffices
   L t=0;
   for(int i=0;i<10;i++)for(int j=0;j<10;j++)t+=L(g[i])*g[j]*gram(i,j);
   // At rho=9/20, f+rho*norm <= 54*(40+10*rho).
   L cap=20*(40*54-f)+9*10*54;
   assert(t>=0&&81*t<=60000*cap*cap);
 }
};
struct Test{
 int b,flags;
 vector<Id> state[10];
 vector<Term> tt[10];
 int order[10];
 void read(){
  int n;cin>>b>>flags>>n;
  assert(b>0&&b<10&&n>0&&n<1000);
  int pos[10];int v=0;
  for(int j:{0,b})order[v++]=j;
  for(int i=0;i<10;i++){
   if(i!=0&&i!=b)order[v++]=i;
   vector<int> s;
   for(int m=0;m<8;m++)if((i==0||edge(i,0)==(m&1))&&(i==b||edge(i,b)==((m>>1)&1)))s.push_back(m);
   for(int a:s)for(int c:s)for(int d:s)if(a<=c&&c<=d){
    Id h{};h[a]++;h[c]++;h[d]++;state[i].push_back(h);
   }
   assert(state[i].size()==(i==0||i==b?20:4));
  }
  assert(v==10);for(int i=0;i<10;i++)pos[order[i]]=i;
  for(int i=0;i<n;i++){
   Term t{};t.read(b,state);
   tt[max({pos[t.i],pos[t.j],pos[t.k]})].push_back(t);
  }
  assert(cin.good());
 }
 template<int r> int inspect(int *x,const Sum&a)const{
  int ans=0;
  for(int d=0;d<4;d++){
   x[order[r]]=d;
   Sum s=a;
   for(const auto&t:tt[r])s.add(t,x);
   if constexpr(r==9){s.check();ans=max(ans,s.f);}
   else ans=max(ans,inspect<r+1>(x,s));
  }
  return ans;
 }
 int test(int q)const{
  int x[10]{};x[0]=q/20;x[b]=q%20;Sum s;
  for(int i=0;i<2;i++)for(const auto&t:tt[i])s.add(t,x);
  return inspect<2>(x,s);
 }
};
int main(){
 int n;cin>>n;assert(n>0&&n<1000);
 vector<Test> st(n);
 for(auto &a:st)a.read();
 vector<int> ans(n);
 #pragma omp parallel for schedule(dynamic,1)
 for(int t=0;t<400*n;t++){
  int v=st[t/400].test(t%400);
  #pragma omp critical
  ans[t/400]=max(ans[t/400],v);
 }
 for(int i=0;i<n;i++)cout<<st[i].b<<" "<<st[i].flags<<" "<<ans[i]<<"/54\n";
 cout<<"PASS one-error products checked "<<L(n)*400*65536<<" indices.\n";
}
