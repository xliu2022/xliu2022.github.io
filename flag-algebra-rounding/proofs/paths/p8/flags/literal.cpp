// Cross-check selected 9-vertex scores by literal 9! reordering.
// Only the already computed 8-vertex scores and their label map are shared.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using Z=__int128;
using P=array<int,9>;
using F=array<array<int,9>,9>;
using Mat=vector<vector<long long>>;
int fact(int n){return n?n*fact(n-1):1;}
int word(const F& G,const P& p,int n,int t=0){
 int a=0,i0=0;
 for(int i=0;i<n;i++)for(int j=max(i+1,t);j<n;j++)a|=G[p[i]][p[j]]<<i0++;
 return a;
}
F readword(uint64_t w,int n,int t=0){
 F G{};
 for(int i=0;i<n;i++)for(int j=max(i+1,t);j<n;j++){
  G[i][j]=G[j][i]=w&1;w>>=1;
 }
 assert(!w);return G;
}
P identity9(){P p;iota(p.begin(),p.end(),0);return p;}
struct Type {int mult;Mat vals;};
struct Level {
 int t,m;
 vector<int> canon,who;
 vector<Type> roots;
 void read(int k){
  t=k;m=(9+t)/2;
  int count,u;cin>>u>>count;assert(u==t);
  int R=1<<(t*(t-1)/2);
  int B=1<<((m-t)*(m+t-1)/2);
  who.assign(R,-1);canon.resize(B);
  int nn=0;
  for(int w=0;w<B;w++){
   F G=readword(w,m,t);int least=w;
   P p=identity9();
   do{least=min(least,word(G,p,m,t));}while(next_permutation(p.begin()+t,p.begin()+m));
   canon[w]=(least==w?nn++:canon[least]);
  }
  for(int i=0;i<count;i++){
   int x,n,d;cin>>x>>n>>d;
   if(n==0)continue;
   F H=readword(x,t);P p=identity9();int aut=0;
   do{aut+=word(H,p,t)==x;}while(next_permutation(p.begin(),p.begin()+t));
   assert(who[x]<0);who[x]=roots.size();
   Type a{fact(t)/aut,Mat(nn)};
   for(int j=0;j<n;j++){
    int l;cin>>l;assert(l>=0&&l<nn);
    a.vals[l].resize(d);
    for(auto&v:a.vals[l])cin>>v;
   }
   roots.push_back(move(a));
  }
  assert(cin);
 }
 Z add(const F& G,const P& p)const{
  if(roots.empty())return 0;
  int h=who[word(G,p,t)];
  if(h<0)return 0;
  const auto& r=roots[h];const auto& a=r.vals[canon[word(G,p,m,t)]];
  if(a.empty())return 0;
  P q=p;copy(p.begin()+m,p.end(),q.begin()+t);
  const auto& b=r.vals[canon[word(G,q,m,t)]];
  if(b.empty())return 0;
  Z v=0;
  for(int k=0;k<(int)a.size();k++)v+=Z(a[k])*b[k];
  return v*r.mult;
 }
};
int main(int argc,char**argv){
 assert(argc==4);
 vector<uint16_t> tab(1<<28);
 assert(ifstream(argv[1],ios::binary).read((char*)tab.data(),tab.size()*2));
 vector<Z> expected(274668);
 assert(ifstream(argv[2],ios::binary).read((char*)expected.data(),expected.size()*sizeof(Z)));
 vector<Z> s(12346);vector<uint64_t> masks(274668);
 for(auto&v:s){
  long long a,b;cin>>a>>b;v=Z(a)*(Z(1)<<60)+b;
 }
 for(auto&v:masks)cin>>v;
 array<Level,4> lev;for(int i=0;i<4;i++)lev[i].read(2*i+1);
 int eight=0;int bit=0;
 for(int j=1;j<8;j++)for(int i=0;i<j;i++,bit++)eight|=int(i+1==j)<<bit;
 int path=tab[eight];
 int used=0,paths=0;
 int ia=atoi(argv[3]);
 #pragma omp parallel for schedule(dynamic,1) reduction(+:used,paths)
 for(int h=0;h<274668;h++){
  F G=readword(masks[h],9);Z total=0;bool hit=false;
  for(int r=0;r<9;r++){
   int w=0,t=0;
   for(int j=1;j<9;j++)if(j!=r)for(int i=0;i<j;i++)if(i!=r)w|=G[i][j]<<t++;
   hit|=tab[w]==path;total+=s[tab[w]];
  }
  if(!hit&&h!=ia&&h%2003!=0)continue;
  paths+=hit;used++;
  P p=identity9();
  do{for(auto& q:lev)total+=q.add(G,p);}while(next_permutation(p.begin(),p.end()));
  assert(total==expected[h]);
 }
 assert(paths==136);
 cout<<"PASS literal 9! relabellings: "<<used<<" graphs including all "<<paths<<" with induced P8 and the noncycle maximizer"<<endl;
}
