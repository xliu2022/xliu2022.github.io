// Exact ten-vertex verifier. No nauty, floating point or search tables.
// stdin: nine-card masks and selected six/eight-root integer factors.
#include <bits/stdc++.h>
#include <omp.h>
#ifdef __BMI2__
#include <immintrin.h>
#endif
using namespace std;
#ifdef NDEBUG
#error "Need assertions"
#endif
using Z=__int128_t;
using U=uint64_t;
// Pack selected bits in increasing order of their positions.
inline U extract_bits(U word, U mask) {
#ifdef __BMI2__
  return _pext_u64(word, mask);
#else
  U result = 0, out = 1;
  while (mask) {
    const U bit = mask & -mask;
    if (word & bit) result |= out;
    mask ^= bit;
    out <<= 1;
  }
  return result;
#endif
}
using T=uint16_t;
using I=uint32_t;
constexpr int K=12346,N=274668,A=40320;
inline int ix(int a,int b){if(b>a)swap(a,b);return a*(a-1)/2+b;}
inline U edge(int i,int j){return U(1)<<ix(i,j);}
string show(Z z){if(z<0)return "-"+show(-z); if(z<10)return to_string(int(z));return show(z/10)+char('0'+z%10);}
template<class X> void load(const char* s,X* p,size_t n){
 ifstream f(s,ios::binary);assert(f.read((char*)p,n*sizeof(X)));assert(f.peek()==EOF);
}
vector<I> hosts(const char* file,int n,int expected){
 ifstream in(file);string line;vector<I> h;
 while(in>>line){
  assert(line[0]==63+n);I v=0;
  for(int j=0;j<n*(n-1)/2;j++)v|=I((line.at(j/6+1)-63)>>(5-j%6)&1)<<j;
  h.push_back(v);
 }
 assert(int(h.size())==expected);return h;
}
template<int n> struct Label{
 static constexpr int L=1<<n;
 using Perm=array<int,n>;
 vector<Perm> p;
 vector<array<unsigned char,L>> move,inv;
 vector<vector<int>> aut;
 vector<T> relabel,type;
 Label(vector<I> g,const T*check=nullptr){
  int m=n*(n-1)/2,sz=1<<m;
  Perm pi;iota(pi.begin(),pi.end(),0);
  do{
   array<unsigned char,L> a{},b{};
   for(int j=1;j<L;j++)a[j]=a[j&(j-1)]|(1<<pi[__builtin_ctz(j)]);
   for(int j=0;j<L;j++)b[a[j]]=j;
   p.push_back(pi);move.push_back(a);inv.push_back(b);
  }while(next_permutation(pi.begin(),pi.end()));
  assert(p.size()<65535);
  int count=(m+6)/7;
  vector<I> tables(count*128*p.size());
  for(int k=0;k<int(p.size());k++){
   I to[28]={};
   for(int i=0;i<n;i++)for(int j=0;j<i;j++)to[ix(i,j)]=I(edge(p[k][i],p[k][j]));
   for(int b=0;b<count;b++)for(int w=1;w<128;w++)
    tables[(128*b+w)*p.size()+k]=tables[(128*b+(w&(w-1)))*p.size()+k]|to[7*b+__builtin_ctz(w)];
  }
  aut.resize(g.size());relabel.resize(sz,T(-1));type.resize(sz,T(-1));
  // On 8 points the separate enumeration already checked that orbits partition all masks.
  #pragma omp parallel for schedule(dynamic) if(n==8)
  for(int i=0;i<int(g.size());i++){
   const I* tbl[4];
   for(int j=0;j<count;j++)tbl[j]=tables.data()+(128*j+((g[i]>>(7*j))&127))*p.size();
   for(int k=0;k<int(p.size());k++){
    I v=0;
    for(int j=0;j<count;j++)v|=tbl[j][k];
    if(check)assert(check[v]==i);
    assert(type[v]==T(-1)||type[v]==i);
    type[v]=i;relabel[v]=k;
    if(v==g[i])aut[i].push_back(k);
   }
   assert(!aut[i].empty());
  }
  assert(find(type.begin(),type.end(),T(-1))==type.end());
 }
};
struct Gram{
 int w;vector<vector<int64_t>> row;
 void read(int base,int n,vector<T>&dest){
  int r;assert(cin>>r>>w);assert(0<=r&&r<65535&&w>=1&&w<=272);
  row.assign(r+1,vector<int64_t>(w));dest.assign(n*base,0);
  for(int i=1;i<=r;i++){
   int k;assert(cin>>k);assert(k>=0&&k<n*base&&!dest.at(k));dest[k]=i;
   for(auto &x:row[i]){assert(cin>>x);assert(x>-(1LL<<41)&&x<(1LL<<41));}
  }
 }
 inline Z dot(T i,T j)const{
  if(!i||!j)return 0;
  const auto&a=row[i];const auto&b=row[j];Z z=0;
  for(int k=0;k<w;k++)z+=Z(a[k])*b[k];
  return z;
 }
};
struct Part{U root=0,ex[4]={},link[4][4]={};int out[4]={};};
vector<Part> parts(int n){
 vector<Part> ar;
 for(int k=0;k<1024;k++)if(__builtin_popcount(k)==n){
  Part z;int q=0;
  for(int i=0;i<10;i++){
   if(k>>i&1){for(int j=0;j<i;j++)if(k>>j&1)z.root|=edge(i,j);}
   else z.out[q++]=i;
  }
  for(int i=0;i<q;i++){
   for(int j=0;j<10;j++)if(k>>j&1)z.ex[i]|=edge(z.out[i],j);
   for(int j=0;j<q;j++)if(i!=j)z.link[i][j]=edge(z.out[i],z.out[j]);
  }
  ar.push_back(z);
 }
 return ar;
}
struct Record{long count=0;Z high=-(Z(1)<<121);U example=0;
 void include(Z v,U h,long c=1){if(v>high||(v==high&&h<example))high=v,example=h;count+=c;}
};
int main(int argc,char** argv){
 assert(argc==5);
 double clock0=omp_get_wtime();
 vector<U> nine(N);vector<Z> score(K);
 load(argv[2],score.data(),score.size());for(auto&z:score)assert(z>-(Z(1)<<110)&&z<(Z(1)<<110));
 for(U&v:nine){assert(cin>>v);assert(v<(U(1)<<36));}
 vector<T> check(1U<<28);load(argv[1],check.data(),check.size());
 auto h8=hosts(argv[3],8,K);auto h6=hosts(argv[4],6,156);
 Label<8> L8(h8,check.data());check.clear();check.shrink_to_fit();
 Label<6> L6(h6);
 Gram x,y;vector<T> id8,id6;x.read(256,K,id8);y.read(8192,156,id6);
 for(int b=0;b<K;b++)for(int i=0;i<256;i++){
  int u=i;
  for(int k:L8.aut[b])u=min(u,int(L8.move[k][i]));
  if(i!=u)assert(!id8[256*b+i]),id8[256*b+i]=id8[256*b+u];
 }
 auto code=[](int a,int b,int f){return f*4096+64*min(a,b)+max(a,b);};
 vector<T> raw6(id6);
 for(int b=0;b<156;b++)for(int j=0;j<8192;j++){
  int u=8192;
  for(int k:L6.aut[b])u=min(u,code(L6.move[k][j&63],L6.move[k][(j>>6)&63],j>>12));
  if(j!=u)assert(!raw6[8192*b+j]);
  id6[8192*b+j]=raw6[8192*b+u];
 }
 vector<T> look(32768ul*8192);
 #pragma omp parallel for schedule(static)
 for(int v=0;v<32768;v++){
  auto &p=L6.inv[L6.relabel[v]];
  for(int j=0;j<8192;j++)look[v*8192+j]=id6[8192*L6.type[v]+code(p[j&63],p[(j>>6)&63],j>>12)];
 }
 U incident[10]={};for(int i=0;i<10;i++)for(int j=0;j<i;j++)incident[i]|=edge(i,j),incident[j]|=edge(i,j);
 auto a=parts(8),b=parts(6);assert(a.size()==45&&b.size()==210);
 cerr<<"labels ready, seconds "<<omp_get_wtime()-clock0<<endl;
 U cyc=edge(0,7);for(int j=1;j<8;j++)cyc|=edge(j-1,j);int cycle=L8.type[cyc];
 // Classify the two spare points using the labels on a fixed eight-cycle.
 int role[256];
 for(int w=0;w<256;w++){
  int u=-1;
  for(int j=0;j<8;j++){
    bool ok=true;
    for(int k=0;k<8;k++)if(k!=j && bool(w>>k&1)!=bool(h8[cycle]&edge(k,j)))ok=false;
    if(ok){assert(u<0);u=j;}
  }
  role[w]=u;
 }
 constexpr int NT=225;
 auto eval=[&](U h){
  int c=0,k=0,d=0;Z s8=0,s6=0,s9=0;
  for(const auto&t:a){
   int v=extract_bits(h,t.root),i=L8.type[v];
   s9+=score[i];c+=i==cycle;
   const auto& p=L8.inv[L8.relabel[v]];
   if(i==cycle){
    int l=role[p[extract_bits(h,t.ex[0])]],r=role[p[extract_bits(h,t.ex[1])]];
    k+=(l<0)+(r<0);
    if(l>=0&&r>=0&&l!=r)d+=bool(h&t.link[0][1])!=bool(h8[cycle]&edge(l,r));
   }
   T u=id8[256*i+p[extract_bits(h,t.ex[0])]];
   if(u)s8+=x.dot(u,id8[256*i+p[extract_bits(h,t.ex[1])]]);
  }
  if(y.row.size()>1)for(const auto&t:b){
   const T *l=look.data()+8192*extract_bits(h,t.root);
   int m[4];for(int j=0;j<4;j++)m[j]=extract_bits(h,t.ex[j]);
   auto f=[&](int i,int j){return l[(m[i]<<6)+m[j]+4096*bool(h&t.link[i][j])];};
   for(int j=1;j<=3;j++){
    T r=f(0,j);
    if(r)s6+=y.dot(r,f(j%3+1,(j+1)%3+1));
   }
  }
  assert(c<=4&&k<=2*c&&d<=c);return make_pair((c*9+k)*5+d,2*s9+s8*(3628800/45)+s6*(3628800/630));
 };
 Record tally[NT];
 // Every graph can be ordered with a maximum-degree vertex last.
 // Its other nine vertices can be sent to a representative in the nine-list.
 #pragma omp parallel
 {
  Record cur[NT];
  #pragma omp for schedule(dynamic,24)
  for(int i=0;i<N;i++){
   int d[9],mx=0;for(int j=0;j<9;j++)mx=max(mx,d[j]=__builtin_popcountll(nine[i]&incident[j]));
   for(int w=0;w<512;w++){
    int m=__builtin_popcount(w);if(m<mx)continue;
    bool keep=true;
    if(m==mx)for(int j=0;j<9;j++)if((w>>j&1)&&d[j]==m){keep=false;break;}
    if(!keep)continue;
    U h=nine[i]|(U(w)<<36);auto z=eval(h);cur[z.first].include(z.second,h);
   }
  }
  #pragma omp critical
  for(int i=0;i<NT;i++)if(cur[i].count)tally[i].include(cur[i].high,cur[i].example,cur[i].count);
 }
 for(int i=0;i<NT;i++){
  auto t=tally[i];if(!t.count)continue;
  cout<<i/45<<" "<<(i/5)%9<<" "<<i%5<<" "<<t.count<<" "<<t.example<<" "<<show(t.high)<<"\n";
 }
 string extra;assert(!(cin>>extra));
 cerr<<"complete, seconds "<<omp_get_wtime()-clock0<<endl;
}
