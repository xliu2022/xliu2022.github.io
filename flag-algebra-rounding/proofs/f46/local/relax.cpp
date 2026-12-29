// Compare every deterministic code with its nearest row. Adapt the admissibility
// and repeated-label enumeration of root.cpp, compute more Taylor coefficients.
#define main old_root_main
#include "root.cpp"
#undef main
#include <cstring>
#include <unordered_map>
struct PairT{int a[28][28]{};};
void inc(PairT& f,M h){
 bits(h,[&](int j){bits(h&((1u<<j)-1),[&](int k){f.a[j][k]++;});});
}
struct Data{
 int32_t s,d,fs,H,diff;
 int32_t flip[28],err[28];
 int32_t G28,C28;
 int32_t g[28],f[28][5],fg[28][3][28];
};
static_assert(sizeof(Data)==(7+3*28+28*89)*sizeof(int32_t));
int main(int argc,char**v){
 if(argc!=3)return 1;init();
 ifstream catalog(v[1]);vector<M> codes;
 for(string t;catalog>>t;)codes.push_back(decode(t,8));
 assert(codes.size()==12346);
 auto mp=orbit(codes);
 vector<Data> result(codes.size());
 vector<Vec> grad0(28);vector<PairT> hess0(28);
 for(auto t:sky)bits(t.b,[&](int i){bits(t.h,[&](int j){grad0[i][j]++;});inc(hess0[i],t.h);});
 for(auto a:grad0)assert(accumulate(a.begin(),a.end(),0)==5*8640);
 // Cancel on five-subsets, even if the root plays different roles before
 // and after repair. Exactly one of the listed bit patterns can match s.
 unordered_map<M,M> success;
 for(const auto&t:sky)success[t.h]|=t.b;
 for(auto&t:sky)t.b=success.at(t.h);
 #pragma omp parallel for schedule(dynamic,8)
 for(int row=0;row<12346;row++){
  M s=codes[row];auto&r=result[row];int d;M near=nearest(s,d);r.s=s;r.d=d;
  Vec grad{},shared{};PairT hess{};
  for(auto t:sky)if((s&t.h)==t.v){
   r.fs++;bits(t.h,[&](int i){grad[i]++;});bits(near&t.b,[&](int j){shared[j]++;});
   inc(hess,t.h);
  }
  for(int j=0;j<28;j++){
   M f=s^(1u<<j);r.flip[j]=mp[f];
   for(auto t:fees[j])if((s&t.h)==t.v){
    assert(!(t.h>>j&1));int w=1,k=t.partner;
    if(k>=0){assert(!((t.h>>k)&1));assert(pc((adj[j]^adj[k])&~((1u<<j)|(1u<<k)))>=10);
     M ex=~((1u<<j)|(1u<<k));
     if(!((s^adj[j])&ex))w=0;
     if(!((s^adj[k])&ex))w=2;
    }
    int c=w*t.val;
    int ix=t.t;
    if(ix==2){ix=t.val==24?2:t.val==12?3:t.val==6?4:5;assert(ix<5||t.val==16);}
    if(ix==4||ix==5)ix=4; // both final costs use a common safe majorant
    r.f[j][ix]+=c;
    auto& a=r.fg[j][t.t];
    bits(t.h,[&](int k){a[k]+=c;});
    if(k>=0)a[k]+=2*c;
    a[j]+=(5-pc(t.h)-(k>=0?2:0))*c;
   }
   int fd;M other=nearest(f,fd);
   auto err=[&](M a){int bad=0;bits(a,[&](int i){bad+=i!=j&&((s^adj[i])>>j&1);});return (1024*bad+pc(a)-1)/pc(a);};
   r.H+=(r.err[j]=max(err(near),err(other)));
  }
  bits(near,[&](int i){
   long long sum=0,sq=0,h=0;
   for(int j=0;j<28;j++){
    long long y=grad0[i][j]-grad[j];sum+=y;sq+=y*y;
    for(int k=0;k<j;k++){long long z=hess0[i].a[j][k]-hess.a[j][k];h+=z*z;}
   }
   long long G=28*sq-sum*sum;
   assert(G>=0&&G<INT32_MAX&&h<INT32_MAX);
   r.G28=max(r.G28,(int)G);
   r.C28=max(r.C28,(int)h); // total sum of squared pair coefficients before centering
   r.diff=max(r.diff,8640+r.fs-2*shared[i]);
  });
  int first=__builtin_ctz(near);
  for(int j=0;j<28;j++)r.g[j]=grad0[first][j]-grad[j];
 }
 ofstream out(v[2],ios::binary);out.write((char*)result.data(),result.size()*sizeof(result[0]));return 0;
}
