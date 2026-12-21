// Second 8-point check. Pin an arbitrary 7-point representative of a highest
// face, try each of its vertices as the one outside the common six-set.
// Generate lower-ranked eligible faces by all permutations of their 7 places.
// No canonical 6-set in this gluing step. The shared lookup is validated below.
#include "base.h"
using Z=__int128_t;
vector<int> edges,pairs0,tri;
struct Job{int h,y,i;};
int main(int argc,char**argv){
 check(argc==3);init();
 int bound=stoi(argv[2]);check(bound>=500000000&&bound<=520000000);
 Z den=Z(5040)*10000000*10000000,limit=den/1000000000*8*bound;
 vector<Z>s(gs.size());ifstream file(argv[1],ios::binary);
 check(bool(file.read((char*)s.data(),s.size()*sizeof(Z))));check(file.peek()==EOF);
 vector<int> ids(s.size());iota(ids.begin(),ids.end(),0);
 sort(ids.begin(),ids.end(),[&](int a,int b){return s[a]>s[b]||(s[a]==s[b]&&a<b);});
 while(!ids.empty()&&7*s[ids.back()]+s[ids[0]]<=limit)ids.pop_back();
 for(int j=0;j<128;j++)if(__builtin_popcount(j)==4)edges.push_back(j);
 for(int j=0;j<64;j++){
  if(__builtin_popcount(j)==2)pairs0.push_back(j);
  if(__builtin_popcount(j)==3)tri.push_back(j);
 }
 vector<vector<int>> by6(32768);
 for(int j:ids){
  array<int,7> perm={1,2,4,8,16,32,64};
  do{
   U g=0;
   for(U a=gs[j];a;a&=a-1){
    int W=edges[__builtin_ctzll(a)],t=0;
    for(;W;W&=W-1)t|=perm[__builtin_ctz(W)];
    g|=U(1)<<id[t];
   }
   check(index7(g)==j);
   by6[g&32767].push_back(int(g>>15));
  }while(next_permutation(perm.begin(),perm.end()));
 }
 for(auto&d:by6){
  sort(d.begin(),d.end());d.erase(unique(d.begin(),d.end()),d.end());
 }
 vector<Job> jobs;
 for(int j:ids)if(8*s[j]>limit)for(int i=0;i<7;i++){
  int b=0,k=0;
  for(int t:edges)if(!(t>>i&1))b|=int((gs[j]>>id[t])&1)<<k++;
  for(int y:by6[b]){
   int h=index7(b|(U(y)<<15));
   if(s[h]<=s[j]&&s[j]+7*s[h]>limit)jobs.push_back({j,y,i});
  }
 }
 cout<<"independent layout: "<<ids.size()<<" potential face types, "<<jobs.size()<<" pairs; "<<32768ULL*jobs.size()<<" completions"<<endl;
 long long bad=0;Z best=0;
 #pragma omp parallel for schedule(dynamic,1) reduction(+:bad)
 for(int q=0;q<int(jobs.size());q++){
  auto [j,y,i]=jobs[q];vector<int>D;
  for(int t=0;t<7;t++)if(t!=i)D.push_back(1<<t);
  auto lift=[&](int u){int z=0;for(;u;u&=u-1)z+=D[__builtin_ctz(u)];return z;};
  int H[256]={};
  for(int e:edges)H[e]=int(gs[j]>>id[e]&1);
  for(int a=0;a<20;a++)H[lift(tri[a])|128]=y>>a&1;
  auto face=[&](int omit){
   U g=0;int k=0;
   for(int t=0;t<256;t++)if(!(omit&t)&&__builtin_popcount(t)==4)g|=U(H[t])<<k++;
   return g;
  };
  Z initScore=s[j]+s[index7(face(1<<i))];int T[6][1024],msk[6]={};
  for(int r=0;r<6;r++){
   for(int a=0;a<15;a++)if(!(pairs0[a]>>r&1))msk[r]|=1<<a;
   U baseline=face(D[r]);
   vector<U> bit;
   for(int a=0;a<15;a++)if(msk[r]>>a&1){
    int m=lift(pairs0[a])|(1<<i)|128;H[m]=1;
    bit.push_back(face(D[r])^baseline);H[m]=0;
   }
   U v=baseline;T[r][0]=index7(v);
   for(int a=1;a<1024;a++){
    v^=bit[__builtin_ctz(a)];T[r][a^(a>>1)]=index7(v);
   }
  }
  Z mx=0;
  for(int a=0;a<32768;a++){
   Z t=initScore;
   for(int r=0;r<6;r++){
    int k=T[r][extract_bits(a,msk[r])];
    if(k<0){t=0;break;}t+=s[k];
   }
   mx=max(mx,t);if(t>limit)bad++;
  }
  #pragma omp critical
  best=max(best,mx);
 }
 cout<<"second screen max "<<setprecision(16)<<double(best)/double(8*den)<<", violations "<<bad<<endl;
 check(bad==0);
}
