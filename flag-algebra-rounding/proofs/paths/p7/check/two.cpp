
#include<bits/stdc++.h>
#include<omp.h>
using namespace std;
using U=uint64_t;
using I=long long;
struct Rec{U bad,clean;unsigned group;int h;};
int fact[]={1,1,2,6,24,120,720,5040,40320};
constexpr int G=16;
using Vec=array<int,G>;
Vec cap[7][40];
I powi(int x,int y){I a=1;for(int j=0;j<y;j++)a*=x;return a;}
int slot(int w){
 for(int i=0;i<8;i++)if((w&~(1<<i))==((1<<((i+7)%8))|(1<<((i+1)%8))))return i+1;
 return 0;
}
struct Item{
 Vec val;
 int bits[4]={},allowed[4]={},cnt=0,degree=0,tag=0;
 Item(Rec r,int mode){
  I p=1,q=r.h;
  int lab[4]={};
  auto g=r.group/(mode?10240:64);
  for(int i=3;i>=0;i--){lab[i]=g%10;g/=10;}
  int d[4]={};for(U z=r.bad;z;z>>=9){
   int mask=((z&511)-1)&15;assert(mask);d[__builtin_ctz(mask)]++;degree++;
  }
  for(int i:d)tag=tag*6+i,q*=fact[i];
  int k=0,v=0;int h[9][32]={},ns[9]={};
  for(U z=r.clean;z;z>>=9){
   int w=(z&511)-1,x=w>>5;
   h[x][w&31]++;ns[x]++;k++;
  }
  for(int i=0;i<8;i++)if(ns[i]){
   int t=ns[i];v+=t*t;
   q*=powi(t,t);
   unsigned sel=0;
   for(int j=0;j<32;j++)if(h[i][j]){
    int f=h[i][j];p*=powi(f,f);q*=fact[f];
    sel|=1u<<j;
   }
   int mask=mode?16:0;for(int j=0;j<4;j++)if(lab[j]==i)mask|=1<<j;
   if(mask){
    assert(cnt<4);
    bits[cnt]=(i<<8)+mask;allowed[cnt++]=int(sel);
   }else assert(sel==1);
  }
  for(int i=0;i<G;i++){
   I a=(p*cap[k][v][i]+q-1)/q;
   assert(a>0&&a<10000000);val[i]=a;
  }
 }
 inline bool ok(int w)const{
  for(int i=0;i<cnt;i++){
   int b=bits[i];
   int x=(w&15)+((w>>(b>>8))&16);
   if(!(unsigned(allowed[i])>>(x&b&31)&1u))return false;
  }
  return true;
 }
};
void add(Vec&v,const Vec&w){for(int i=0;i<G;i++)v[i]+=w[i];}
void take(Vec&v,const Vec&w){for(int i=0;i<G;i++)v[i]=max(v[i],w[i]);}
using R=array<Vec,6>;
using Key=array<long long,6>;
int main(int argc,char**argv){
 int t=atoi(argv[1]);assert(t==0||t==2);
 int i,g;
 while(cin>>i>>g)for(int&v:cap[i][g])cin>>v;
 ifstream in(t?"mat92":"mat90",ios::binary);
 map<unsigned,map<U,vector<Rec>>>all;
 Rec r;while(in.read((char*)&r,sizeof r))all[r.group][r.bad].push_back(r);
 vector<int>groups;for(auto&[k,v]:all)groups.push_back(k);
 assert(groups.size()==(t?3744:710));
 #pragma omp parallel for schedule(dynamic,1)
 for(int it=0;it<groups.size();it++){
  int g=groups[it];
  map<pair<int,int>,vector<vector<Item>>>rows;
  for(auto&[b,cs]:all.at(g)){
   vector<Item>s;for(auto&r:cs)s.emplace_back(r,t);
   rows[{s[0].degree,s[0].tag}].push_back(move(s));
  }
  // All letters are coupled via a single independent representative in each group.
  R best[10]={};
  for(int w=0;w<(t?4096:16);w++){
   R vals={};
   for(auto&[key,ls]:rows){
    Vec cur={};
    for(auto&L:ls){
     if(L.size()==1){if(L[0].ok(w))take(cur,L[0].val);}
     else{
      Vec a={};
      for(auto&s:L)if(s.ok(w))add(a,s.val);
      take(cur,a);
     }
    }
    add(vals[key.first],cur);
   }
   R&z=best[slot(w>>4)];
   for(int u=0;u<(t?5:6);u++)take(z[u],vals[u]);
  }
  ostringstream out;
  for(int h=0;h<(t?10:1);h++)for(int j=0;j<(t?5:6);j++)if(best[h][j][0]){
   out<<g<<" "<<h<<" "<<j;
   for(int a:best[h][j])out<<" "<<a;
   out<<"\n";
  }
  #pragma omp critical
  cout<<out.str();
 }
}

