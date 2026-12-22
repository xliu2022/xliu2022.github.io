// Alternate verifier. Use every labelled legal hypergraph for each colour
// multiset. No binary tables, no graph orbits, no packed flag products.
#include <bits/stdc++.h>
#include <omp.h>
#ifdef __BMI2__
#include <immintrin.h>
#endif
#ifdef NDEBUG
#error Assertions must be enabled
#endif
using namespace std;
using Z=__int128_t;using I=long long;
constexpr I P=100000000,U=49*P;
constexpr int dim=14820,flags=8004,K=4;
int pow7[]={1,7,49,343,2401,16807,117649},len[]={0,0,0,1,4,10,20};
int tri[6][6][6],inside[64],idx[64];
array<int,3> trip[20];
using Vec=array<int,7>;
vector<Vec> autos;
vector<int> hosts[7];
Vec digits[117649];
int tmp(int i,int j,int k){return (1<<i)|(1<<j)|(1<<k);}
bool model[128];
bool templateEdge(int i,int j,int k){return model[tmp(i,j,k)];}
int kind(int i,int j,int k){
 if(i==j&&j==k)return -1;
 if(templateEdge(i,j,k))return 0;
 return (i==j||i==k||j==k)?1:2;
}
int sub(int g,int mask){
 #ifdef __BMI2__
 return _pext_u32(g,inside[mask]);
 #else
 int z=0,m=inside[mask],bit=1;
 while(m){if(g&m&-m)z|=bit;bit<<=1;m-=m&-m;}
 return z;
 #endif
}
void start(){
 for(int i=0;i<pow7[6];i++)for(int j=0;j<6;j++)digits[i][j]=i/pow7[j]%7;
 for(string f:{"124","137","156","235","267","346","457","126","134","157","237","245","356","467"})
     model[tmp(f[0]-'1',f[1]-'1',f[2]-'1')]=true;
 Vec a{0,1,2,3,4,5,6};
 do{
    bool ok=true;
    for(int i=0;i<7;i++)for(int j=0;j<i;j++)for(int k=0;k<j;k++)
       if(templateEdge(i,j,k)&&!templateEdge(a[i],a[j],a[k]))ok=false;
    if(ok)autos.push_back(a);
 }while(next_permutation(a.begin(),a.end()));
 assert(autos.size()==42);
 int m=0;
 for(int q=0;q<64;q++)if(__builtin_popcount(q)==3){
    int t=0;for(int l=0;l<6;l++)if(q>>l&1)trip[m][t++]=l;
    idx[q]=m;
    for(int b=0;b<64;b++)if((q&b)==q)inside[b]|=1<<m;
    ++m;
 }
 for(int i=0;i<6;i++)for(int j=0;j<6;j++)for(int k=0;k<6;k++)tri[i][j][k]=idx[tmp(i,j,k)];
 // Check absence of the two forbidden subgraphs by direct embeddings.
 vector<int> forbid;Vec p{0,1,2,3,4,5,6};
 do{
   auto t=[&](int i){return 1<<tri[p[i]][p[(i+1)%5]][p[(i+2)%5]];};
   forbid.push_back(t(0)|t(1)|t(2)|t(3)|t(4));
   forbid.push_back(t(0)|t(1)|(1<<tri[p[0]][p[2]][p[3]]));
 }while(next_permutation(p.begin(),p.begin()+6));
 vector<unsigned char> bad(1<<20);
 for(int g:forbid)bad[g]=1;
 for(int j=0;j<20;j++)for(int g=0;g<1<<20;g++)if(g>>j&1)bad[g]|=bad[g^(1<<j)];
 for(int n:{2,4,5,6})for(int g=0;g<1<<len[n];g++)if(!bad[g])hosts[n].push_back(g);
 assert(hosts[6].size()==29128);
}
struct Map{Vec p,q;}; // p lists old positions in their new order, q renames colours
int recolour(int c,int n,const Map&t){
 int u=0;for(int i=0;i<n;i++)u+=pow7[i]*t.q[digits[c][t.p[i]]];return u;
}
int shuffleMask(int g,int n,const Vec&p){
 int v=0;
 for(int i=0;i<len[n];i++){
    auto [a,b,c]=trip[i];
    v|=((g>>tri[p[a]][p[b]][p[c]])&1)<<i;
 }
 return v;
}
using Key=array<int,4>;
struct Can{int c,g;vector<Map> to;};
map<pair<int,int>,vector<Map>> cmaps;
Can canon(int n,int c,int g){
 auto&trans=cmaps[{n,c}];
 if(trans.empty()){
    int best=INT_MAX;
    for(auto&q:autos){
       Vec p={0,1,2,3,4,5,6};
       do{Map u{p,q};int k=recolour(c,n,u);
         if(k<best){best=k;trans.clear();}
         if(k==best)trans.push_back(u);
       }while(next_permutation(p.begin(),p.begin()+n));
    }
 }
 Can r{recolour(c,n,trans.front()),INT_MAX,{}};
 for(auto&t:trans){
    int l=shuffleMask(g,n,t.p);
    if(l<r.g){r.to.clear();r.g=l;}
    if(l==r.g)r.to.push_back(t);
 }
 return r;
}
bool err(int n,int c,int g){
 auto&a=digits[c];
 for(int i=0;i<len[n];i++){
    auto [x,y,z]=trip[i];int k=kind(a[x],a[y],a[z]);
    if(k>=0&&((k==0)!=bool(g>>i&1)))return true;
 }
 return false;
}
int cmask(int c,int b){
 int x=0,t=0;for(int i=0;i<6;i++)if(b>>i&1)x+=pow7[t++]*digits[c][i];return x;
}
struct Small{int d=-1;int moves[7];};
struct Large{int j[7];bool ok=false;};
map<Key,int> degrees,moves,sizes;
using Pair=pair<int,int>;
map<Pair,array<Small,4>> tab4;
map<Pair,Large> tab5;
void fillmaps(int c,int n,bool index){
 for(int g:hosts[n]){
    auto repr=canon(n,c,g);
    bool valid=err(n,c,g);
    if(n==4){
       auto&entry=tab4[{c,g}];if(!valid)continue;
       for(int i=0;i<4;i++){
          Key d{INT_MAX};array<Key,7> u;for(auto&x:u)x[0]=INT_MAX;
          for(auto&v:repr.to){
             int b=find(v.p.begin(),v.p.end(),i)-v.p.begin();
             d=min(d,Key{repr.c,repr.g,b,0});
             for(int j=0;j<7;j++)u[j]=min(u[j],Key{repr.c,repr.g,b,v.q[j]});
          }
          entry[i].d=degrees[d];
          for(int j=0;j<7;j++)if(j!=digits[c][i])entry[i].moves[j]=moves[u[j]];
       }
    }else{
       auto&entry=tab5[{c,g}];if(!valid)continue;
       entry.ok=true;int y=sizes[{repr.c,repr.g,0,0}]*7;
       for(int j=0;j<7;j++){
         int h=7;for(auto&v:repr.to)h=min(h,v.q[j]);
         entry.j[j]=y+h;
       }
    }
 }
}
vector<int> col;
void labels(){
 set<int> four,five;
 for(int i=0;i<pow7[6];i++){
    auto&v=digits[i];if(!is_sorted(v.begin(),v.begin()+6,greater<int>()))continue;
    if(canon(6,i,0).c!=i)continue;
    col.push_back(i);
    for(int b=0;b<64;b++){
       int n=__builtin_popcount(b);if(n==4)four.insert(cmask(i,b));
       if(n==5)five.insert(cmask(i,b));
    }
 }
 assert(col.size()==28);
 for(int pass=0;pass<=1;pass++){
    for(int c:four)fillmaps(c,4,pass);
    for(int c:five)fillmaps(c,5,pass);
    for(auto*p:{&degrees,&moves,&sizes}){int u=0;for(auto&x:*p)x.second=u++;}
 }
 assert(degrees.size()==112&&moves.size()==656&&sizes.size()==995);
}
int flag2[2401][16],flag4[16807][1024];
void dictionary(const char*file){
 ifstream in(file);int n,c,g,id;set<int> used;
 while(in>>n>>c>>g>>id){
   assert((n==2||n==4)&&c>=0&&c<pow7[n/2+3]&&g>=0&&g<(1<<len[n/2+3]));
   assert(id>=0&&id<flags&&err(n/2+3,c,g));
   int &q=n==2?flag2[c][g]:flag4[c][g];
   assert(q==0&&used.insert(id).second);q=id+1;
 }
 assert(used.size()==flags);
}
struct View{
 int c,edges[10];
 int get(int g,int k)const{
    int z=0;
    for(int i=0;i<len[k/2+3];i++)z|=((g>>edges[i])&1)<<i;
    if(k==4)return flag4[c][z];
    int b=c%49+(c/49%7)*343+(c/343)*49,w=(z&12)+((z&1)<<1)+((z&2)>>1);
    return (c<b||(c==b&&z<=w))?flag2[c][z]:flag2[b][w];
 }
};
struct Cut{int root,k;vector<array<View,2>> data[16];};
vector<Cut> views(int c){
 vector<Cut> result;
 for(int a=1;a<63;a++){
   int n=__builtin_popcount(a);if(n!=2&&n!=4)continue;
   for(int w=1;w<64;w++){
      int v=63^a^w;
      if((w&a)||w>=v||__builtin_popcount(w)!=(6-n)/2)continue;
      Cut cut{a,n,{}};
      for(int g:hosts[n]){
         auto r=canon(n,cmask(c,a),g);
         for(auto&t:r.to){
            array<View,2> pair{};
            for(int k=0;k<2;k++){
               Vec order{};int m=0;
               for(int bit:{a,k?v:w})for(int j=0;j<6;j++)if(bit>>j&1)order[m++]=j;
               auto&x=pair[k];Vec p{};
               for(int j=0;j<m;j++){
                  p[j]=order[t.p[j]];
                  x.c+=pow7[j]*t.q[digits[c][p[j]]];
               }
               for(int j=0;j<len[m];j++){auto [u,y,z]=trip[j];x.edges[j]=tri[p[u]][p[y]][p[z]];}
            }
            cut.data[g].push_back(pair);
         }
      }
      result.push_back(move(cut));
   }
 }
 assert(result.size()==60);return result;
}
struct Cert{
 I t,r,goal,p;vector<I> x;vector<Z> extra;
 Cert(const char* name){
    ifstream f(name);int k; f>>t>>r>>goal>>p>>k;
    assert(f&&k==K&&0<t&&t<P/4&&r>0&&r<=P&&p==25063000&&goal>0&&goal<=P);
    x.resize(dim+flags*K);
    for(int j=0;j<int(x.size());j++){
      f>>x[j];assert(f&&x[j]>=-40*P&&x[j]<=40*P);
      if(j<892)assert(x[j]>=0);
    }
    extra.resize(sizes.size(),-1);
    for(auto&[key,e]:tab5)if(e.ok){
      int u=e.j[0]/7;Z s=0;
      for(int j=0;j<7;j++)for(int l=0;l<j;l++){
         I a=x[892+e.j[j]]-x[892+e.j[l]];s+=7*Z(a)*a;
      }
      I w=0;
      for(int z=43;z>=0;z--){
         I a=w+(1LL<<z);if(Z(a)*a<=s)w=a;
      }
      if(Z(w)*w<s)++w;
      assert(Z(w)*w>=s&&(!w||Z(w-1)*(w-1)<s));
      Z z=Z(w)*r*7;
      for(int j:e.j)z-=7*P*Z(x[892+j]);
      if(extra[u]!=-1)assert(extra[u]==z);
      extra[u]=z;
    }
 }
};
struct Rec4{int h[4],at[4],a,b,mask;const array<Small,4>*data[16];};
struct Rec5{int j,mask;const Large*data[1024];};
struct Group{
 Vec c;array<int,20> type,flip;
 vector<Rec4> fourth;vector<Rec5> fifth;vector<Cut> gram;
 Group(int code):c(digits[code]),gram(views(code)){
   for(int j=0;j<20;j++){
      auto [x,y,z]=trip[j];type[j]=kind(c[x],c[y],c[z]);flip[j]=idx[63-tmp(x,y,z)];
   }
   for(int b=0;b<64;b++){
      int n=__builtin_popcount(b);if(n!=4&&n!=5)continue;
      int colr=cmask(code,b);int j=__builtin_ctz(b^63);
      if(n==4){
         int l=__builtin_ctz((b^63)^(1<<j));
         Rec4 e{};e.mask=b;e.a=c[j];e.b=c[l];int h=0;
         for(int i=0;i<6;i++)if(i!=j&&i!=l){e.h[h]=tri[i][j][l];e.at[h++]=c[i];}
         for(int g:hosts[4])e.data[g]=&tab4.at({colr,g});
         fourth.push_back(e);
      }
      if(n==5){
         Rec5 e{};e.j=c[j];e.mask=b;
         for(int g:hosts[5])e.data[g]=&tab5.at({colr,g});
         fifth.push_back(e);
      }
   }
 }
};
struct Bilin{int a,b;I w;};
string num(Z x){if(x<0)return "-"+num(-x);return x<10?string(1,'0'+int(x)):num(x/10)+char('0'+x%10);}
int main(int argc,char**argv){
 assert(argc>=3);start();labels();dictionary(argv[1]);
 vector<Cert> cert;
 for(int j=2;j<argc;j++)cert.emplace_back(argv[j]);
 vector<Group> groups;for(int i:col)groups.emplace_back(i);
 vector<Z> high(cert.size(),-(Z(1)<<125));int clean=0,active=0;
 #pragma omp parallel reduction(+:clean,active)
 {
    vector<Z> best(cert.size(),-(Z(1)<<125));
    vector<Bilin> v;
    #pragma omp for schedule(dynamic,512)
    for(int i=0;i<int(groups.size()*hosts[6].size());i++){
       auto&u=groups[i/hosts[6].size()];int g=hosts[6][i%hosts[6].size()];
       int bad[20],cnt[3]{},yes[3]{},miss[3]{},ex[3]{};
       for(int j=0;j<20;j++){
          int b=u.type[j];bool has=(g>>j)&1;
          bad[j]=b>=0&&has!=(b==0)?b:-1;
          if(bad[j]!=-1)cnt[b]++;
       }
       if(!cnt[0]&&!cnt[1]&&!cnt[2]){clean++;continue;}
       active++;
       for(int j=0;j<20;j++)if(bad[j]>=0){
          int b=bad[j],l=u.flip[j];
          yes[b]+=u.type[l]==0&&((g>>l)&1);
          miss[b]+=bad[l]==0;ex[b]+=bad[l]>0;
       }
       v.clear();
       for(auto&cut:u.gram){
          auto&b=cut.data[sub(g,cut.root)];assert(!b.empty()&&1008%b.size()==0);
          for(auto&vw:b){
             int a=vw[0].get(g,cut.k);if(!a)continue;
             int y=vw[1].get(g,cut.k);if(!y)continue;
             v.push_back({dim+K*(a-1),dim+K*(y-1),1008/I(b.size())});
          }
       }
       for(int r=0;r<int(cert.size());r++){
          auto&z=cert[r];auto&x=z.x;
          Z y=Z(P)*(z.goal*(cnt[1]+cnt[2])-P*cnt[0])*49;
          for(int j=0;j<3;j++){
            y+=49*Z(x[j])*(P*yes[j]-cnt[j]*z.t);
            y+=Z(x[3+j])*((12*P-49*z.t)*cnt[j]-U*miss[j]);
            y+=49*Z(x[6+j])*((z.p-z.t)*cnt[j]-P*ex[j]);
            y+=49*Z(x[9+j])*((z.p-P/4)*cnt[j]+P*(ex[j]-miss[j]));
          }
          for(auto&e:u.fifth){
             auto&f=*e.data[sub(g,e.mask)];if(!f.ok)continue;
             int j=f.j[e.j];y+=z.extra[j/7]+U*Z(x[892+j]);
          }
          for(auto&e:u.fourth){
             auto&s=*e.data[sub(g,e.mask)];
             for(int l=0;l<4;l++){
                auto&f=s[l];if(f.d<0)continue;
                int hit=g>>e.h[l]&1;
                y+=49*((P*hit-P/4)*Z(x[12+f.d])+(z.p-P*hit)*Z(x[124+f.d]));
                if(hit){
                   I m=0;
                   for(int b=0;b<7;b++)if(b!=e.at[l])m+=x[236+f.moves[b]]*
                    (int(templateEdge(e.at[l],e.a,e.b))-int(templateEdge(b,e.a,e.b)));
                   y+=U*Z(m);
                }
             }
          }
          Z w=0;
          for(auto&a:v){
             Z e=0;for(int j=0;j<K;j++)e+=Z(x[a.a+j])*x[a.b+j];
             w+=a.w*e;
          }
          Z val=1008*P*y+U*w;
          if(val>-(1008*Z(P)*P*U/10000)*(cnt[0]+cnt[1]+cnt[2])){
             #pragma omp critical
             {cerr<<"failed "<<i<<" "<<g<<" cert "<<r<<" score "<<num(val)<<endl;abort();}
          }
          best[r]=max(best[r],val);
       }
    }
    #pragma omp critical
    {for(int j=0;j<int(cert.size());j++)high[j]=max(high[j],best[j]);}
 }
 cout<<"direct colour patterns="<<col.size()<<" legal="<<hosts[6].size()<<" active="<<active<<" clean="<<clean<<endl;
 for(int j=0;j<int(cert.size());j++)cout<<argv[2+j]<<" max="<<num(high[j])<<endl;
}
