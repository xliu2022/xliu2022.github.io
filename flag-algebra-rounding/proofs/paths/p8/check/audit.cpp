
/*
 * Reconstruct the two kinds of projection from the sets of compatible letters.
 * For each actual test state check coverage by a row of the submitted tables.
 * This verifier does not perform Pareto reduction. The second endpoint in the
 * three-mark calculation uses the opposite order of the four simplex letters.
 */
#include<bits/stdc++.h>
#include<omp.h>
using namespace std;
using U=uint64_t;
using I=int64_t;
using Vec=array<int,16>;
using Prob=array<int,10>;
using Pol=array<int,7>;
using Index=array<int,4>;
struct R {U b,c; unsigned group; int count;};
struct Proof {vector<Pol> a[16];};
using Table=map<Prob,Proof>;
Vec wgt[7][37];
int fac(int v){int x=1;while(v>1)x*=v--;return x;}
int powi(int v,int n){int y=1;while(n--)y*=v;return y;}
vector<int> decode(U q){
 vector<int> v;while(q){v.push_back((q%512)-1);q/=512;}return v;
}
int role(int word){
 int i=0;
 for(int j=0;j<9;j++){
  bool yes=true;
  for(int k=0;k<9;k++){
   if(j==k)continue;
   bool edge=(abs(j-k)==1||abs(j-k)==8);
   if(edge!=bool(word>>k&1))yes=false;
  }
  if(yes){assert(!i);i=j+1;}
 }
 return i;
}
vector<Index> draw;
struct W {
 int ok[9]={};
 int p[84][2];
 I mul,den;
 Vec scale;
 int nr;
 Index assign={};
 int mark[4];
 W(R r,int t){
  int m=t==1?2:4;
  auto g=r.group;
  g>>=t==2?10:(t?3:6);
  if(t)g/=10;
  for(int j=m-1;j>=0;j--){mark[j]=g%10;g/=10;}
  for(int x:decode(r.b)){
   int h=0;while(!(x&(1<<h)))++h;
   assert(h<m);
   assign[h]++;
  }
  nr=accumulate(assign.begin(),assign.end(),0);
  mul=1;den=r.count;assert(den);
  for(int u:assign)den*=fac(u);
  map<int,map<int,int>> letters;
  for(int x:decode(r.c))letters[x/32][x%32]++;
  int sq=0,n=0;
  for(int i=0;i<9;i++){
   int total=0;
   for(auto [k,v]:letters[i])total+=v;
   sq+=total*total;n+=total;
   if(t==1&&(i==0||i==mark[1])){
    int l=i==0?0:1;
    den*=fac(6)/fac(6-total);
    for(int a=0;a<84;a++){
     int x=1;
     for(auto [k,v]:letters[i]){
      assert(!(k&~(4|(1<<l))));
      int u=(k>>l&1)*2+int(k>=4);
      int y=draw[a][u];
      if(y<v)x=0;
      else x*=fac(y)/(fac(y-v)*fac(v));
     }
     p[a][l]=x;
    }
   }else if(total){
    den*=powi(total,total);
    for(auto [k,v]:letters[i]){
     mul*=powi(v,v);den*=fac(v);
     if(t==1){assert(k==0||k==4);ok[i]|=1<<(k/4);}
     else ok[i]|=int(1u<<k);
    }
   }
  }
  assert(n+nr==9-m-(t>0));
  scale=wgt[n][sq];assert(scale[0]==10000);
 }
};
struct Group{
 using Bins=vector<vector<W>>;
 map<Index,map<U,vector<W>>> raw;
 vector<pair<int,Bins>> pieces;
 void filter(int word,int t){
  pieces.clear();
  for(auto&[ind,byword]:raw){
   Bins v;
   for(auto&[key,V]:byword){
    vector<W> a;
    for(const W&r:V){
     bool valid=true;
     if(t==1)for(int j=0;j<9;j++)if(r.ok[j]&&!(r.ok[j]&(1<<(word>>j&1))))valid=false;
     if(valid)a.push_back(r);
    }
    if(a.size())v.push_back(move(a));
   }
   if(v.size())pieces.emplace_back(accumulate(ind.begin(),ind.end(),0),move(v));
  }
 }
};
using Mat=array<Vec,7>;
inline void inc(Vec&x,const Vec&y){for(int i=0;i<16;i++)x[i]+=y[i];}
inline void upd(Vec&x,const Vec&y){for(int i=0;i<16;i++)x[i]=max(x[i],y[i]);}
void checkone(const Group& G,int d,int w,const Table& V){
 for(int a=0;a<84;a++)for(int b=0;b<84;b++){
  Prob p={};
  int x=draw[a][1]+draw[a][3],y=draw[b][1]+draw[b][3];
  for(int i=0;i<2;i++)for(int j=0;j<2;j++){
   p[role(w+(j<<d)+i)]+=(i?x:6-x)*(j?y:6-y);
  }
  Mat coefficients={};
  for(auto&[deg,bins]:G.pieces){
   Vec high={};
   for(auto&bin:bins){
    Vec total={};
    for(auto&q:bin){
     I factor=q.mul*q.p[a][0]*q.p[b][1];
     if(!factor)continue;
     for(int k=0;k<16;k++)total[k]+=(factor*q.scale[k]+q.den-1)/q.den;
    }
    upd(high,total);
   }
   inc(coefficients[deg],high);
  }
  const auto&proof=V.at(p);
  for(int i=0;i<16;i++){
   bool hit=false;
   for(auto&poly:proof.a[i]){
    int j=0;for(;j<7;j++)if(poly[j]<coefficients[j][i])break;
    if(j==7){hit=true;break;}
   }
   assert(hit);
  }
 }
}
using Raw=map<int,vector<R>>;
void check1(const Raw& groups){
 map<int,Table> cert;
 ifstream in("ob");int id,g;
 while(in>>id>>g){
  Prob p;Pol u;
  for(auto&x:p)assert(in>>x);
  for(auto&x:u)assert(in>>x);
  cert[id][p].a[g].push_back(u);
 }
 for(int i=0;i<2401;i++){
  Index x={};int v=i;for(int&r:x){r=v%7;v/=7;}
  if(accumulate(x.begin(),x.end(),0)==6)draw.push_back(x);
 }
 assert(draw.size()==84);
 vector<pair<int,int>>cases;
 for(auto&[h,rs]:groups)for(int w=0;w<512;w+=2)if(!(w&(1<<((h/8)/10))))cases.emplace_back(h,w);
 #pragma omp parallel for schedule(dynamic)
 for(int k=0;k<cases.size();k++){
  auto [h,w]=cases[k];
  Group G;
  for(R r:groups.at(h)){W q(r,1);G.raw[q.assign][r.b].push_back(q);}
  G.filter(w,1);
  checkone(G,h/80,w,cert.at(h));
 }
 assert(cases.size()==1664);
 cout<<"PASS all "<<cases.size()*84*84<<" joint Bernstein states of one marked error"<<endl;
}
struct Entry{
 int req[5],ok[5],n=0;
 Vec val;
 Entry(const W&x){
  for(int i=0;i<9;i++)if(x.ok[i]){
   int mask=0;
   for(int j=0;j<4;j++)if(x.mark[j]==i)mask|=1<<j;
   assert(n<5);req[n]=mask+(16<<i);ok[n++]=x.ok[i];
  }
  for(int i=0;i<16;i++)val[i]=(x.mul*x.scale[i]+x.den-1)/x.den;
 }
 bool valid(int z)const{
  for(int i=0;i<n;i++){
   int q=req[i]&z;
   int k=(q%16)+(q>=16?16:0);
   if(!(unsigned(ok[i])&(1u<<k)))return false;
  }
  return true;
 }
};
void check2(const Raw& groups,int mode){
 map<int,array<Mat,10>> tables;
 ifstream in(mode?"tb2":"tb0");int g,h,j;
 while(in>>g>>h>>j)for(int&x:tables[g][h][j])assert(in>>x);
 vector<int> order;
 for(auto&[k,V]:groups)order.push_back(k);
 #pragma omp parallel for schedule(dynamic)
 for(int no=0;no<order.size();no++){
  int id=order[no];
  map<Index,map<U,vector<Entry>>> data;
  for(auto r:groups.at(id)){
   W q(r,mode);
   data[q.assign][r.b].emplace_back(q);
  }
  array<Mat,10> maxs={};
  for(int z=0;z<(mode?8192:16);z++){
   Mat bounds={};
   for(auto&[idx,byword]:data){
    Vec base={};
    for(auto&[b,bin]:byword){
     Vec sum={};bool any=false;
     for(auto&e:bin)if(e.valid(z)){inc(sum,e.val);any=true;}
     if(any)upd(base,sum);
    }
    inc(bounds[accumulate(idx.begin(),idx.end(),0)],base);
   }
   auto& M=maxs[role(z/16)];
   for(int j=0;j<6;j++)upd(M[j],bounds[j]);
  }
  assert(maxs==tables.at(id));
 }
 cout<<"PASS exact projection of "<<order.size()<<" groups, states "<<order.size()*(mode?8192:16)<<endl;
}
int main(){
 int k,s;while(cin>>k>>s)for(int&x:wgt[k][s])assert(cin>>x);
 for(int t:{1,0,2}){
  Raw A;
  ifstream in("mat9"+to_string(t),ios::binary);R r;
  while(in.read((char*)&r,sizeof r))A[r.group].push_back(r);
  assert(A.size()==(t==0?892:t==1?13:4797));
  if(t==1)check1(A);else check2(A,t);
 }
}

