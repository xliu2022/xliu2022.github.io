// Positive root polynomial with within-cell parameters chosen at their two endpoints.
// All inequalities use integer comparisons. The sqrt call merely suggests an initial integer.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
using I=int64_t;
using Wide=__int128_t;
constexpr int R=19,nstd=19683,nother=59049;
using Curve=array<I,R>;
constexpr int row[10]={19477,1477,-8603,-8603,1477,-9973,-5173,7547,7547,-5173};
int Z[10][10];
bool linkp(int i,int j){return abs(i-j)==5||(i/5==j/5&&(abs(i-j)==1||abs(i-j)==4));}
I ceilroot(Wide s){
 assert(s>=0&&s<(Wide(1)<<122));
 I a=sqrt((double)s);
 while(Wide(a)*a<s)++a;
 while(a&&Wide(a-1)*(a-1)>=s)--a;
 return a;
}
struct Term{
 int cls,wt,plus,cubic;
 int slot[5],id[5];bool own;
};
vector<Term> all;
void init(const char*fn){
 for(int i=0;i<10;i++)for(int j=0;j<10;j++)
  Z[i][j]=row[5*((i/5)^(j/5))+(10+i-j)%5];
 ifstream in(fn);
 int tag,f;
 while(in>>tag>>f){
  Term t{};t.cls=tag;t.wt=f;
  assert(0<=tag&&tag<21&&f>0&&f<=120);
  int c[10],h[10];
  for(auto &v:c)in>>v;
  for(auto &v:h)in>>v;
  assert(in&&accumulate(c,c+10,0)==5);
  t.own=c[0]>0;
  int k=0,u=0;
  for(int i=0;i<10;i++){
   assert(0<=h[i]&&h[i]<=c[i]);
   for(int j=0;j<c[i];j++)t.slot[k++]=i;
   if(c[i])t.id[u++]=3*i+(c[i]==1?h[i]:2);
  }
  while(u<5)t.id[u++]=30;
  int maximum=0;
  for(int b=0;b<32;b++){
   int q=0;
   for(int i=0;i<5;i++)for(int j=0;j<5;j++)
    q+=Z[t.slot[i]][t.slot[j]]*(1-2*(((b>>i)^(b>>j))&1));
   assert(q>=0);maximum=max(maximum,q);
   if(b==0)t.plus=(53*q+59999)/60000;
  }
  int a=ceilroot((Wide(maximum)*1000000+1499999)/1500000);
  assert(a<=570);
  Wide val=Wide(a)*a*a*(4000000000LL+900000*a+81*a*a);
  t.cubic=(val+400000000000000LL-1)/400000000000000LL;
  all.push_back(t);
 }
 assert(in.eof()&&all.size()==1130);
}
struct Piece{
 I f=0,g[10]{},pos=0,q=0;
 I H[10][10]{};
 template<bool standard>void add(const Term&t,int s){
  f+=s;pos+=s*I(t.plus);
  for(int i:t.slot)g[i]+=s;
  if constexpr(standard){
   q+=s*I(t.cubic);
   for(int i:t.slot){
    for(int j:t.slot)H[i][j]+=s;
    H[i][i]-=s;
   }
  }
 }
 template<bool standard>void join(const Piece&u){
  f+=u.f;pos+=u.pos;
  for(int i=0;i<10;i++)g[i]+=u.g[i];
  if constexpr(standard){
   q+=u.q;
   for(int i=0;i<10;i++)for(int j=0;j<10;j++)H[i][j]+=u.H[i][j];
  }
 }
};
Wide norm2(const I *a,I *v){
 Wide d=0;
 for(int i=0;i<10;i++){
  I s=0;for(int j=0;j<10;j++)s+=Z[i][j]*a[j];
  v[i]=s;
  d+=Wide(s)*a[i];
 }
 assert(d>=0);
 return d;
}
template<bool standard>
void update(const Piece&a,Curve &out){
 I u[10];
 Wide d=norm2(a.g,u);
 I slope=ceilroot((d+599)/600);
 if constexpr(!standard){
  for(I j=0;j<R;j++)
   out[j]=max(out[j],a.f*1000000+slope*j*2500+(25*j*j*a.pos+3)/4);
 }else{
  I V[10][10]{};
  for(int i=0;i<10;i++)for(int k=0;k<10;k++)for(int l=0;l<10;l++)
   V[i][k]+=a.H[i][l]*Z[l][k];
  Wide z=0,t=0;
  for(int i=0;i<10;i++)for(int k=0;k<10;k++){
   z+=Wide(V[i][k])*V[k][i];
   t+=Wide(u[i])*a.H[i][k]*u[k];
  }
  I K=(ceilroot(z)+119999)/120000,L=(slope+9)/10;
  I along=0;
  if(L>1&&t>0){
   Wide den=120000*d;
   assert(den>0&&t<=den*K);
   along=(t+den-1)/den;
  }
  for(I j=0;j<R;j++){
   I r=5*j;
   Wide cost=200*K;
   if(L>1)cost=min(cost,200*along+(Wide(r)*K*K+L-2)/(L-1));
   Wide w=a.f*1000000LL+L*5000*r+(r*r*cost+7)/8+(Wide(r*r*r)*a.q+7999)/8000;
   assert(0<=w&&w<(Wide(1)<<60));
   out[j]=max(out[j],I(w));
  }
 }
}
template<bool standard>
Curve evaluate(int h,int index,I& total){
 int x[31];x[30]=4;
 if constexpr(standard){
  x[0]=132-11*h;x[1]=11*h;x[2]=h*(12-h);
 }
 for(int i=standard?1:0;i<10;i++){
  int b=index%3;index/=3;
  int c=standard?(linkp(0,i)?4-b:b):2*((h>>i)&1)+b;
  x[3*i]=4-c;x[3*i+1]=c;x[3*i+2]=(0<c&&c<4);
 }
 Piece a[21];
 for(const auto&t:all){
  int w=t.wt;
  for(int i:t.id)w*=x[i];
  if(w==0)continue;
  if(standard&&!t.own)w*=33;
  a[t.cls].add<standard>(t,w);
 }
 Piece B=a[0];int m=0,choices[10];
 for(int i=1;i<21;i+=2){
  if(a[i].f==0&&a[i+1].f==0)continue;
  if(a[i].f==0)B.join<standard>(a[i+1]);
  else if(a[i+1].f==0)B.join<standard>(a[i]);
  else choices[m++]=i;
 }
 total+=1<<m;
 Curve bound{};
 for(int i=0;i<(1<<m);i++){
  Piece t=B;
  for(int j=0;j<m;j++)t.join<standard>(a[choices[j]+((i>>j)&1)]);
  update<standard>(t,bound);
 }
 return bound;
}
vector<int> other(){
 vector<int> v;
 for(int g=0;g<1024;g++){
  bool normal=false;
  for(int i=0;i<10;i++){
   bool ok=true;
   for(int j=0;j<10;j++)if(i!=j&&linkp(i,j)!=(g>>j&1))ok=false;
   normal|=ok;
  }
  if(normal)continue;
  int first=g;
  for(int f:{0,1})for(int d:{-1,1})for(int j=0;j<5;j++){
   int b=0;
   for(int i=0;i<10;i++)if(g>>i&1)b|=1<<(5*(i/5^f)+(10+d*i+j)%5);
   first=min(first,b);
  }
  if(first==g)v.push_back(g);
 }
 assert(v.size()==76);
 return v;
}
template<bool standard>
void solve(){
 vector<int> reps;
 if constexpr(standard)for(int i=0;i<=12;i++)reps.push_back(i);
 else reps=other();
 const int N=standard?nstd:nother,sz=reps.size();
 vector<Curve> A(N*sz);
 I choices=0;
 #pragma omp parallel for schedule(dynamic,729) reduction(+:choices)
 for(int i=0;i<N*sz;i++)A[i]=evaluate<standard>(reps[i/N],i%N,choices);
 assert(choices==(standard?46517185:731215600));
 cerr<<"PASS all "<<choices<<(standard?" standard":" other")<<" nontrivial endpoint combinations.\n";
 vector<array<I,37>> vals(sz*R);
 #pragma omp parallel for schedule(dynamic)
 for(int q=0;q<sz*R;q++){
  auto &out=vals[q];out.fill(0);
  const int base=standard?5:4;
  vector<I> a(N);
  for(int i=0;i<N;i++)a[i]=A[(q/R)*N+i][q%R];
  int len=1;
  for(int dim=0;dim<(standard?9:10);dim++){
   vector<I> b(a.size()/3*base);
   for(int i=0;i<int(a.size())/3;i++){
    const int ix=i/len,j=i%len;
    auto v=&a[ix*3*len+j];auto z=&b[ix*base*len+j];
    I s=v[0],t=v[len],u=v[2*len];
    if constexpr(standard){
     z[0]=s;z[len]=(s+t+1)/2;z[2*len]=(s+4*t+u+5)/6;
     z[3*len]=(t+u+1)/2;z[4*len]=u;
    }else{
     z[0]=3*s;z[len]=s+2*t;z[2*len]=2*t+u;z[3*len]=3*u;
    }
   }
   len*=base;a.swap(b);
  }
  assert(a.size()==size_t(len));
  for(int i=0;i<len;i++){
   int k=0;
   if constexpr(standard)for(int j=i;j;j/=5)k+=j%5;
   out[k]=max(out[k],a[i]);
  }
 }
 for(int j=0;j<R;j++){
  cout<<(standard?"standard":"other")<<" "<<j;
  for(int k=0;k<=(standard?36:0);k++){
   I mx=0;for(int i=0;i<sz;i++)mx=max(mx,vals[i*R+j][k]);
   cout<<" "<<mx;
  }
  cout<<endl;
 }
}
int main(int argc,char**argv){
 assert(argc==2);init(argv[1]);
 solve<true>();solve<false>();
}
