// Signed pair/star interpolation. All lower bounds in units 1/1000000.
// alpha = centesimal cutoff of a negative triple, t is cap on d/w (percent).
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
using L=__int128_t;
using I=int64_t;
constexpr int N=13,R=72;
constexpr int z0[10]={19477,1477,-8603,-8603,1477,-9973,-5173,7547,7547,-5173};
struct Raw{int c,u2,u3,u4;int g[10];};
static_assert(sizeof(Raw)==14*4);
Raw sing[9][N][N],tri[9][9][2][N][N][N],diag[9][N][8];
inline I norm(const I g[10],int factor){
 L sum=0;
 for(int i=0;i<10;i++){
  I w=0;
  for(int j=0;j<10;j++)
   w+=g[j]*z0[5*(i/5^j/5)+(10+j-i)%5];
  sum+=L(w)*g[i];
 }
 assert(sum>=0);
 L v=(sum+59999)/60000;
 I r=I(sqrt(double(v)));
 while(L(r)*r<v)r++;
 return r+6*factor;
}
struct Poly{
 I a,b,c,d,e;
 Poly(const Raw&A,const Raw&B,const Raw&C,int t){
  I g[10];
  for(int l=0;l<10;l++)g[l]=I(50)*(A.g[l]+B.g[l])-I(t)*C.g[l];
  a=I(50)*(A.c+B.c)-I(t)*C.c;
  b=norm(g,100+abs(t));
  c=I(50)*(A.u2+B.u2)+abs(t)*I(C.u2);
  d=I(50)*(A.u3+B.u3)+abs(t)*I(C.u3);
  e=I(50)*(A.u4+B.u4)+abs(t)*I(C.u4);
  assert(c>=0&&d>=0&&e>=0);
 }
 Poly(const Raw&A):Poly(A,A,Raw{},0){}
 // if +1 the linear and higher terms are upper, else lower.
 template<int s=-1> I eval(int r)const{
  I q=(((e*r+d*40)*r+c*1600)*r+64000*b)*r;
  return a+s*((q+2559999)/2560000);
 }
};
struct Matrix{
 I a[9][9];
 bool positive(I below)const;
};
struct Bary{
 L b[9][9];
 bool pos(int &nodes,int depth)const{
  if(++nodes>2500||depth>=38)return false;
  for(int i=0;i<9;i++)if(b[i][i]<0)return false;
  int x=-1,y=-1;
  L mn=0;
  for(int i=0;i<9;i++)for(int j=0;j<i;j++)if(b[i][j]<mn)mn=b[i][j],x=i,y=j;
  if(x==-1)return true;
  L dd=b[x][x]+b[y][y]+2*mn;
  if(dd<0)return false;
  // Cover the positive orthant by replacing, respectively, each of the
  // two generators of a negative entry by their sum.
  for(int h:{x,y}){
   Bary cur=*this;
   for(int j=0;j<9;j++)if(j!=h)cur.b[h][j]=cur.b[j][h]=b[x][j]+b[y][j];
   cur.b[h][h]=dd;
   if(!cur.pos(nodes,depth+1))return false;
  }
  return true;
 }
};
bool Matrix::positive(I below)const{
 Bary v;
 for(int i=0;i<9;i++)for(int j=0;j<9;j++)v.b[i][j]=a[i][j]-below;
 int nodes=0;return v.pos(nodes,0);
}
I bound(const Matrix A[N],I init=(I)100000000){
 I mx=init;
 for(int h=0;h<N;h++){
  const auto &M=A[h];
  I lo=mx;
  for(int i=0;i<9;i++)for(int j=0;j<=i;j++)lo=min(lo,M.a[i][j]);
  if(lo==mx || M.positive(mx))continue;
  I up=mx;
  for(int i=0;i<9;i++)up=min(up,M.a[i][i]);
  while(up-lo>200){
   I a=lo+(up-lo)/2;
   if(M.positive(a))lo=a;else up=a;
  }
  mx=lo;
 }
 for(int h=0;h<N;h++)assert(A[h].positive(mx));
 return mx;
}
I singlemin[R+1];
array<I,R+1> solve(int t){
 static constexpr I INF=1000000000LL;
 Matrix a[R+1][N];
 for(int r=0;r<=R;r++)for(int h=0;h<N;h++)for(int i=0;i<9;i++)for(int j=0;j<9;j++)a[r][h].a[i][j]=INF;
 for(int h=0;h<N;h++)for(int j=0;j<9;j++){
  // Compact record of diagonal bounds. Repeated marked labels allow arbitrary joint tail signatures.
  I lo[R+1],hi[R+1];
  fill(lo,lo+R+1,INF);fill(hi,hi+R+1,-INF);
  for(auto &item:sing[j][h]){
   Poly p(item);
   for(int r=0;r<=R;r++)lo[r]=min(lo[r],p.eval(r));
  }
  for(auto &item:diag[j][h]){
   Poly p(item);
   for(int r=0;r<=R;r++)hi[r]=max(hi[r],p.eval<1>(r));
  }
  for(int r=0;r<=R;r++)a[r][h].a[j][j]=lo[r]-(t*hi[r]+99)/100;
  for(int k=0;k<j;k++){
   for(int b=0;b<N;b++)for(int c=0;c<N;c++)for(int u=0;u<2;u++){
    Poly p(sing[j][h][b],sing[k][h][c],tri[j][k][u][h][b][c],t);
    for(int r=0;r<=R;r++)a[r][h].a[j][k]=min(a[r][h].a[j][k],p.eval(r));
   }
   for(int r=0;r<=R;r++)a[r][h].a[k][j]=a[r][h].a[j][k];
  }
 }
 array<I,R+1>out{};
 for(int r=0;r<=R;r++)out[r]=bound(a[r],r?out[r-1]:100000000LL);
 return out;
}
template<class T>void readin(string name,T&data){
 ifstream in(name,ios::binary);assert(in.read((char*)&data,sizeof(data)));
 assert(in.peek()==EOF);
}
int main(int argc,char**argv){
 assert(argc>=3);
 string root=argv[1];string value=argv[2];
 readin(root+"/single.bin",sing);
 readin(root+"/triple_"+value+".bin",tri);
 readin(root+"/diag_"+value+".bin",diag);
 int a=argc>3?stoi(argv[3]):31,b=argc>4?stoi(argv[4]):46;
 assert(0<a&&a<=b&&b<=70);
 for(int r=0;r<=R;r++){
  I ub=100000000;
  for(auto&j:sing)for(auto&h:j)for(auto&k:h)ub=min(ub,Poly(k).eval(r));
  singlemin[r]=ub;
 }
 cout<<0;for(auto x:singlemin)cout<<" "<<x;cout<<endl;
 #pragma omp parallel for schedule(dynamic) ordered
 for(int t=a;t<=b;t++){
  auto out=solve(t);
  #pragma omp ordered
  {
   cout<<t; for(auto x:out)cout<<" "<<x; cout<<endl;
  }
 }
}
