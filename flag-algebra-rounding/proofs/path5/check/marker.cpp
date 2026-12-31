// Recreates the whole catalogue, all signed objectives, flags and Gram matrices.
// No data tables, optimizer, floating point arithmetic, or other project code.
#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef OR5_USE_GMP
#include <gmpxx.h>
using I=mpz_class;
#else
#include <boost/multiprecision/cpp_int.hpp>
using I=boost::multiprecision::cpp_int;
#endif
using namespace std;
using Vec=vector<int>;
using A=array<array<int,6>,6>;
int pow3[16];
int word(const A& a,const Vec& p){
 int s=0;for(int j=(int)p.size()-1;j>0;j--)for(int i=j-1;i>=0;i--)s=s*3+a[p[i]][p[j]];return s;
}
A decode(int x){
 A a={};for(int j=1;j<6;j++)for(int i=0;i<j;i++){
 int r=x%3;x/=3;a[i][j]=r;a[j][i]=(3-r)%3;
 }return a;
}
int rev(int x){return x?((3-x%3)%3+3*rev(x/3)):0;}
struct Types{
 Vec key; vector<bool> leader;
 Types(int n,bool paired=false){
  key.assign(pow3[n*(n-1)/2],-1);leader.assign(key.size(),false);
  int t=0;Vec p(n);iota(p.begin(),p.end(),0);
  for(int x=0;x<(int)key.size();x++)if(key[x]<0){
     leader[x]=true;A a=decode(x);
     do{key[word(a,p)]=t;}while(next_permutation(p.begin()+(paired?2:0),p.end()));
     t++;
  }
 }
};
void demand(bool x){if(!x)throw runtime_error("certificate mismatch");}
bool path(const A& a,const Vec& p,int n,int xy){
 int f[6]={},b[6]={},nxt[6];fill(nxt,nxt+6,-1);
 for(int j=1;j<n;j++)for(int i=0;i<j;i++){
    int s=j==1?xy:a[p[i]][p[j]];
    if(!s)continue;
    int x=s==1?i:j,y=i+j-x;
    if(++f[x]>1||++b[y]>1)return false;
    nxt[x]=y;
 }
 int x=find(b,b+n,0)-b;
 if(x==n)return false;
 int t=0;
 while(x!=-1&&t<n){t++;x=nxt[x];}
 return t==n&&x==-1;
}
int main(){
 static_assert(sizeof(long)>=8,"Build with a 64-bit long.");
 ios::sync_with_stdio(false);cin.tie(nullptr);
 pow3[0]=1;for(int i=0;i<15;i++)pow3[i+1]=3*pow3[i];
 int k=5;I K,u,v,D;cin>>K>>u>>v>>D;
 demand(K>0&&u>0&&v>0&&D>0);
 array<long long,11> G0;
 for(auto&x:G0){cin>>x;demand(abs(x)<=100000000000LL);}
 demand(G0[0]<0&&G0[1]>0&&G0[2]>0&&G0[3]>0&&G0[4]>=0&&G0[5]>0);
 for(int i=6;i<11;i++)demand(!G0[i]);
 auto link=[](int x,int y){return (x+1)%6==y?1:(y+1)%6==x?2:0;};
  vector<vector<vector<I>>> G(45);
 for(int t=0;t<45;t++){
    int n,r;cin>>n>>r;
    demand(n==(t==0?7:t<3?126:81)&&r>=0&&r<=n);
    vector<vector<I>> B(n,vector<I>(r)); for(auto&row:B)for(auto&x:row)cin>>x;
    G[t].assign(n,vector<I>(n));
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)for(int h=0;h<r;h++)G[t][i][j]+=B[i][h]*B[j][h];
 }
 demand(!cin.fail());string extra;demand(!(cin>>extra));
 Types tri(3),four(4),paired(4,true);
 array<int,243> partial;
 for(int x=0;x<243;x++)partial[x]=paired.key[3*x]/3;
 demand(*max_element(partial.begin(),partial.end())==125);
 vector<bool> done(pow3[15],false);
 int total=0,classes=0,cnt=0;I hi=0;bool init=false;
 for(int h=0;h<pow3[15];h++)if(!done[h]){
    classes++;I sc=0;int nf=0;long long cost=0;
    for(int H:{h,rev(h)}){
        A a=decode(H);Vec p{0,1,2,3,4,5};
        do{
          if(H==h){int x=word(a,p);if(!done[x]){done[x]=true;total++;}}
          int x=p[0],y=p[1],z=p[2],b=p[3],l=p[4],r0=p[5];
          int t=word(a,{x,y,z,b});
          sc+=G[0][tri.key[word(a,{x,y,z})]][tri.key[word(a,{b,l,r0})]];
          if(a[x][y]!=2)sc+=G[1+a[x][y]][partial[t/3]][partial[word(a,{x,y,l,r0})/3]];
          if(four.leader[t])sc+=G[3+four.key[t]][word(a,{x,y,z,b,l})/729][word(a,{x,y,z,b,r0})/729];
          nf+=path(a,p,k,a[x][y]);
          if(a[x][y]!=1||a[y][z]!=1||a[z][b]!=1||a[x][z]||a[x][b]||a[y][b])continue;
          auto kind=[&](int r) {
             int lab=-2;
             for(int i=0;i<6;i++){
                 bool ok=true;
                 for(int u=0;u<4;u++) if(u!=i&&link(i,u)!=a[r][p[u]])ok=false;
                 if(ok){demand(lab==-2);lab=i;}
             }
             if(a[r][x]==a[r][y]&&a[r][x]==a[r][z]&&a[r][x]==a[r][b]){
                 demand(lab==-2);lab=-1;
             }
             return lab;
          };
          int X=kind(l),Y=kind(r0);
          cost+=G0[0];
          if(X==-2)cost+=G0[1];
          if(X==-1)cost+=G0[2];
          if(X>=0&&Y>=0){
             if(X!=Y&&link(X,Y)!=a[l][r0])cost+=G0[3];
             cost+=G0[4]*(6*(X==Y)-1);
          }
          if(X==-1&&Y>=0&&a[l][r0]!=a[l][x])cost+=G0[5];
        }while(next_permutation(p.begin(),p.end()));
    }
    sc=(sc+nf*K*K)*D+24*static_cast<long>(cost)*K*K;
    if(!init||sc>hi){hi=sc;cnt=0;init=true;}
    cnt+=sc==hi;
 }
 demand(total==pow3[15]&&classes==21480);
 cout<<"P5 ordered "<<total<<" hosts "<<classes<<" maximizers "<<cnt<<"\n";
 demand(hi*v==1440*D*K*K*u);
 demand(D==12500 && K==(I(1)<<44));
 demand((G0==array<long long,11>{-1,600,8,4000,400,5400,0,0,0,0,0}));
 demand(259*u<24*v);
 cout<<"PASS direct "<<u<<"/"<<v<<" < 24/259\n";
}
