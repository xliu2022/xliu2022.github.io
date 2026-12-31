// Recreates the whole catalogue, all signed objectives, flags and Gram matrices.
// No data tables, optimizer, floating point arithmetic, or other project code.
#include <algorithm>
#include <array>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef OR4_USE_GMP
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
int near5(int i,int j){int k=(j-i+5)%5;return k==1?1:(k==4?2:0);}
int label(const A& a,const Vec& p,int x){
 for(int i=0;i<5;i++){
 bool b=true;for(int j=0;j<4;j++)if(j!=i&&a[p[x]][p[j]]!=near5(i,j))b=false;
 if(b)return i;
 }
 int r=a[p[x]][p[0]];for(int j=1;j<4;j++)if(a[p[x]][p[j]]!=r)return 8;
 return 5+r;
}
void demand(bool t){if(!t)throw runtime_error("invalid input or inequality");}
int main(int argc,char**argv){
 bool extraMode=argc>1;
 ios::sync_with_stdio(false);cin.tie(nullptr);
 pow3[0]=1;for(int i=0;i<15;i++)pow3[i+1]=3*pow3[i];
 I k,m,u,v,d;cin>>k>>m>>u>>v>>d;
 array<I,7> w;for(auto&x:w)cin>>x;
 demand(k>0&&v>0&&d>0&&w[0]>=0);
 vector<vector<vector<I>>> G(45);
 for(int t=0;t<45;t++){
    int n,r;cin>>n>>r;
    demand(n==(t==0?7:t<3?126:81)&&r>=0&&r<=n);
    vector<vector<I>> B(n,vector<I>(r)); for(auto&row:B)for(auto&x:row)cin>>x;
    G[t].assign(n,vector<I>(n));
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)for(int h=0;h<r;h++)G[t][i][j]+=B[i][h]*B[j][h];
 }
 I gf=d,F0=0,LL=0,UU=0;I lo[27],up[27],flip[729][3];
 if(extraMode){
    cin>>gf>>F0;demand(gf>0&&F0>=0);
    demand(d%31==0&&d%10000000000000L==0);LL=d*6/31;UU=d*1935518452169L/10000000000000L;
    for(I& x:lo){cin>>x;demand(x>=0);}
    for(I& x:up){cin>>x;demand(x>=0);}
    for(auto& row:flip)for(I& x:row){cin>>x;demand(x>=0);}
 }
 demand(!cin.fail());string extra;demand(!(cin>>extra));
 Types tri(3),four(4),paired(4,true);
 array<int,243> partial; // fixed zero pair, quotient by the two unlabelled vertices
 for(int x=0;x<243;x++)partial[x]=paired.key[3*x]/3;
 demand(*max_element(partial.begin(),partial.end())==125);
 int goal=four.key[1+9+243];vector<bool> done(pow3[15],false);
 int total=0,classes=0,cnt=0;I hi=0; bool init=false;
 for(int h=0;h<pow3[15];h++)if(!done[h]){
    classes++;I sc=0,X=0,Y=0;int legal=0,eq=0,errors[6]={};
    for(int H:{h,rev(h)}){
        A a=decode(H);Vec p{0,1,2,3,4,5};
        do{
          if(H==h){int x=word(a,p);if(!done[x]){done[x]=true;total++;}}
          int x=p[0],y=p[1],z=p[2],b=p[3],l=p[4],r=p[5];
          int t=word(a,{x,y,z,b});
          sc+=G[0][tri.key[word(a,{x,y,z})]][tri.key[word(a,{b,l,r})]];
          if(a[x][y]!=2)sc+=G[1+a[x][y]][partial[t/3]][partial[word(a,{x,y,l,r})/3]];
          if(four.leader[t])sc+=G[3+four.key[t]][word(a,{x,y,z,b,l})/729][word(a,{x,y,z,b,r})/729];
          if(four.key[t]==goal){
             legal++;eq+=int(a[x][l]!=0)-int(a[l][r]!=0);
          }
          if(extraMode){
             int u0=word(a,{x,l,r}),j=word(a,{x,y,l,r});
             X+=UU*up[u0]-LL*lo[u0];
             if(four.key[t]==goal)Y+=lo[u0]-up[u0];
             for(int h=0;h<3;h++){
                int delta=(four.key[t]==goal)-(four.key[t-t%3+h]==goal);
                if(delta>0)Y+=flip[j][h];
                else if(delta<0)Y-=flip[j][h];
             }
          }
          if(t==253){
             int j=label(a,p,4),s=label(a,p,5);
             errors[0]+=j==8;
             errors[1]+=j>=5&&j<8;
             errors[2]+=j<5&&s<5&&j!=s&&a[l][r]!=near5(j,s);
             errors[3]+=(j<5&&s<5)*(5*(j==s)-1);
             errors[4]+=j>=5&&j<8&&s<5&&a[l][r]!=j-5;
             errors[5]+=j>=5&&j<8&&s>=5&&s<8;
          }
        }while(next_permutation(p.begin(),p.end()));
    }
    sc=sc*gf+legal*k*k*w[0]-eq*m*d+X+Y*d+F0*(legal*d-1440*LL);
    for(int j=0;j<6;j++)sc+=24*k*k*w[j+1]*errors[j];
    if(!init||sc>hi){hi=sc;cnt=0;init=true;}
    cnt+=sc==hi;
 }
 I den=1440*k*k*d;
 demand(total==pow3[15]&&classes==21480);
 cout<<"ordered hosts "<<total<<" unlabelled "<<classes<<" maximizers "<<cnt<<"\n";
 cout<<"actual numerator "<<hi<<" denominator "<<den<<"\n";
 demand(hi*v==den*u);
 cout<<"PASS bound "<<u<<"/"<<v<<"\nobjective scaled by "<<d<<" coefficients";for(auto x:w)cout<<" "<<x;
 cout<<endl;
}
