// Independent observables from degree sequences and the unique leaf of C5+leaf.
#include <array>
#include <algorithm>
#include <iostream>
#include <fstream>
#include <cassert>
using namespace std;
using A=array<array<int,8>,8>;
int main(int argc,char**argv){
 ifstream input(argv[1]);string line;int n=0;
 while(input>>line){
    n++;A a{};int k=0;for(int j=1;j<8;j++)for(int i=0;i<j;i++,k++)a[i][j]=a[j][i]=bool((line[1+k/6]-63)&(32>>(k%6)));
    array<int,7> t{};
    for(int z=1;z<256;z++)if(__builtin_popcount(z)==6||__builtin_popcount(z)==7){
       int d[8]{},f[8]{},j0=-1,r=-1,c=-1,u=-1,v=-1;
       for(int i=0;i<8;i++){
         if(!(z>>i&1)){(u<0?u:v)=i;continue;}
         for(int j=0;j<8;j++)if(z>>j&1)d[i]+=a[i][j];
         f[d[i]]++;if(d[i]==1)r=i;if(d[i]==3)c=i;j0=i;
       }
       int m=1<<j0;
       for(int step=0;step<7;step++)for(int i=0;i<8;i++)if(m>>i&1)
          for(int j=0;j<8;j++)if((z>>j&1)&&a[i][j])m|=1<<j;
       if(m!=z)continue;
       if(v<0){t[1]+=f[2]==7;continue;}
       if(f[1]==2&&f[2]==4)t[0]++;
       if(f[1]!=1||f[2]!=4||f[3]!=1||!a[r][c])continue;
       t[2]++;
       int near[2],far[2];int b=0;
       for(int i=0;i<8;i++)if(d[i]==2&&a[i][c]){
         near[b]=i;far[b]=-1;
         for(int j=0;j<8;j++)if(d[j]==2&&a[i][j])far[b]=j;
         assert(far[b]>=0);b++;
       }
       assert(b==2&&a[far[0]][far[1]]);
       int labels[6]={c,near[0],far[0],far[1],near[1],r};
       auto templ=[](int i,int j){return i==5||j==5 ? i+j==5 : abs(i-j)==1||abs(i-j)==4;};
       auto get=[&](int x){
          for(int i=0;i<5;i++){
             bool ok=true;for(int j=0;j<5;j++)if(i!=j&&templ(i,j)!=a[x][labels[j]])ok=false;
             if(ok)return i;
          }
          for(int i=0;i<=4;i++){
             bool ok=true;
             for(int j=0;j<5;j++)if((i==j)!=a[x][labels[j]])ok=false;
             if(ok)return i+5;
          }
          return -1;
       };
       int l=get(u),h=get(v);t[3]+=(l<0)+(h<0);
       if(l<0||h<0)continue;
       auto linked=[](int i,int j){
         if(i>j)swap(i,j);
         if(i>=5||j<5)return j-i==1||j-i==4;
         return j-i==5;
       };
       bool e=l!=h&&a[u][v]!=linked(l,h);
       t[4]+=e;t[5]+=10*(l==h)-1;
       if(l>=5&&h>=5)t[6]+=5*(l==h)-1+5*e;
    }
    for(auto x:t)cout<<x<<' ';cout<<'\n';
 }
 return n!=12346;
}
