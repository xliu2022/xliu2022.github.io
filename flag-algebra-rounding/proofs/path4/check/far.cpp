// Independent integer verification of a covering by cells. No numerical optimizer.
// Vertices of subdivided triangles, not boxes. Sums with products use signed 128 bits.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <set>
#include <string>
#include <vector>
#include <cstdint>
#include <stdexcept>
using namespace std;
using Wide=__int128_t;
using Z=int64_t;
using V=array<Z,3>;
using Face=array<V,3>;
using Domain=array<Face,5>;
constexpr Z N=2048;
constexpr Wide Scale=Wide(16)*250*250*250*N*N*N;
constexpr Z prices[6]={0,3,7,12,22,40};
long long nonempty=0,outside=0,checks=0;
struct Item{int a,b,c;Z m;};
using W=array<int,3>;
struct Verifier{
  Z M[5][5][5]={};
  vector<Item> terms;
  string tree;size_t cur=0;
  explicit Verifier(W w, const string &input):tree(input){
    // coefficient for the three weight slots, averaged without replacement
    int pp[3]={0,1,2};
    do{
      for(int i=0;i<5;i++)for(int j=0;j<5;j++)for(int k=0;k<5;k++)
        M[i][j][k]+=(49+5*(i==w[pp[0]]))*(49+5*(j==w[pp[1]]))*(49+5*(k==w[pp[2]]));
    }while(next_permutation(pp,pp+3));
    // List directed paths directly by their traversal order. 5 denotes the root.
    for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)for(int k=j+1;k<5;k++){
      int order[4]={i,j,k,5};
      do{
         int pos[6]={};for(int u=0;u<4;u++)pos[order[u]]=u;
         bool good=true;
         for(int a:{i,j,k})for(int b:{i,j,k})
            if((pos[b]==pos[a]+1)!=(b==(a+1)%5))good=false;
         if(good){
            auto place=[&](int z){return 3*z+int(pos[z]==pos[5]+1)+2*int(pos[5]==pos[z]+1);};
            terms.push_back({place(i),place(j),place(k),16*M[i][j][k]});
         }
      }while(next_permutation(order,order+4));
    }
    assert(terms.size()==20);
  }
  int expected(int i,int j){
     return int((i+1)%5==j)+2*int((j+1)%5==i);
  }
  void part(const Domain& P,int depth){
    char c=tree.at(cur++);
    if(c=='*'){
       int j=depth%5;Domain Q=P;
       Face opposite;
       for(int z=0;z<3;z++)for(int s=0;s<3;s++){
          Z a=P[j][(z+1)%3][s]+P[j][(z+2)%3][s];assert(!(a%2));opposite[z][s]=a/2;
       }
       for(int z=0;z<3;z++){
          for(int s=0;s<3;s++)Q[j][s]=(s==z?P[j][z]:opposite[3-z-s]);
          part(Q,depth+1);
       }
       Q[j]=opposite;part(Q,depth+1);return;
    }
    V lo[5],hi[5];Z area[5];
    for(int i=0;i<5;i++){
       for(int r=0;r<3;r++){
           assert(P[i][r][0]+P[i][r][1]+P[i][r][2]==N);
           lo[i][r]=min({P[i][0][r],P[i][1][r],P[i][2][r]});
           hi[i][r]=max({P[i][0][r],P[i][1][r],P[i][2][r]});
           assert(lo[i][r]>=0);
       }
       Z delta=P[i][1][1]-P[i][0][1];
       for(int r=0;r<3;r++)for(int t=0;t<3;t++)
           assert(P[i][r][t]-P[i][0][t]==delta*((r==t)-(0==t)));
       area[i]=delta*delta;
    }
    if(c>='a'&&c<='e'){
       int a=c-'a';Z d=0;
       for(int j=0;j<5;j++)if(j!=a)d+=N-lo[j][expected(a,j)];
       assert(4*d<N);++outside;return;
    }
    assert(c>='0'&&c<='5');
    int a=tree.at(cur++)-'a';assert(0<=a&&a<5);
    Z penalty=prices[c-'0']*Z(Scale/N/20000);
    Z A[5],B[5];
    for(int i=0;i<5;i++){
       Z non_u=0,non_v=0;
       for(int j=0;j<5;j++)if(i!=j&&!expected(i,j)){
         non_u+=lo[j][1];non_v+=lo[j][2];
       }
       A[i]=max(Z(0),hi[i][0]-non_v*9/10);
       B[i]=max(Z(0),hi[i][0]-non_u*9/10);
       if(hi[i][1]>hi[i][2])A[i]+=4*hi[i][2];
       else B[i]+=4*hi[i][1];
       if(max(A[i],B[i])>N)A[i]=B[i]=N;
    }
    ++nonempty;
    for(int r=0;r<243;r++){
        int t=r;Z u[15];Z dev=0;
        for(int i=0;i<5;i++){
          for(int z=0;z<3;z++)u[3*i+z]=P[i][t%3][z];
          if(i!=a)dev+=N-u[3*i+expected(a,i)];
          t/=3;
        }
        Wide sum=Wide(penalty)*(20*dev-5*N);
        for(auto f:terms)sum+=Wide(f.m)*u[f.a]*u[f.b]*u[f.c];
        for(int i=0;i<5;i++){
           Z w[2]={A[i]*M[i][i][i],B[i]*M[i][i][i]};
           for(int s=0;s<2;s++)for(int j=0;j<5;j++)if(j!=i&&!expected(i,j))
               w[s]+=4*M[i][i][j]*u[3*j+2-s];
           sum+=Wide(4)*u[3*i]*(w[0]*u[3*i+1]+w[1]*u[3*i+2])+Wide(area[i])*max(w[0],w[1]);
        }
        assert(sum*10000<Scale*1921);++checks;
    }
  }
  void run(){
    Domain P={};for(auto&t:P)for(int i=0;i<3;i++)t[i][i]=N;
    part(P,0);assert(cur==tree.size());
  }
};
int main(){
#ifdef NDEBUG
#error Assertions are required
#endif
 string name,data;set<W>covered;
 while(cin>>name>>data){
   assert(name.size()==3);W w;
   for(int r=0;r<3;r++){w[r]=name[r]-'0';assert(w[r]>=0&&w[r]<5);}
   Verifier test(w,data);test.run();
   for(int r=0;r<5;r++)for(int s:{1,-1}){
      W t=w; for(int&j:t)j=(j*s+r+5)%5;
      sort(t.begin(),t.end());do{covered.insert(t);}while(next_permutation(t.begin(),t.end()));
   }
 }
 assert(covered.size()==125&&cin.eof());
 cout<<"PASS far. Weight triples "<<covered.size()<<", excluded cells "<<outside<<", scored cells "<<nonempty<<", integer corner tests "<<checks<<"\n";
}
