// Extremal-only order-eight inequalities from rooting the density at a vertex or flipping a pair.
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <stdexcept>
#include <vector>
using namespace std;
int pos(int a,int b){if(a>b)swap(a,b);return b*(b-1)/2+a;}
int edge(int g,int a,int b){return(g>>pos(a,b))&1;}
int main(int argc,char **argv){
 if(argc!=3)return 1;int f=stoi(argv[1]);vector<int> es={1,2,3,5,12,13,45};
 bool type[32768]{};array<int,6> lab{0,1,2,3,4,5};do{int mask=0;for(int e:es)mask|=1<<pos(lab[e/10],lab[e%10]);type[mask]=true;}while(next_permutation(lab.begin(),lab.end()));
 int canon[64];
 for(int h=0;h<64;h++){int best=64;for(int a=0;a<2;a++)for(int b=0;b<2;b++){array<int,4> q{a,1-a,2+b,3-b};int z=0;for(int j=1;j<4;j++)for(int i=0;i<j;i++)z|=edge(h,q[i],q[j])<<pos(i,j);best=min(best,z);}canon[h]=best;}
 ifstream in(argv[2]);string name;
 while(in>>name){int g=0;for(int t=0;t<28;t++)g|=!!((name[1+t/6]-63)&(32>>(t%6)))<<t;
  int marked[6]{},plain[6]{},flip[64]{},copies=0;
  for(int x=0;x<8;x++)for(int y=x+1;y<8;y++){array<int,6> s;int k=0;for(int i=0;i<8;i++)if(i!=x&&i!=y)s[k++]=i;
   int six=0;for(int j=1;j<6;j++)for(int i=0;i<j;i++)six|=edge(g,s[i],s[j])<<pos(i,j);
   bool isF=type[six];copies+=isF;
   for(int u:s){int h=2*(edge(g,u,x)+edge(g,u,y))+edge(g,x,y);marked[h]+=isF;plain[h]++;}
   for(int j=1;j<6;j++)for(int i=0;i<j;i++){int weight=int(isF)-int(type[six^(1<<pos(i,j))]);if(!weight)continue;
    array<int,4> q{s[i],s[j],x,y};int h=0;for(int b=1;b<4;b++)for(int a=0;a<b;a++)h|=edge(g,q[a],q[b])<<pos(a,b);
    flip[canon[h]]+=weight;}
  }
  if(accumulate(marked,marked+6,0)!=6*copies||accumulate(plain,plain+6,0)!=168)throw runtime_error("normalization");
  cout<<name;for(int a:marked)cout<<' '<<a;for(int a:plain)cout<<' '<<a;for(int i=0;i<64;i++)if(canon[i]==i)cout<<' '<<flip[i];cout<<'\n';
 }
}
