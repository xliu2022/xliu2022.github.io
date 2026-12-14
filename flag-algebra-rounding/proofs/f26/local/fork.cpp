// Sensitivity on a three-vertex erroneous wedge, allowing its third edge also to err.
#include <algorithm>
#include <array>
#include <fstream>
#include <map>
#include <vector>
using namespace std;
constexpr array<int,10> labels{3,5,9,17,6,10,18,12,20,24};
int rule(int a,int b){return a==b?-1:!(labels[a]&labels[b]);}
int w(int i,int j){if(i>j)swap(i,j);return 1<<(j*(j-1)/2+i);}
int F[32768];
int main(int argc,char**arg){
 if(argc!=2)return 1;array<int,6> p{0,1,2,3,4,5};
 do{F[w(p[0],p[1])|w(p[0],p[2])|w(p[0],p[5])|w(p[1],p[3])|w(p[4],p[5])]=1;}while(next_permutation(p.begin(),p.end()));
 map<vector<int>,array<int,11>> rows;ofstream out(arg[1]);
 for(int a=1;a<10;a++)for(int b=a;b<10;b++)for(int code=0;code<100;code++){
  int c[5]={0,a,b,code%10,code/10},base=0,free=0,inside[10]={},patt[10]={};
  for(int j=0;j<5;j++){
   for(int i=0;i<j;i++){int t=rule(c[i],c[j]);if(t<0)free|=w(i,j);if(t>0)base|=w(i,j);}
   for(int h=0;h<10;h++){int t=rule(h,c[j]);if(t<0)inside[h]|=1<<j;if(t>0)patt[h]|=1<<j;}
  }
  for(int head=0;head<8;head++){
   array<int,11> cap{};for(int bits=free;;bits=(bits-1)&free){
    int g=base|bits;
    for(int flip : {w(0,1)|w(0,2), w(0,1)|w(0,2)|(a==b?0:w(1,2))}){
     int delta[32];for(int h=0;h<32;h++)delta[h]=F[(g^flip)|(h<<10)]-F[g|(h<<10)];
     for(int h=head;h<32;h+=8){cap[0]=max(cap[0],delta[h]);for(int z=0;z<10;z++)cap[z+1]=max(cap[z+1],delta[h]-delta[patt[z]|(inside[z]&h)]);}
    }
    if(!bits)break;
   }
   vector<int> key{a,b,head};for(int i=0;i<10;i++)key.push_back((c[3]==i)+(c[4]==i));auto&v=rows[key];for(int z=0;z<11;z++)v[z]+=cap[z];
  }
 }
 for(auto&[key,v]:rows){for(int z:key)out<<z<<' ';for(int z=0;z<11;z++)out<<v[z]<<(z==10?'\n':' ');}
}
