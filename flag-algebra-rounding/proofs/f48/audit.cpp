// Second verifier. This evaluates the ordered indicators directly, including
// individual anchor colours. No orbit or product files of the first verifier.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
#include <string>
using namespace std;
using Z=__int128_t;
using Vec=array<Z,1>;
using Adj=array<int,8>;
using Perm=array<int,8>;
struct Block {int n;vector<int> lab;vector<Vec> grams;};
array<vector<Block>,7> table;
int ti(int k){return k*(k-1)/2;}
void test(bool b){if(!b)throw runtime_error("bad input");}
void output(Z x){
 if(x<0){cout<<'-';x=-x;}
 if(x>9)output(x/10);
 cout<<char('0'+x%10);
}
Adj decode(string s,int n){
 Adj a{};test(s[0]==63+n);
 for(int j=1,p=0;j<n;++j)for(int i=0;i<j;++i,++p){
  if(((s[1+p/6]-63)>>(5-p%6))&1){a[j]|=1<<i;a[i]|=1<<j;}
 }
 return a;
}
void read_data(istream& in){
 for(int t:{0,2,4,6})table[t].resize(1<<ti(t));
 int count;in>>count;test(count==170);
 while(count--){
  int t,h,n;in>>t>>h>>n;
  test(t>=0&&t<=6&&t%2==0&&h>=0&&h<int(table[t].size())&&n>=1&&n<=272);
  auto& b=table[t][h];test(!b.n);b.n=n;
  b.lab.resize(1<<(ti((8+t)/2)-ti(t)));
  for(int& v:b.lab){in>>v;test(v<n&&v>=0);}
  b.grams.resize(n*n);
  for(int k=0;k<1;k++){
   int r;in>>r;test(r>=0&&r<=272);
   if(!r)continue;
   vector<int64_t> f(r*n);
   for(auto& x:f){in>>x;test(x>-(1LL<<45)&&x<(1LL<<45));}
   for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
    Z sum=0;for(int l=0;l<r;l++)sum+=Z(f[r*i+l])*f[r*j+l];
    b.grams[i*n+j][k]=b.grams[j*n+i][k]=sum;
   }
  }
 }
 test(bool(in));
}
struct Result {
 int least=1<<28,aut=0,target=0;
 int roots=0,corr=0,across=0;
 Z flag=0;
};
int main(int argc,char**argv){
 test(argc==3);ifstream input(argv[1]);read_data(input);
 vector<Perm> pp;
 Perm p{0,1,2,3,4,5,6,7};
 do{pp.push_back(p);}while(next_permutation(p.begin(),p.end()));
 ifstream cat(argv[2]);vector<Adj> all;string g;
 while(cat>>g)all.push_back(decode(g,8));
 vector<Result> out(all.size());
 #pragma omp parallel for schedule(dynamic,5)
 for(int row=0;row<int(all.size());++row){
  auto& a=all[row];auto& res=out[row];int init=-1;
  for(const auto& p:pp){
    int y[8]={},bits=0;
    for(int j=1;j<8;j++){
     for(int i=0;i<j;i++)y[j]|=((a[p[j]]>>p[i])&1)<<i;
     bits|=y[j]<<ti(j);
    }
    res.least=min(res.least,bits);
    if(init<0)init=bits;
    res.aut+=bits==init;
    res.target+=((bits&32767)==16415);
    if((bits&32767)==25095){
      auto type=[](int v){int a=__builtin_popcount(v&7),b=__builtin_popcount(v&56);return (a>b)-(a<b);};
      int c=type(y[6])*type(y[7]);
      ++res.roots; res.corr+=c;
      if(y[7]&64)res.across+=1-c;
    }
    for(int t:{0,2,4,6}){
     const auto& b=table[t][bits&((1<<ti(t))-1)];
     if(!b.n)continue;
     int r=(8-t)/2;
     int id=0;
     for(int l=0;l<2;l++){
      int code=0,pos=0;
      for(int j=0;j<r;j++){
       int line=y[t+l*r+j];
       code|=(line&((1<<t)-1))<<pos;pos+=t;
       code|=(line>>(t+l*r))<<pos;pos+=j;
      }
      id=b.n*id+b.lab[code];
     }
     res.flag+=b.grams[id][0];
    }
  }
 }
 for(auto& r:out){
  cout<<r.least<<" "<<r.aut<<" "<<r.target<<" "<<r.roots<<" "<<r.corr<<" "<<r.across<<" ";output(r.flag);cout<<char(10);
 }
}
