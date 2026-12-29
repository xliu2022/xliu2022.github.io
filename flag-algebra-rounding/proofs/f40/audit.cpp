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
#include <gmpxx.h>
using namespace std;
using Z=mpz_class;
using Vec=array<Z,1>;
using Adj=array<int,8>;
using Perm=array<int,8>;
struct Block {int n;vector<int> lab;vector<Vec> grams;};
array<vector<Block>,7> table;
int ti(int k){return k*(k-1)/2;}
void test(bool b){if(!b)throw runtime_error("bad input");}
void output(const Z& x){cout<<x.get_str();}
Adj decode(string s,int n){
 Adj a{};test(s[0]==63+n);
 for(int j=1,p=0;j<n;++j)for(int i=0;i<j;++i,++p){
  if(((s[1+p/6]-63)>>(5-p%6))&1){a[j]|=1<<i;a[i]|=1<<j;}
 }
 return a;
}
void read_data(istream& in){
 for(int t:{0,2,4,6})table[t].resize(1<<ti(t));
 int count;in>>count;test(count==169);
 while(count--){
  int t,h,n;in>>t>>h>>n;
  test(t>=0&&t<=6&&t%2==0&&h>=0&&h<int(table[t].size())&&n>=1&&n<=272);
  auto& b=table[t][h];test(!b.n);b.n=n;
  int codes; in>>codes;test(codes==(1<<(ti((8+t)/2)-ti(t))));b.lab.resize(codes);
  for(int& v:b.lab){in>>v;test(v<n&&v>=0);}
  b.grams.resize(n*n);
  for(int k=0;k<1;k++){
   int r=n;test(r>=0&&r<=272);
   if(!r)continue;
   vector<Z> f(r*n);
   for(auto& x:f){
    string token; in>>token;
    test(bool(in)&&x.set_str(token,10)==0&&x>-(Z(1)<<108)&&x<(Z(1)<<108));
   }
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

 Z flag=0;
};
int main(int argc,char**argv){
 test(argc==4);ifstream input(argv[1]);read_data(input);
 string pairs=argv[3]; test(pairs.size()%2==0);
 int target=0;for(size_t i=0;i<pairs.size();i+=2){
   int a=pairs[i]-48,b=pairs[i+1]-48; test(a>=0 && a<b && b<6);
   target |= 1<<(ti(b)+a);
 }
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
    res.target+=((bits&32767)==target);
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
  cout<<r.least<<" "<<r.aut<<" "<<r.target<<" ";output(r.flag);cout<<char(10);
 }
}
