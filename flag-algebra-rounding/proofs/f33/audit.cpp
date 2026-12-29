// Independent integer recount of an order-8 structural certificate. Standard 170 blocks, literal 8! orders.
#include <algorithm>
#include <array>
#include <sstream>

#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef __BMI2__
#include <immintrin.h>
#endif


constexpr int orders = 40320;
constexpr int triangle(int n) { return n * (n - 1) / 2; }
constexpr int bit(int x, int y) {
    return x < y ? triangle(y) + x : triangle(x) + y;
}
void check(bool good, const char* why) {
    if (!good) throw std::runtime_error(why);
}

// Compress only the edges incident to the second tail, omitting root-root edges.
constexpr unsigned right_mask(int t) {
    unsigned mask = 0;
    int first = t + (8 - t) / 2;
    for (int j = first; j < 8; ++j) {
        for (int i = 0; i < t; ++i) mask |= 1U << bit(i, j);
        for (int i = first; i < j; ++i) mask |= 1U << bit(i, j);
    }
    return mask;
}
inline unsigned compress(unsigned graph, unsigned mask) {
#ifdef __BMI2__
    return _pext_u32(graph, mask);
#else
    unsigned result = 0, output = 1;
    while (mask) {
        unsigned low = mask & -mask;
        if (graph & low) result |= output;
        mask ^= low;
        output <<= 1;
    }
    return result;
#endif
}

std::vector<unsigned> build_actions() {
    std::vector<unsigned> table(4 * 128 * orders);
    int p = 0;
    std::array<int, 8> new_label{0,1,2,3,4,5,6,7};
    do {
        int position[28];
        for (int j = 1; j < 8; ++j) for (int i = 0; i < j; ++i)
            position[bit(i,j)] = bit(new_label[i], new_label[j]);
        for (int c = 0; c < 4; ++c) for (unsigned word = 1; word < 128; ++word) {
            unsigned value = 0;
            for (unsigned bits = word; bits; bits &= bits - 1)
                value |= 1U << position[7*c + __builtin_ctz(bits)];
            table[(128*c + word)*orders + p] = value;
        }
        ++p;
    } while (std::next_permutation(new_label.begin(), new_label.end()));
    check(p == orders, "wrong permutation count");
    return table;
}


using namespace std;
using Z=__int128_t;
using ll=long long;
string dec(Z x) {
 if(x<0)return "-"+dec(-x);
 string s;do{s+=char('0'+int(x%10));x/=10;}while(x);
 reverse(s.begin(),s.end());return s;
}
struct Basis {
 int t,n;
 vector<int> block,flag;
};
int offset=0;
vector<array<int,4>> blocks;
unsigned relabel(unsigned g,const vector<int>&p){
 unsigned h=0;
 for(int i=1;i<int(p.size());i++)for(int j=0;j<i;j++)
  h|=((g>>bit(p[i],p[j]))&1)<<bit(i,j);
 return h;
}
Basis setup(int t){
 int f=(8+t)/2,b=triangle(t);
 vector<int> row(1<<(triangle(f)-b),-1),root(1<<b,-1);
 vector<int> p(f);iota(p.begin(),p.end(),0);int n=0;
 for(unsigned m=0;m<row.size();m++){
  if(row[m]!=-1)continue;
  do{row[relabel(m<<b,p)>>b]=n;}while(next_permutation(p.begin()+t,p.end()));n++;
 }
 p.resize(t);
 int a=0;
 for(unsigned h=0;h<root.size();h++){
  unsigned k=h;
  do{k=min(k,relabel(h,p));}while(next_permutation(p.begin(),p.end()));
  if(h==k){
   root[h]=offset;blocks.push_back({t,int(h),n,offset});offset+=n*n;a++;
  }
 }
 cout<<"root "<<t<<" types "<<a<<" flags "<<n<<endl;
 return {t,n,root,row};
}
vector<int> target(){
 unsigned m=0;
 for(auto pair:vector<pair<int,int>>{{0,1},{0,2},{0,4},{0,5},{1,2},{1,5}})
  m|=1u<<bit(pair.first,pair.second);
 vector<int> H(1<<15),p={0,1,2,3,4,5};
 do{H[relabel(m,p)]=1;}while(next_permutation(p.begin(),p.end()));
 check(accumulate(H.begin(),H.end(),0)==360,"target");
 return H;
}

constexpr Z S=1000000000000LL;
constexpr Z SC=S*S;
constexpr ll L0=7596419268663LL;
ll roles[6],amp[64];
vector<Z> score;
template<int t> inline Z add(const Basis&b,unsigned h){
 constexpr int z=triangle(t),k=triangle((8+t)/2)-z;
 int x=b.block[h&((1u<<z)-1)];if(x<0)return 0;
 int i=b.flag[(h>>z)&((1u<<k)-1)],j=b.flag[compress(h,right_mask(t))];
 return score[x+i*b.n+j];
}
inline bool e(unsigned h,int x,int y){return h>>bit(x,y)&1;}
// Average over all eight positions. Vertices 0,1,2,3 must span C4.
ll delta,kap,extraW,mode,alpha,coef;
ll transfer6[32768];
void transfer(istream&in){
 check(bool(in>>coef)&&coef>0&&coef<=10000000000LL,"transfer coef");
 vector<int> p(6);iota(p.begin(),p.end(),0);
 vector<int> seen(32768);int k=0;
 for(int j=0;j<32768;j++)if(!seen[j]){
  ll v;check(bool(in>>v)&&v>=-100000000000000LL&&v<=100000000000000LL,"psi");k++;
  do{int x=relabel(j,p);seen[x]=1;transfer6[x]=v;}while(next_permutation(p.begin(),p.end()));
 }
 check(k==156,"six types");
}
Z ceildiv(Z n, Z d){return (n+d-1)/d;}
inline Z seed(unsigned g){
 if(mode>=10&&!extraW)return 0;
 int side=0;
 for(int i=1;i<4;i++)if(!e(g,0,i))side|=1<<i;
 if(__builtin_popcount(side)!=1)return 0;
 side|=1;
 for(int j=1;j<4;j++)for(int i=0;i<j;i++)
  if(e(g,i,j)!=bool(((side>>i)^(side>>j))&1))return 0;
 auto which=[&](int i){
  int m=(g>>triangle(i))&15;
  return m==15?0:m==side?1:m==(side^15)?2:m==0?3:4;
 };

 int u=which(4),v=which(5);
 int i=min(u,v),j=max(u,v);
 bool p=e(g,4,5);
 int err=(!p&&i==0&&j<3)||(!p&&i==1&&j==2)||(p&&i>0&&i<3&&(i==j||j>=3));
 int bad=(u>=3&&v>=3&&p&&e(g,4,6)&&which(7)==0);
 const Z a=24575,c=18765,z=100000;
 Z cost=(z*(u==0)-a)*(z*(v==0)-a);
 for(int l=1;l<=2;l++)cost+=(z*(u==l)-c)*(z*(v==l)-c);
 // Mode 1 adds the cubic moment, mode 3 a mass penalty.
 // Optional extra nonnegative expectation extraW/1e10 times a*(e+s+.3z+8J).
 Z result=0;
 if(u==0 && v==0 && which(6)==0 && which(7)==0 && !p){
   if(mode==1)result+=alpha*(3-4*(!e(g,4,6)))*(3-4*(!e(g,4,7)))*(SC/16);
   if(mode==2)result+=alpha*SC;
   if(mode==4)result+=alpha*int(!e(g,4,6))*SC;
 }
 if(mode==3 && which(6)==0 && which(7)==0){
   result+=alpha*((z*int(u==0)-a)*(z*int(v==0)-a)+(z*int(u==1||u==2)-2*c)*(z*int(v==1||v==2)-2*c))*(SC/(z*z));
 }
 if(mode==5 && u==0 && which(7)==0){
   result+=alpha*(z*int(v>=3&&p)-16816)*(z*int(which(6)>=3&&e(g,4,6))-16816)*(SC/(z*z));
 }
 if(which(6)==0){
   if(mode<10 && which(7)==0){
    result+=(kap*cost+(10*err)*z*z-10*delta*z)*(SC/(10*z*z));
    if(bad)result+=mode?ceildiv(1600*SC,277):ceildiv(80*SC,11);
    if(u>=3&&v==0&&p){
     result+=mode?ceildiv(32*SC,15):2*SC;
     if(e(g,4,6)){
      result-=mode?(64*500*SC)/(15*277):(80*SC)/11;
      if(e(g,4,7))result+=mode?ceildiv(32*500*500*SC,15*277*277):ceildiv(800*SC,121);
     }
    }
   }
   result+=extraW*(cost+(err+8*bad)*z*z+3*z*z/10*(u==4))*(SC/(z*z*10000000000LL));
 }
 return result;
}
int main(int argc,char**argv){
 check(argc==4,"audith hosts.g6 proof.txt scores.out");
 auto perm=build_actions();
 auto b0=setup(0),b2=setup(2),b4=setup(4),b6=setup(6);
 const auto F=target();
 score.resize(offset);
 ifstream in(argv[2]);
 string line;
 check(bool(getline(in,line)),"header");
 istringstream hdr(line);
 check(bool(hdr>>delta>>kap>>extraW),"coefficients");
 hdr>>ws;
 if(!hdr.eof()){check(bool(hdr>>mode>>alpha)&&((mode>=1&&mode<=5)||(mode>=10&&mode<=18))&&alpha>=0&&alpha<=1000,"mode");hdr>>ws;check(hdr.eof(),"trailing");}
 cout<<"mode "<<mode<<" alpha "<<alpha<<"\n";
 if(mode>=10){check(extraW>=0&&extraW<=10000000000LL,"extra");transfer(in);}
 else check(bool(in)&&delta>0&&kap>0&&kap<=100&&delta<=48*kap&&extraW>=0&&extraW<=10000000000LL,"budget");
 cout<<"delta "<<delta<<"/100000 kappa "<<kap<<"/10 extra "<<extraW<<"/1e10\n";
 auto readw=[&](ll&w){check(bool(in>>w)&&w>=0&&w<100000000000000LL,"weights");};
 for(auto&w:roles)readw(w);
 for(auto&w:amp)readw(w);
 for(auto b:blocks){
  int t=b[0],r=b[1],n=b[2],start=b[3],tag,m;
  check(bool(in>>tag>>m)&&tag==(t<<16)+r&&m==n,"flag record");
  vector<int> p(t);iota(p.begin(),p.end(),0);
  set<unsigned> seen;
  do{seen.insert(relabel(r,p));}while(next_permutation(p.begin(),p.end()));
  vector<ll>a(n*n);
  for(ll&v:a)check(bool(in>>v)&&v<50000000000000LL&&v>-50000000000000LL,"factor size");
  for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
    Z val=0;
    for(int k=0;k<n;k++)val+=Z(a[i*n+k])*a[j*n+k];
    score[start+i*n+j]=score[start+j*n+i]=Z(seen.size())*val;
  }
 }
 string name;
 check(!(in>>name),"trailing data");
 ifstream fin(argv[1]);vector<unsigned> hosts;
 while(fin>>name){
  check(name.size()==6&&name[0]=='G',"format");
  unsigned v=0;for(int j=0;j<28;j++){
   unsigned h=name[1+j/6]-63;check(h<64,"bad name");
   v|=(h>>(5-j%6)&1)<<j;
  }
  hosts.push_back(v);
 }
 int n=hosts.size();
 check(n==12346,"number");
 vector<Z> out(n);
 vector<unsigned> mins(n);
 long long total=0;
 #pragma omp parallel for reduction(+:total) schedule(dynamic,1)
 for(int i=0;i<n;i++){
  unsigned g=hosts[i];const unsigned*A[4];
  for(int k=0;k<4;k++)A[k]=&perm[(128*k+((g>>(7*k))&127))*orders];
  unsigned mn=g;int aut=0;Z sum=0;
  for(int u=0;u<orders;u++){
   unsigned h=A[0][u]|A[1][u]|A[2][u]|A[3][u];
   mn=min(mn,h);aut+=h==g;
   int role=2*(e(h,0,6)+e(h,0,7))+e(h,6,7);
   constexpr unsigned links=(1u<<15)|(1u<<16)|(1u<<21)|(1u<<22)|(1u<<27);
   int k=(h&1)+2*compress(h,links),f=F[h&32767];
   sum+=Z(roles[role])*(100000000000000LL*f-L0)+Z(amp[k])*(f-F[(h&32767)^1])*100000000000000LL;
   if(mode>=10)sum+=Z(coef)*(Z(transfer6[h&32767])*100000-L0);
   sum+=add<0>(b0,h)+add<2>(b2,h)+add<4>(b4,h)+add<6>(b6,h)+seed(h);
  }
  check(aut>0&&orders%aut==0,"automorphism");
  total+=orders/aut;mins[i]=mn;out[i]=sum;
 }
 check(set<unsigned>(mins.begin(),mins.end()).size()==hosts.size()&&total==1<<28,"coverage");
 ofstream fs(argv[3]);for(Z v:out)fs<<dec(v)<<"\n";check(bool(fs),"write");
 auto it=max_element(out.begin(),out.end());
 cout<<"complete "<<n<<" hosts, "<<total<<" labelled, worst "<<int(it-out.begin())<<" score "<<dec(*it)<<" / "<<dec(SC*orders)<<endl;
 check(*it<0,"not a proof");
 cout<<"PASS all strict"<<endl;
}

