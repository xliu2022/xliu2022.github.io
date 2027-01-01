// Exhaustive independent evaluation of the F35 degree and edge-common-neighbour exclusions.
// Neither the floating search nor the hosts of any previous paper are used.
#ifdef NDEBUG
#error keep assertions enabled
#endif
#include <bits/stdc++.h>
using namespace std;
using I=__int128_t;
using LL=long long;
using V=vector<int>;
constexpr int U=100000000,L=6592374,D=31000000;
constexpr LL S=1LL<<24;
int pos(int i,int j){if(i>j)swap(i,j);return j*(j-1)/2+i;}
int bit(int g,int i,int j){return (g>>pos(i,j))&1;}
int induced(int g,const V& p){
 int v=0;
 for(int j=0;j<(int)p.size();j++)for(int i=0;i<j;i++)v|=bit(g,p[i],p[j])<<pos(i,j);
 return v;
}
using Mat=vector<vector<I>>;
struct Cert{
 string label; int m,lo,hi;
 vector<LL> a; LL stat; array<LL,90> link{};
 vector<Mat> G;
 Cert(string path,string name,int n,int l,int h){
   ifstream f(path+"/"+name+".dat"); int nc,ng;
   f>>label>>m>>lo>>hi>>nc>>ng;
   assert(f&&label==name&&m==n&&lo==l&&hi==h);
   lo*=100000;hi*=100000;
   assert(nc==(m==1?639:m==2?1060:2828)&&ng==(m==1?97:m==2?130:226));
   // Linear weights are stored in units of 2^-36, Gram entries in units of 2^-48.
   // The rescaled weights are 128-bit, so do not first multiply in long long.
   a.resize(nc);
   for(auto &v:a){f>>v;assert(f&&v>=0&&v<(1LL<<56));}
   assert(a[2]==0&&a[3]==0);
   f>>stat;assert(f&&abs(stat)<(1LL<<56));
   for(auto &x:link){f>>x;assert(f&&abs(x)<(1LL<<56));}
   for(int i=0;i<ng;i++){
     int b,r;f>>b>>r;
     int d=i==0?20:i<7?72:i<97?32:i==97?(m==2?20:72):(m==2?16:32);
     assert(f&&b==d&&r>=0&&r<=d);
     vector<LL>X(b*r);for(auto&v:X){f>>v;assert(f&&v>-(1LL<<35)&&v<(1LL<<35));}
     Mat W(b,vector<I>(b));
     for(int j=0;j<b;j++)for(int k=0;k<b;k++)for(int t=0;t<r;t++)W[j][k]+=I(X[r*j+t])*X[r*k+t];
     G.push_back(move(W));
   }
   string s;assert(!(f>>s));
 }
};
struct Orbit{V id,mul;vector<char> good;};
Orbit orbit(int n){
 int N=1<<(n*(n+1)/2);
 Orbit a;a.id.assign(N,-1);a.good.resize(N);
 V p(n+1);iota(p.begin(),p.end(),0);
 for(int x=0;x<N;x++)if(a.id[x]<0){
   int j=a.mul.size(),s=0;
   do{
      int q=induced(x,p);assert(q>=x);
      if(a.id[q]<0){a.id[q]=j;s++;}
      else assert(a.id[q]==j);
   }while(next_permutation(p.begin(),p.begin()+n));
   a.mul.push_back(s);a.good[x]=true;
 }
 assert(accumulate(a.mul.begin(),a.mul.end(),0)==N);
 return a;
}
struct Index{
 V m;int n=0;
 void init(V keys,int want){
   m.assign(*max_element(keys.begin(),keys.end())+1,-1);
   for(int x:keys)m[x]=1;
   for(int& z:m)if(z>=0)z=n++;
   assert(n==want);
 }
 int operator()(int x) const {int y=m.at(x);assert(y>=0);return y;}
};
int pairkey(int x,int y,int e){return min(x,y)+8*max(x,y)+64*e;}
Index makepair(int n){
 Index a;V keys;
 for(int x=0;x<n;x++)for(int y=0;y<n;y++)for(int e:{0,1})keys.push_back(pairkey(x,y,e));
 a.init(keys,n*(n+1));return a;
}
Index four(bool edge){
 Index a;V keys;
 for(int g=0;g<64;g++)if(!edge||(g&1))
   keys.push_back(min(g,induced(g,{0,1,3,2})));
 a.init(keys,edge?20:40);return a;
}
int triKey(int a,int b,int c,int g){
 int v[3]={a,b,c};V p={0,1,2};int z=1<<20;
 do{
  z=min(z,v[p[0]]+8*v[p[1]]+64*v[p[2]]+512*induced(g,p));
 }while(next_permutation(p.begin(),p.end()));
 return z;
}
Index triple(int n){
 Index a;V keys;
 for(int x=0;x<n;x++)for(int y=0;y<n;y++)for(int z=0;z<n;z++)for(int g=0;g<8;g++)keys.push_back(triKey(x,y,z,g));
 a.init(keys,n==4?120:816);return a;
}
Index oneTwo(int n){
 Index a;V keys;
 for(int x=0;x<n;x++)for(int y=0;y<n;y++)for(int z=y;z<n;z++)keys.push_back(x+8*y+64*z);
 a.init(keys,n==4?40:288);return a;
}
array<int,32768> F;
void goal(){
 // Pick degree-three centers, pick two degree-two connectors, assign leaves.
 for(int a=0;a<6;a++)for(int b=a+1;b<6;b++)for(int c=0;c<6;c++)if(c!=a&&c!=b)
   for(int d=0;d<6;d++)if(d!=a&&d!=b&&d!=c){
     int g=0;
     for(int x=0;x<6;x++)if(x!=a&&x!=b){
       if(x!=d)g|=1<<pos(a,x);
       if(x!=c)g|=1<<pos(b,x);
     }
     F[g]=1;
   }
 assert(accumulate(F.begin(),F.end(),0)==180);
}
struct Max{I val=-(I(1)<<126);int who=-1;};
void put(I n){if(n<0){cout<<'-';n=-n;}if(n>=10)put(n/10);cout<<int(n%10);}
void best(Max&a,I x,int k){if(a.val<x||(a.val==x&&k<a.who))a={x,k};}
vector<Max> one(const vector<Cert>& all){
 array<Orbit,7> H;for(int j=2;j<=6;j++)H[j]=orbit(j);
 assert(H[2].mul.size()==6&&H[3].mul.size()==20&&H[4].mul.size()==90&&H[5].mul.size()==544&&H[6].mul.size()==5096);
 auto idx=four(false),edges=four(true),pairs=makepair(8);
 V reps;for(int x=0;x<(1<<21);x++)if(H[6].good[x])reps.push_back(x);
 int N=all.size();vector<Max> output(N);
 #pragma omp parallel
 {
   vector<Max> high(N);
   #pragma omp for schedule(dynamic,24)
   for(int k=0;k<int(reps.size());k++){
    V perm={0,1,2,3,4,5,6};vector<I> sum(N);
    do{
      int g=induced(reps[k],perm);
      int Rg=induced(g,{0,1,2,3,4,6});
      int R=F[Rg],P=F[g&32767],X=bit(g,6,0),Y=bit(g,6,5),B=bit(g,0,5);
      int f=R-F[Rg^(1<<10)],p=P-F[(g&32767)^(1<<10)];
      int typ=min(induced(g,{6,0,1,2}),induced(g,{6,0,2,1}));
      int t=idx(typ),edge=X?edges(typ):0;
      int u=H[5].id[Rg],q4=induced(g,{0,1,2,3,6}),v=H[4].id[q4];
      int a=H[3].id[induced(g,{0,1,2,6})],b=H[3].id[induced(g,{3,4,5,6})];
      int q2=induced(g,{0,1,6}),u2=H[2].id[q2];
      auto col=[&](int j,int n){int r=bit(g,j,6)<<n;for(int i=0;i<n;i++)r|=bit(g,j,i)<<i;return r;};
      auto flag=[&](int i){return pairs(pairkey(col(i,2),col(i+1,2),bit(g,i,i+1)));};
      int y=flag(2),z=flag(4),l=col(4,4),r=col(5,4);
      for(int j=0;j<N;j++){
        const auto &H0=all[j];const auto &w=H0.a;
        I G=H0.G[0][a][b];
        if(H[2].good[q2])G+=H[2].mul[u2]*H0.G[1+u2][y][z];
        if(H[4].good[q4])G+=H[4].mul[v]*H0.G[7+v][l][r];
        I lin=I(w[X])*(P*U-L)+I(w[4+X+2*Y+4*B])*f*U+I(w[12+X+Y])*p*U;
        lin+=I(H0.stat)*(R-P)*U;
        if(H0.m==1){
            lin+=I(w[15+t])*B*U+I(w[55+u])*(D-Y*U)+I(w[599+t])*(B-Y)*U;
        }else{
            lin+=I(w[15+t])*(B*U-D)+I(w[55+u])*(Y*U-D)+I(H0.link[v])*U;
            if(X)lin+=I(w[599+edge])*(H0.hi-B*Y*U);
        }
        sum[j]+=(I(H0.m==1?1:2)*R*S*S+G)*U+lin*4096;
      }
    }while(next_permutation(perm.begin(),perm.begin()+6));
    for(int j=0;j<N;j++)best(high[j],sum[j],reps[k]);
   }
   #pragma omp critical
   for(int j=0;j<N;j++)best(output[j],high[j].val,high[j].who);
 }
 return output;
}
vector<Max> multi(const vector<Cert>& all,int m){
 auto w5=orbit(4);
 int n=1<<m, nc=1<<(6+4*m);
 auto pair=makepair(n),tripleMap=triple(n),few=oneTwo(n);
 V rep(nc,-1);int nr=0;
 for(int code=0;code<nc;code++)if(rep[code]<0){
   int x=code&63;
   for(int i=0;i<m;i++)x|=((code>>(6+4*i))&15)<<pos(0,4+i);
   V p(4+m);iota(p.begin(),p.end(),0);
   do{do{
       int v=induced(x,p),w=v&63;
       for(int j=0;j<m;j++)w|=((v>>pos(0,4+j))&15)<<(6+4*j);
       assert(w>=code);
       if(rep[w]<0)rep[w]=nr;
       else assert(rep[w]==nr);
   }while(next_permutation(p.begin()+4,p.end()));}while(next_permutation(p.begin(),p.begin()+4));
   nr++;
 }
 assert(nr==(m==2?572:2910));
 int N=all.size(),b1=m==2?120:816,b2=m==2?40:288;
 vector<int> f(nr);vector<vector<I>> out(N,vector<I>(nr));
 for(int code=0;code<nc;code++){
   int x=code&63,c[4]={};
   for(int j=0;j<m;j++)for(int i=0;i<4;i++)c[i]|=((code>>(6+4*j+i))&1)<<j;
   int v=w5.id[code&1023];
   int G=code&16383,flip=F[G+(1<<14)]-F[G];
   int t=tripleMap(triKey(c[0],c[1],c[2],x&7));
   int y=few(c[0]+8*min(c[1],c[2])+64*max(c[1],c[2]));
   int e=bit(x,0,3),X=c[0]&1,Y=c[3]&1,B=(c[3]&3)==3;
   int a=pair(pairkey(c[0],c[1],bit(x,0,1))),b=pair(pairkey(c[2],c[3],bit(x,2,3)));
   int r=c[0]+n*c[1]+n*n*bit(x,0,1);
   auto col=[&](int i){return c[i]+n*bit(x,0,i)+2*n*bit(x,1,i);};
   int h=rep[code];f[h]++;
   for(int j=0;j<N;j++)if(all[j].m==m){
     const auto& k=all[j];const auto& w=k.a;
     int g=619;
     I lin=I(w[g+t])*(U*Y-D);g+=b1;
     lin+=I(w[g++])*flip*U;
     lin+=I(w[g+y])*(U*e-D);g+=b2;
     lin+=I(w[g+t])*(k.hi-B*U);g+=b1;
     if(m==2){lin+=I(w[g+t])*(B*U-k.lo);g+=b1;}
     lin+=I(w[g+y])*X*(k.hi-U*e*Y);g+=b2;
     assert(g==int(w.size()));
     lin-=I(k.link[v])*U;
     I q=k.G[97][a][b]+k.G[98+r][col(2)][col(3)];
     out[j][h]+=lin*4096+q*U;
   }
 }
 vector<Max> res(N);
 // 720 is a multiple of both 2!*4! and 3!*4!.
 for(int j=0;j<N;j++)if(all[j].m==m){
    for(int i=0;i<nr;i++){assert(f[i]>0&&720%f[i]==0);best(res[j],out[j][i]*(720/f[i]),i);}
 }
 cout<<"m="<<m<<" checked "<<nc<<" labelled extensions and "<<nr<<" orbits\n";
 return res;
}
int main(int argc,char** argv){
 assert(argc==2);ios::sync_with_stdio(false);goal();
 vector<Cert> all;
 all.emplace_back(argv[1],"D3",1,0,310);
 all.emplace_back(argv[1],"B0",3,0,95);
 V p={95,210,300,320,340,360,380,400,1000};
 vector<string> names={"B1","B2","C1","C2","C3","C4","C5","B4"};
 for(int i=0;i<8;i++)all.emplace_back(argv[1],names[i],2,p[i],p[i+1]);
 auto first=one(all);cout<<"m=1 checked 2097152 labelled extensions and 5096 orbits\n";
 auto pair=multi(all,2),tri=multi(all,3);
 I base=I(720)*S*S;
 cout<<"common denominator ";put(base*U);cout<<"\n";
 bool pass=true;
 for(int j=0;j<int(all.size());j++){
    const auto &k=all[j];
    Max r=first[j],w=k.m==1?Max{0,-1}:k.m==2?pair[j]:tri[j];
    I ceil=base*L*(k.m==1?1:2);
    cout<<k.label<<" ";put(r.val);cout<<" ";put(w.val);cout<<" ";
    put(ceil-r.val-w.val);cout<<" approx "<<setprecision(11)<<double(r.val+w.val)/double(base*U)/(k.m==1?1:2)<<"\n";
    if(r.val+w.val>=ceil)pass=false;
 }
 cout.flush();assert(pass);
 cout<<"PASS F35 general-to-triangle-free exclusion.\n";
}
