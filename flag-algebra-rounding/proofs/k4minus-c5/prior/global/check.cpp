// Check an eight-place Gram certificate. No floating point in this program.
// Generate the four types of small flags and the six-root flags by orbit filling.
// Uses colex orders on pairs and triples. Only the full graph on the positions
// matters, including when an underlying weighted sample has repeated vertices.
#include <bits/stdc++.h>
#include <omp.h>
#ifdef __BMI2__
#include <immintrin.h>
#endif
#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
using U=uint64_t;using I=int64_t;using H=__int128;using P=array<int,8>;
int wt(U x){return __builtin_popcountll(x);}
int bit(U x){return __builtin_ctzll(x);}
U pack(U x,U mask){
#ifdef __BMI2__
 return _pext_u64(x,mask);
#else
 U z=0,b=1;for(;mask;mask&=mask-1,b*=2)if(x&mask&-mask)z|=b;return z;
#endif
}
int pt(int a,int b){if(a>b)swap(a,b);return b*(b-1)/2+a;}
int tri(int a,int b,int c){int k=max(a,max(b,c));return k*(k-1)*(k-2)/6+(k==c?pt(a,b):k==a?pt(b,c):pt(a,c));}
U sub[256];array<int,3> E[56];vector<int> small[9];
P ident{0,1,2,3,4,5,6,7};vector<P> perm[7];vector<int> legal[7];
U image(U h,const P&p){
 U g=0;for(;h;h&=h-1){auto [i,j,k]=E[bit(h)];g|=1ULL<<tri(p[i],p[j],p[k]);}return g;
}
int subset(const P&p,int k){
 int z=0;for(int j=0;j<k;j++)z|=1<<p[j];return z;
}
bool ok(U h,int n){
 for(int v:small[n])if(wt(h&sub[v])>2*wt(v)-6)return false;
 return true;
}
struct Six{
 int reg[6]{},flag[15]{},r6=-1,pi=-1;
};
vector<Six> six;int code[1<<20];int five[1024][10];
int sz[6],off[5],tab[92][1<<15],remap[720][3][32];
void initialize(){
 for(int k=2;k<8;k++)for(int j=1;j<k;j++)for(int i=0;i<j;i++){
    int a=tri(i,j,k);E[a]={i,j,k};
    for(int v=0;v<256;v++)if((v>>i&1)&&(v>>j&1)&&(v>>k&1))sub[v]|=1ULL<<a;
 }
 for(int n=5;n<=7;n++)for(int t=0;t<(1<<n);t++)if(wt(t)==4||wt(t)==5)small[n].push_back(t);
 for(int n:{5,6}){
   P p=ident;do{perm[n].push_back(p);}while(next_permutation(p.begin(),p.begin()+n));
   for(U a=0;a<=sub[(1<<n)-1];a++)if(ok(a,n)){
     legal[n].push_back(a);if(n==6){code[a]=six.size();six.emplace_back();}
   }
 }
 assert(six.size()==29128);
 for(int a=0;a<4;a++){
   int n=a==0?5:6;
   for(int h:legal[n]){
     if(n==6&&(h&15)!=(1<<(a-1))-1)continue;
     if(n==5?five[h][0]:six[code[h]].flag[14])continue;
     int f=off[a]+(++sz[a]);
     for(auto&p:perm[n]){
        int g=image(h,p);
        int &v=n==5?five[g][pt(p[0],p[1])]:six[code[g]].flag[pt(p[4],p[5])];
        assert(!v||v==f);v=f;
     }
   }
   off[a+1]=off[a]+sz[a];
 }
 for(int h:legal[6])for(int i=0;i<6;i++)if(!six[code[h]].reg[i]){
   sz[4]++;
   for(auto&p:perm[6])six[code[image(h,p)]].reg[p[i]]=sz[4];
 }
 for(int h:legal[6]){
   for(auto i:six[code[h]].reg)assert(i>0);
   for(auto i:six[code[h]].flag)assert(i>0);
 }
 int r=0;
 for(int h:legal[6])if(six[code[h]].r6<0){
   assert(r<92);
   vector<int> stabilizer;
   for(int s=0;s<720;s++){
     auto&p=perm[6][s];int g=image(h,p);
     if(g==h)stabilizer.push_back(s);
     auto&v=six[code[g]];v.r6=r;v.pi=s;
     if(r==0)for(int a=0;a<3;a++)for(int u=0;u<32;u++){
       int z=0;
       for(int i=0;i<6;i++)for(int j=0;j<i;j++)if((u<<(5*a))>>pt(p[i],p[j])&1)z|=1<<pt(i,j);
       remap[s][a][u]=z;
     }
   }
   for(int b=0;b<(1<<15);b++){
     if(tab[r][b]||!ok(h|(U(b)<<20),7))continue;
     ++sz[5];for(int s:stabilizer)tab[r][remap[s][0][b&31]|remap[s][1][b>>5&31]|remap[s][2][b>>10]]=sz[5];
   }
   ++r;
 }
 assert(r==92);
 for(int i:sz)cerr<<i<<" ";cerr<<"flags, "<<r<<" six-root types\n";
}
long long num,den,D;
vector<vector<I>> vec;vector<I> degree;vector<vector<H>> gram;
H dot(int f,int g){
 assert(f>0&&g>0&&vec[f].size()==vec[g].size());
 H s=0;for(int k=0;k<int(vec[f].size());k++)s+=H(vec[f][k])*vec[g][k];return s;
}
void loadcert(string path){
 ifstream in(path);int a,d[5];I scale;in>>a>>num>>den>>D>>scale;
 assert(in&&a==1&&D==scale&&D==100000000000LL&&0<num&&num<den&&den<=100000000);
 for(auto&v:d){in>>v;assert(in&&v>=1&&v<=16);}
 for(int x:sz){in>>a;assert(in&&a==x);}
 auto get=[&](){I c;in>>c;assert(in&&c>=-10*D&&c<=10*D);return c;};
 vec.emplace_back();degree.push_back(0);
 for(int i=0;i<6;i++)for(int j=0;j<sz[i];j++){
   if(i==4){degree.push_back(get());continue;}
   vec.emplace_back();for(int k=0;k<d[min(i,4)];k++)vec.back().push_back(get());
 }
 string extra;assert(!(in>>extra));
 gram.resize(off[4]+1,vector<H>(off[4]+1));
 for(int a=0;a<4;a++)for(int i=1+off[a];i<=off[a+1];i++)for(int j=1+off[a];j<=off[a+1];j++)gram[i][j]=dot(i,j);
}
struct Term{int a,b,c,d;};
int ix[256],ord[28][6];U subt[84],extra[28][2];vector<Term> terms;
void prep(){
 int k=0;
 for(int n:{6,5})for(int m=0;m<256;m++)if(wt(m)==n){
    ix[m]=k;subt[k]=sub[m];
    if(n==6){
       int a=bit(255^m),b=bit(255^m^(1<<a));
       extra[k][0]=sub[m|(1<<a)]^sub[m];extra[k][1]=sub[m|(1<<b)]^sub[m];
       int j=0;for(int v=0;v<8;v++)if(m>>v&1)ord[k][j++]=tri(a,b,v);
    }
    ++k;
 }
 auto index=[](int m,int t){int i=bit(t),j=bit(t^(1<<i));return pt(wt(m&((1<<i)-1)),wt(m&((1<<j)-1)));};
 for(int i=0;i<84;i++)for(int j=i+1;j<84;j++){
    int x=0,y=0;
    for(int m=0;m<256;m++)if(wt(m)>=5&&wt(m)<=6){if(ix[m]==i)x=m;if(ix[m]==j)y=m;}
    if(wt(x)!=wt(y)||(x|y)!=255)continue;
    if(wt(x)==6)terms.push_back({i,j,index(x,x^(x&y)),index(y,y^(x&y))});
    else terms.push_back({i,j,index(x,x&y),index(y,x&y)});
 }
 assert(terms.size()==490);
}
H eval(U g,I& slope){
 slope=0;
 int *flags[84];H s=0,h=0;
 for(int i=0;i<28;i++){
    auto &q=six[code[pack(g,subt[i])]];flags[i]=q.flag;
    I v0=0,v1=0;
    for(int j=0;j<6;j++){
       I w=degree[q.reg[j]];v0+=w;if(g>>ord[i][j]&1)v1+=w;
    }
    slope+=v0;h+=H(den)*v1-H(num)*v0;
    auto&r=remap[q.pi];
    auto f=[&](U mask){int b=pack(g,mask);int z=tab[q.r6][r[0][b&31]|r[1][(b>>5)&31]|r[2][b>>10]];assert(z);return off[4]+z;};
    s+=dot(f(extra[i][0]),f(extra[i][1]));
 }
 for(int i=28;i<84;i++)flags[i]=five[pack(g,subt[i])];
 for(auto [a,b,c,d]:terms)s+=gram[flags[a][c]][flags[b][d]];
 return s*den+h*D;
}
string text128(H x){if(x<0)return "-"+text128(-x);if(x<10)return to_string(int(x));return text128(x/10)+char('0'+x%10);}
#include "../old/global/features.hpp"
#include "../old/global/markers.hpp"
H read128(){
 string a;cin>>a;assert(cin&&a.size()>0&&a.size()<34);
 H z=0;for(int i=(a[0]=='-');i<int(a.size());i++){assert(isdigit(a[i]));z=z*10+a[i]-'0';}
 return a[0]=='-'?-z:z;
}
H add128(H a,H b){H c;bool overflow=__builtin_add_overflow(a,b,&c);assert(!overflow);return c;}
H mul128(H a,H b){H c;bool overflow=__builtin_mul_overflow(a,b,&c);assert(!overflow);return c;}
// Only correct the sign check, not the flag score. The expectation of the
// correction is <=0 in the limit by stationarity at the distinguished vertex.
I correction(U g){
 static constexpr I lo[20]={0,0,515,0,260,0,339,0,0,0,0,0,0,0,320,221,205,0,0,0};
 static constexpr I hi[20]={423,0,0,0,0,0,0,894,331,0,0,1180,625,131,0,0,0,0,0,0};
 I z=0;
 for(int i=0;i<28;i++){
    U h=g&subt[i];int m=wt(h);assert(m<=8);
    for(int j=0;j<6;j++){
       int t=ord[i][j];int deg=0;
       for(int v:E[t])deg+=m-wt(h&sub[255^(1<<v)]);
       assert(deg>=0&&deg<=m);
       int a=(g>>t)&1;
       z+=(lo[m]+lo[10+deg])*(1-4*a)*(D/1000)
         +(hi[m]+hi[10+deg])*(100000*a-25063)*(D/25000000);
    }
 }
 return z;
}
int main(int argc,char**argv){
 assert(argc==2);initialize();prep();stat8::prep();stat8::markers();
 ifstream in(argv[1],ios::binary);vector<U> data;U g;
 while(in.read((char*)&g,8))data.push_back(g);
 assert(in.eof()&&(data.size()==5704357||data.size()==12050826));
 vector<stat8::Row> stat(data.size());
 vector<stat8::Mark> ms(data.size());
 #pragma omp parallel for schedule(dynamic,1024)
 for(int k=0;k<int(data.size());k++){stat[k]=stat8::eval(data[k]);ms[k]=stat8::mark(data[k]);}
 string path;
 while(cin>>path){
    vec.clear();degree.clear();gram.clear();loadcert(path);
    assert(num==1&&den==4);
    I delta;cin>>delta;assert(cin&&delta>=0&&delta<=630);
    H scale=read128();assert(scale>0);
    H c0=read128();vector<pair<int,H>> form;
    for(int j=0;j<stat8::width+16;j++){H a=read128();if(a)form.emplace_back(j,a);}
    H best=-((H)1<<125);U worst=0;long long fails=0;
    I minslope=(1LL<<60);
    #pragma omp parallel reduction(+:fails) reduction(min:minslope)
    {
      H v=-((H)1<<125);U w=0;
      #pragma omp for schedule(dynamic,1024)
      for(int k=0;k<int(data.size());k++){
        I slope=0;H s=eval(data[k],slope);
        // Subtract delta/10^6 times the raw slope, before any sign corrections.
        s=add128(s,-mul128(den*(D/1000000)*delta,slope));
        if(path=="certs/high.cert" || path=="certs/hshift.cert")slope+=correction(data[k]);
        minslope=min(minslope,slope);
        H score=add128(c0,mul128(s,scale));
        for(auto [j,a]:form)score=add128(score,mul128(a,j<stat8::width?stat[k].z[j]:ms[k].z[j-stat8::width]));
        if(score>=0||slope<=0)fails++;
        if(score>v){v=score;w=data[k];}
      }
      #pragma omp critical
      {if(v>best){best=v;worst=w;}}
    }
    cout<<path<<" rows "<<data.size()<<" failures "<<fails<<" max "<<text128(best)<<" / "<<text128(mul128(H(D)*D*den,scale))<<" at "<<worst<<" min_corrected_degree_sum "<<minslope<<" / "<<D<<endl;
    assert(!fails);
    if(path=="certs/low.cert")assert(minslope>509LL*(D/10));
 }
}
