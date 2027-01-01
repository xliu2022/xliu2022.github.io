// A direct independent verification on 5 x 4 rooted and 5 x 5 unrooted Boolean tables.
#ifdef NDEBUG
#error keep assertions enabled
#endif
#include <bits/stdc++.h>
#ifdef __BMI2__
#include <immintrin.h>
#endif
using namespace std;
using I=__int128_t;
using V=vector<int>;
unsigned ext(unsigned a,unsigned mask){
#ifdef __BMI2__
 return _pext_u32(a,mask);
#else
 unsigned r=0,b=1;
 for(;mask;mask&=mask-1){if(a&(mask&-mask))r|=b;b<<=1;}
 return r;
#endif
}
void put(I n){if(n<0){cout<<'-';n=-n;}if(n>=10)put(n/10);cout<<int(n%10);}
int tr(int a){return a*(a+1)/2;}
struct Tab{V id,slot;int l=0,r=0;};
struct Data{
 int small=1<<26,op=1<<26,aut=0;
 int root[34]={};
 int ct=0,aux[25]={};
 vector<I> sums;
};
inline int b(int x,int i,int j){return x>>(4*i+j)&1;}
inline int F(unsigned x,bool rows){
    if(rows){
        int a=x&15,c=(x>>4)&15;
        return __builtin_popcount(a)==3 && __builtin_popcount(c)==3 && a!=c;
    }
    int a=ext(x,0x1111),c=ext(x,0x2222);
    return __builtin_popcount(a)==3 && __builtin_popcount(c)==3 && a!=c;
}
inline void update(Data& v,int g){
    int *z=v.root;
    int a=1-b(g,0,0),c=1-b(g,1,0),e=1-b(g,0,1);
    z[0]+=a;z[1]+=a*e;z[2]+=a*e*c;z[3]+=a*e*c*(1-b(g,1,1));z[4]+=a*c;
    for(int w:{0,1}){
        int *y=z+5+13*w;
        bool u=w==0;
        int k=F(g,u),l=F(g>>4,u);
        y[0]+=k;y[1+a]+=l;
        y[3+2*a+1-b(g,u?2:4,0)]+=k-F(g^1,u);
        y[7+2*a+c]+=l-F((g>>4)^1,u);
        y[11]+=l;
    }
}
int trans(int x,int n){
 int r=0;
 for(int j=0;j<n*n;j++)if(x>>j&1)r|=1<<((j%n)*n+j/n);
 return r;
}
int main(int argc,char**argv){
 assert(argc==4);
 int n=atoi(argv[1]);bool root=n==4;
 assert(n==4||n==5);
 ifstream cert(argv[2]),look(argv[3]);
 int N,K,M;long long scale;cert>>N>>K>>M>>scale;
 assert(cert && N==(root?3684:5624)&&K==(root?308:438)&&M>0&&M<=12&&scale==(1LL<<43));
 V reps(N),dims(K),ofs(K);vector<vector<I>> G(M);
 for(int&x:reps){cert>>x;assert(cert&&x>=0&&x<(1<<(5*n)));}
 for(int h=0;h<K;h++){
    int l;cert>>l;assert(cert&&l>0&&l<=528);
    dims[h]=l;ofs[h]=G[0].size();
    for(auto& H:G){
       int r;cert>>r;assert(cert&&r>=0&&r<=l);vector<long long>X(l*r);
       for(auto& x:X){cert>>x;assert(cert&&x>-(1LL<<49)&&x<(1LL<<49));}
       for(int i=0;i<l;i++)for(int j=0;j<=i;j++){
          I q=0;for(int a=0;a<r;a++)q+=I(X[i*r+a])*X[j*r+a];H.push_back(q);
       }
    }
 }
 vector<Tab>T(8);
 for(auto& t:T){
    int a,b,L;look>>a>>b>>L;
    assert(look&&a>=1&&a<=5&&a%2==1&&b>=0&&b<=n&&b%2==n%2&&a+b<n+5);
    int p=(5+a)/2,q=(n+b)/2;
    assert(L==(1<<(p*q)));
    int R=0;
    for(int i=0;i<5;i++)for(int j=0;j<n;j++){
       if(i<p&&j<q)t.l|=1<<(i*n+j);
       if((i<a||i>=p)&&(j<b||j>=q))t.r|=1<<(i*n+j);
       if(i<a&&j<b)R|=1<<(i*q+j);
    }
    t.id.resize(L);t.slot.resize(L);
    V f(1<<(a*b),-3);
    for(int i=0;i<L;i++){
       int h,j;look>>h>>j;assert(look);
       if(h==-1)assert(root&&j==-1);
       else assert(h>=0&&h<K&&j>=0&&j<dims[h]);
       int& k=f[ext(i,R)];if(k==-3)k=h;
       assert(k==h);
       t.id[i]=h;t.slot[i]=j;
    }
 }
 string s;assert(!(look>>s)&&!(cert>>s));
 const int P=root?576:14400;
 vector<array<array<int,32>,5>> shifts(P);
 V A{0,1,2,3,4},B(n);iota(B.begin(),B.end(),0);
 int seq=0;
 do{do{
    auto& x=shifts[seq++];
    for(int i=0;i<5;i++)for(int j=0;j<(1<<n);j++){
       int m=0;for(int b=0;b<n;b++)if(j>>b&1)m|=1<<(A[i]*n+B[b]);
       x[i][j]=m;
    }
 }while(next_permutation(B.begin(),B.end()));}while(next_permutation(A.begin()+int(root),A.end()));
 assert(seq==P);
 V tr1(1<<15),tr2(1<<10);
 for(int j=0;j<(1<<15);j++)tr1[j]=trans(j,5);
 for(int j=0;j<(1<<10);j++)tr2[j]=trans(j<<15,5);
 int first4=0;for(int k=0;k<4;k++)first4|=15<<(5*k);
 vector<Data> data(N);
 #pragma omp parallel
 {
  V ct(G[0].size()),seen;
  #pragma omp for schedule(dynamic,8)
  for(int j=0;j<N;j++){
     Data& v=data[j];v.sums.resize(M);
     int code=reps[j],i=0;
     for(const auto& S:shifts){
        int g=0;for(int k=0;k<5;k++)g|=S[k][(code>>(n*k))&((1<<n)-1)];
        v.small=min(v.small,g);v.aut+=g==code;
        if(root)update(v,g);
        else{
            v.op=min(v.op,tr1[g&32767]|tr2[g>>15]);
            v.ct+=F(ext(g,first4),1);
        }
        for(auto& tab:T){
            int a=ext(g,tab.l),b=ext(g,tab.r);
            int k=tab.id[a];if(k<0)continue;
            int x=tab.slot[a],y=tab.slot[b];if(x<y)swap(x,y);
            int w=ofs[k]+tr(x)+y;
            if(!ct[w]++)seen.push_back(w);
        }
        i++;
     }
     for(int k:seen){for(int a=0;a<M;a++)v.sums[a]+=G[a][k]*ct[k];ct[k]=0;}
     seen.clear();
     if(!root){
        for(int r=0;r<5;r++)for(int c=0;c<5;c++){
            int mask=0;
            for(int a=0;a<5;a++)for(int b=0;b<5;b++)if(a!=r&&b!=c)mask|=1<<(5*a+b);
            v.aux[5*r+c]=ext(code,mask);
        }
     }
  }
 }
 int total=0;map<int,int> idx;
 for(int j=0;j<N;j++){
    auto& v=data[j];assert(v.aut>0&&P%v.aut==0&&idx.emplace(v.small,j).second);
    total+=P/v.aut;
 }
 assert(total==(1<<(5*n)));
 cerr<<"all "<<total<<" labelled matrices checked, "<<K<<" blocks, "<<M<<" systems\n";
 for(int j=0;j<N;j++){
    auto& v=data[j];cout<<reps[j];
    if(root){for(int x:v.root)cout<<' '<<x;}
    else{
        cout<<' '<<idx.at(v.op)<<' '<<v.ct;
        for(int x:v.aux)cout<<' '<<x;
    }
    for(auto x:v.sums){cout<<' ';put(x);}cout<<"\n";
 }
}
