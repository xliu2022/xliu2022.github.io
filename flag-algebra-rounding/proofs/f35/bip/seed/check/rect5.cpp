// Independent check of rectangular five-by-five Gram systems.
// No canonical labeller and no precomputed coefficients are used.
#ifdef NDEBUG
#error Assertions required
#endif
#include <bits/stdc++.h>
#ifdef __BMI2__
#include <immintrin.h>
#endif
using namespace std;
using I=__int128_t;
int b(int i,int j){return 1<<(5*i+j);}
int extract(unsigned a,unsigned m){
#ifdef __BMI2__
 return _pext_u32(a,m);
#else
 int r=0,t=1;
 for(;m;m&=m-1){if((m&-m)&a)r+=t;t<<=1;}
 return r;
#endif
}
int tr(int a){return a*(a+1)/2;}
void dec(I x){if(x<0)cout<<'-',x=-x;if(x>9)dec(x/10);cout<<int(x%10);}
struct Tab{
 int first=0,last=0;
 vector<int> blk,idx;
};
struct Sum{
 int smallest=1<<25,trans=1<<25,aut=0;
 int f=0,d=0,d2=0,h=0,un=0,joint=0,intra=0;
 vector<I> gram;
};
int main(int argc,char**argv){
 assert(argc==3);
 ifstream a(argv[1]),t(argv[2]);
 long long scale;int ns,N,K;a>>scale>>ns>>N>>K;
 assert(a&&scale==(1LL<<42)&&ns>0&&ns<=20&&N==5624&&K==438);
 vector<int> X(N);for(int&x:X){a>>x;assert(x>=0&&x<(1<<25));}
 cout<<scale<<" "<<ns<<" "<<N<<"\n";
 for(int s=0;s<ns;s++){
    for(int i=0;i<6;i++){long long w;a>>w;assert(a);cout<<w<<' ';}
    cout<<"\n";
 }
 vector<int> dim(K),ofs(K);
 vector<vector<I>> G(ns);
 for(int id=0;id<K;id++){
    int n;a>>n;assert(a&&n>=1&&n<=176);
    dim[id]=n;ofs[id]=G[0].size();
    vector<vector<long long>> factor;
    for(auto& H:G){
        int r;a>>r;assert(a&&r>=0&&r<=n);
        vector<long long> W(n*r);
        for(auto&v:W){a>>v;assert(a&&v>-(1LL<<50)&&v<(1LL<<50));}
        if(ns==9){
            int k=factor.size();
            if(k>=4)assert(W.size()==factor[3].size());
            if(k>=6){
                int ia=k==8?4:3,ib=k==6?4:5;
                for(int j=0;j<W.size();j++)assert(W[j]==factor[ia][j]+factor[ib][j]);
            }
            factor.push_back(W);
        }
        for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
            I z=0;for(int k=0;k<r;k++)z+=I(W[i*r+k])*W[j*r+k];
            H.push_back(z);
        }
    }
 }
 vector<Tab> table(8);
 for(auto& z:table){
    int r,c,n;t>>r>>c>>n;assert(t&&(r==1||r==3||r==5)&&(c==1||c==3||c==5)&&r+c<10);
    int p=(5+r)/2,q=(5+c)/2;assert(n==(1<<(p*q)));
    int root=0;
    for(int i=0;i<5;i++)for(int j=0;j<5;j++){
        if(i<p&&j<q)z.first+=b(i,j);
        if((i<r||i>=p)&&(j<c||j>=q))z.last+=b(i,j);
        if(i<r&&j<c)root|=1<<(i*q+j);
    }
    vector<int> assigned(1<<(r*c),-1);
    z.blk.resize(n);z.idx.resize(n);
    for(int y=0;y<n;y++){
        int k,v;t>>k>>v;assert(t&&k>=0&&k<K&&v>=0&&v<dim[k]);
        int& u=assigned[extract(y,root)];
        if(u<0)u=k;
        assert(u==k);z.blk[y]=k;z.idx[y]=v;
    }
 }
 string extra;assert(!(a>>extra)&&!(t>>extra));
 const int M=120*120;
 vector<array<array<int,32>,5>> table5(M);
 array<int,5> p{0,1,2,3,4};int order=0;
 do{
   array<int,5> q{0,1,2,3,4};
   do{
       auto& T=table5[order++];
       for(int i=0;i<5;i++)for(int j=0;j<32;j++){
          int code=0;for(int k=0;k<5;k++)if(j>>k&1)code|=b(p[i],q[k]);T[i][j]=code;
       }
   }while(next_permutation(q.begin(),q.end()));
 }while(next_permutation(p.begin(),p.end()));
 assert(order==M);
 // Pairing the transpose is needed since rows and columns may have different statistics.
 vector<int> trans(1<<15),trans2(1<<10);
 for(int x=0;x<trans.size();x++)for(int i=0;i<15;i++)if(x>>i&1)trans[x]|=b(i%5,i/5);
 for(int x=0;x<trans2.size();x++)for(int i=0;i<10;i++)if(x>>i&1)trans2[x]|=b(i%5,i/5+3);
 int mask=0;for(int i=0;i<4;i++)for(int j=0;j<4;j++)mask|=b(i,j);
 int target=mask^b(0,0)^b(1,1)^b(2,2)^b(2,3)^b(3,2);
 int lab[16];fill(lab,lab+16,-1);
 lab[14]=0;lab[13]=1;lab[15]=2;lab[3]=lab[7]=lab[11]=3;
 vector<Sum> data(N);
 #pragma omp parallel
 {
   vector<int> used,cnt(G[0].size());
   #pragma omp for schedule(dynamic,8)
   for(int h=0;h<N;h++){
     auto& u=data[h];u.gram.assign(ns,0);int x=X[h];
     for(auto& key:table5){
         int g=0;for(int i=0;i<5;i++)g|=key[i][x>>(5*i)&31];
         u.smallest=min(u.smallest,g);
         u.trans=min(u.trans,trans[g&32767]|trans2[g>>15]);
         u.aut+=g==x;
         int r=g&15,s=(g>>5)&15;
         u.f+=__builtin_popcount(r)==3&&__builtin_popcount(s)==3&&r!=s;
         u.d+=!(g&1);u.d2+=!(g&3);
         if((g&mask)==target){
            int i=lab[(g>>20)&15],j=lab[extract(g,b(0,4)|b(1,4)|b(2,4)|b(3,4))];
            bool e=g&b(4,4);
            u.h+=288;
            if(i<0||j<0||(!e&&i!=j))u.un+=288;
            if(i>=0&&i==j){u.joint+=288;if(i<3&&e)u.intra+=288;}
         }
         for(auto& tab:table){
            int a=extract(g,tab.first),v=extract(g,tab.last);
            int i=tab.idx[a],j=tab.idx[v];if(j>i)swap(i,j);
            int index=ofs[tab.blk[a]]+tr(i)+j;
            if(!cnt[index]++)used.push_back(index);
         }
     }
     // Absolute sums < 14400*8*176*2^100 < 2^125.
     for(int i:used){
         for(int s=0;s<ns;s++)u.gram[s]+=G[s][i]*cnt[i];
         cnt[i]=0;
     }used.clear();
   }
 }
 map<int,int> names;long long size=0;
 for(int i=0;i<N;i++){
   auto& d=data[i];assert(names.emplace(d.smallest,i).second&&d.aut>0&&M%d.aut==0);
   size+=M/d.aut;
 }
 assert(size==(1<<25));
 cerr<<"All 2^25 matrices covered.\n";
 for(auto& d:data){
    int j=names.at(d.trans);
    cout<<j<<" "<<d.f<<" "<<d.d<<" "<<d.d2<<" "<<d.h<<" "<<d.un<<" "<<d.joint<<" "<<d.intra;
    for(auto x:d.gram){cout<<" ";dec(x);}cout<<"\n";
 }
}
