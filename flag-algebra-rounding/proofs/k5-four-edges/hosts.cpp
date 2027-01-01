#include<bits/stdc++.h>
#if defined(__BMI2__) && defined(__x86_64__)
#include <immintrin.h>
#define pack_bits _pext_u64
#define deposit_bits _pdep_u64
#else
// Portable versions of the two BMI2 bit permutations. Read selected bits
// from least to most significant, or put them back in that same order.
static inline uint64_t pack_bits(uint64_t word, uint64_t mask) {
    uint64_t packed = 0;
    for (unsigned int j=0; mask; ++j, mask &= mask-1)
        packed |= ((word >> __builtin_ctzll(mask)) & 1ULL) << j;
    return packed;
}
static inline uint64_t deposit_bits(uint64_t packed, uint64_t mask) {
    uint64_t word = 0;
    for (; mask; packed >>= 1, mask &= mask-1)
        word |= (0ULL - (packed & 1ULL)) & (mask & (0ULL-mask));
    return word;
}
#endif

using namespace std;
using U=uint64_t;
template<class T> int pc(T x){return __builtin_popcountll(x);}
int F[35],I[128];
U face(int x){
  U t=0;for(int i=0;i<35;i++)if(!(F[i]&~x))t|=1ull<<i;return t;
}
vector<array<int,6>> P;
U pm6[720][15];
int canon[32768],go[32768];
vector<int> aut[32768];
int map6(int m,int p){
 int t=0;while(m){int k=__builtin_ctz(m);m&=m-1;t|=pm6[p][k];}return t;}
U move6(U m,int v,int p){
 U t=0;while(m){int k=__builtin_ctzll(m);m&=m-1;
 int h=F[k],z=0;
 while(h){int i=__builtin_ctz(h);h&=h-1;z|=1<<(i==v?6:P[p][i-(i>v)]);}
 t|=1ull<<I[z];}return t;}
int main(int argc,char**argv){
 int fi=0;for(int i=0;i<128;i++)if(pc(i)==4){F[fi]=i;I[i]=fi++;}
 array<int,6>a; iota(a.begin(),a.end(),0);
 do{
 int j=P.size();P.push_back(a);
 for(int i=0;i<15;i++)pm6[j][i]=move6(1ull<<i,6,j);
 }while(next_permutation(a.begin(),a.end()));
 U dels[7];for(int i=0;i<7;i++)dels[i]=face(127^(1<<i));
 U checks[21];int h=0;for(int k=0;k<128;k++)if(pc(k)==5)checks[h++]=face(k);
 vector<int> base;
 for(int x=0;x<32768;x++){
 int m=x;for(int j=0;j<720;j++){
 int y=map6(x,j);if(y<m){go[x]=j;m=y;}
 if(y==x)aut[x].push_back(j);}
 canon[x]=m;
 if(m!=x)continue;
 bool ok=true;for(int i=0;i<6;i++)if((x&checks[i])==checks[i])ok=false;
 if(ok)base.push_back(x);
 }
 cerr<<base.size()<<" base classes"<<endl;
 vector<vector<U>>save(base.size());
 #pragma omp parallel for schedule(dynamic,1)
 for(int u=0;u<int(base.size());u++){
 int b=base[u];auto&bucket=save[u];
 vector<U>bad;
 for(int i=6;i<21;i++)if(((b^checks[i])&checks[i]&32767)==0)bad.push_back(checks[i]>>15);
 for(int x=0;x<(1<<20);x++){
 bool ok=true;for(U q:bad)if((x&q)==q){ok=false;break;}
 if(!ok)continue;
 U g=b|(U(x)<<15);
 int D[6];
 for(int i=0;i<6;i++){D[i]=pack_bits(g,dels[i]);if(canon[D[i]]<b){ok=false;break;}}
 if(!ok)continue;
 for(int v=6;v>=0&&ok;v--)if(v==6||canon[D[v]]==b){
 U y=(v==6?g:move6(g,v,go[D[v]]));
 for(int p:aut[b])if(move6(y,6,p)<g){ok=false;break;}
 }
 if(ok)bucket.push_back(g);
 }
 }
 long long n=0,freq[22]={},odd=0;
 ofstream os(argv[1],ios::binary);
 for(auto&r:save)for(U g:r){
 int c4=0,j=0;for(U f:checks){int y=pc(g&f);assert(y<5);c4+=y==4;j+=y&1;}
 freq[c4]++;odd+=!j;n++;
 os.write((char*)&g,8);
 }
 cerr<<"N="<<n<<" odd="<<odd<<"\n";for(int i=0;i<=21;i++)cerr<<i<<" "<<freq[i]<<"\n";
 assert(n==3908438&&odd==423);return 0;
}
