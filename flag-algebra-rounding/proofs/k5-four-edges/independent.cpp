// Cross-check 3,908,438 seven-vertex types using all 5040 orders per type.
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
using Z=__int128_t;
using U=uint64_t;
using V=vector<int>;
using Mat=vector<vector<Z>>;
void test(bool x){if(!x)throw runtime_error("check failed");}
Z readz(){string s;cin>>s;test(!s.empty());Z x=0;for(char c:s)if(c!='-')x=x*10+c-'0';return s[0]=='-'?-x:x;}
string dec(Z u){return u<10?string(1,char(48+u)):dec(u/10)+char(48+u%10);}
Mat load(int n,int m){Mat M(n,vector<Z>(m));for(auto&r:M)for(auto&x:r)x=readz();return M;}
Mat conj(const Mat&Q,const Mat&A){
 int n=A.size(),m=Q.size();Mat tmp(n,vector<Z>(m)),res(n,vector<Z>(n));
 for(int i=0;i<n;i++)for(int j=0;j<m;j++)for(int l=0;l<m;l++)tmp[i][j]+=A[i][l]*Q[l][j];
 for(int i=0;i<n;i++)for(int j=0;j<=i;j++){Z s=0;for(int k=0;k<m;k++)s+=tmp[i][k]*A[j][k];res[i][j]=res[j][i]=s;}
 return res;}
int pc(U x){return __builtin_popcountll(x);}
V words(const V&p,int k){
 V m;int n=p.size();for(int h=(1<<n)-1;h>=0;h--)if(pc(h)==k){
 int t=0;for(int j=0;j<n;j++)if(h>>(n-1-j)&1)t|=1<<p[j];m.push_back(t);}
 return m;
}
Z Q1[2][2],Q3[32][32],Q5[3][1024][1024],D;
int types[32];
void prep(){
 Z d=readz();auto a=load(2,2),b=load(16,16),c=load(64,64),e=load(64,64),f=load(64,64);
 Z h=readz();auto r=load(32,16),s=load(1024,64);
 D=d*h*h;b=conj(b,r);f=conj(f,s);
 for(int i=0;i<2;i++)for(int j=0;j<2;j++)Q1[i][j]=a[i][j]*h*h;
 for(int i=0;i<32;i++)for(int j=0;j<32;j++)Q3[i][j]=b[i][j];
 fill(types,types+32,-1);types[0]=0;types[3]=1;types[15]=2;
 V root={0,1,2,3,4};
 auto ext=words(root,3),orig=words(root,4);
 for(int code:{0,3}){
 V ok;
 for(int m=0;m<1024;m++){
 bool legal=true;
 for(int x=0;x<5;x++){
 int cnt=0;
 for(int k=0;k<5;k++)cnt+=(code>>k&1)*!(orig[k]>>x&1);
 for(int k=0;k<10;k++)cnt+=(m>>k&1)*!(ext[k]>>x&1);
 if(cnt%2)legal=false;
 }
 if(legal)ok.push_back(m);
 }
 test(ok.size()==64);
 for(int i=0;i<64;i++)for(int j=0;j<64;j++)Q5[types[code]][ok[i]][ok[j]]=h*h*(code?10*e[i][j]:c[i][j]);
 }
 for(int i=0;i<1024;i++)for(int j=0;j<1024;j++)Q5[2][i][j]=5*f[i][j];
}
V F;
int pos(int m){return lower_bound(F.begin(),F.end(),m)-F.begin();}
U bits(const V& m){U s=0;for(int x:m)s|=1ull<<pos(x);return s;}
struct T {int f,g,p,q,x,y;U m1,m2,m3,m4;};
T perms[5040];
vector<vector<int>> maps;
map<V,int> mp;
int table(V m){
 V sorted=m;sort(sorted.begin(),sorted.end());V indexes;
 for(int x:m)indexes.push_back(lower_bound(sorted.begin(),sorted.end(),x)-sorted.begin());
 if(mp.count(indexes))return mp[indexes];
 int d=maps.size();mp[indexes]=d;
 V v(1<<m.size());for(int k=0;k<int(v.size());k++)
 for(int j=0;j<int(m.size());j++)v[k]|=((k>>indexes[j])&1)<<j;
 maps.push_back(v);return d;
}
void allperms(){
 for(int i=0;i<128;i++)if(pc(i)==4)F.push_back(i);
 V v={0,1,2,3,4,5,6};int u=0;
 do{
 T&b=perms[u++];V Z0=v;Z0.resize(5);
 V p=words(Z0,4),q=words({v[0],v[1],v[2],v[5],v[6]},4);
 b.p=table(p);b.q=table(q);b.m1=bits(p);b.m2=bits(q);
 b.f=pos(p[0]);b.g=pos((1<<v[0])|(1<<v[4])|(1<<v[5])|(1<<v[6]));
 V i=words(Z0,3),j=i;
 for(int&x:i)x|=1<<v[5];
 for(int&x:j)x|=1<<v[6];
 b.x=table(i);b.y=table(j);b.m3=bits(i);b.m4=bits(j);
 }while(next_permutation(v.begin(),v.end()));
 test(u==5040);
}
int main(int argc,char**argv){
 prep();allperms();vector<U> C;V P={0,1,2,3,4,5,6};
 for(int t:words(P,5)){V J;for(int i:P)if(t>>i&1)J.push_back(i);C.push_back(bits(words(J,4)));}
 ifstream is(argv[1],ios::binary);U h;vector<U>A;
 while(is.read((char*)&h,8))A.push_back(h);
 test(A.size()==3908438);
 Z mn=5040*D,mo=5040*D;int ties=0,odds=0;
 #pragma omp parallel for schedule(dynamic,2048) reduction(+:ties,odds)
 for(int i=0;i<int(A.size());i++){
    U g=A[i];int four=0,j=0;
    for(U m:C){int k=pc(m&g);test(k<5);four+=k==4;j+=k%2;}
    odds+=!j;
    Z z=5040*D/32*25-240*D*four;
    for(auto&t:perms){
       int a=maps[t.p][pack_bits(g,t.m1)],b=maps[t.q][pack_bits(g,t.m2)];
       z-=Q1[g>>t.f&1][g>>t.g&1]+Q3[a][b];
       int r=types[a];if(r<0)continue;
       int c=maps[t.x][pack_bits(g,t.m3)],d=maps[t.y][pack_bits(g,t.m4)];
       z-=Q5[r][c][d];
    }
    test(z>=0&&(!j||z>0));if(!z)ties++;
    #pragma omp critical
    {if(z)mn=min(mn,z);if(j)mo=min(mo,z);}
 }
 cout<<"Direct enumeration of all orders PASS. Odd classes "<<odds<<", equality "<<ties<<"\n";
 cout<<"Min positive slack "<<dec(mn)<<"/"<<dec(5040*D)<<"\n";
 cout<<"Min nonodd slack "<<dec(mo)<<"/"<<dec(5040*D)<<"\n";
 test(odds==423&&ties==10);
 test(10000*mn>5040*D && 100000*mo>29*5040*D);
}
