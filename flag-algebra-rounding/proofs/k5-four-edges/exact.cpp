// Integer proof for the entire K5^4-free class. Requires GCC or Clang with int128.
// Independent of the seven-host catalogue. Duplicate hosts are harmless.
#include <bits/stdc++.h>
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
using I=__int128;
using U=uint64_t;
using V=vector<int>;
using Mat=vector<vector<I>>;
void check(bool ok){if(!ok)throw runtime_error("invalid");}
I ab(I x){check(x>-(I(1)<<126)-(I(1)<<125));return x<0?-x:x;}
I add(I a,I b){I c;check(!__builtin_add_overflow(a,b,&c));return c;}
I mul(I a,I b){I c;check(!__builtin_mul_overflow(a,b,&c));return c;}
I readint(){
 string s;check(bool(cin>>s)&&!s.empty());int k=s[0]=='-';I v=0;
 for(int i=k;i<(int)s.size();i++){check(isdigit(s[i]));v=add(mul(v,10),s[i]-48);}
 return k?-v:v;
}
string str(I n){if(n<0)return "-"+str(-n);if(n<10)return string(1,char(48+n));return str(n/10)+char(48+n%10);}
int pc(U a){return __builtin_popcountll(a);}
V sets(int n,int r){
 V v;for(int i=0;i<(1<<n);i++)if(pc(i)==r)v.push_back(i);return v;
}
int movebit(int x,const V&p){int v=0;
 while(x){int j=__builtin_ctz(x);x&=x-1;v|=1<<p[j];}return v;}
V lexsub(int n,int r){
 V v=sets(n,r);
 auto cmp=[](int a,int b){int t=(a^b)&-(a^b);return (a&t)>(b&t);};
 sort(v.begin(),v.end(),cmp);return v;
}
V transform(int n,int r,const V&p){
 // Lex word from colex word on root tuple p.
 V F=sets(n,r),L=lexsub(n,r);int w=F.size();V P;
 for(int t:L)P.push_back(lower_bound(F.begin(),F.end(),movebit(t,p))-F.begin());
 V T(1<<w);for(int x=0;x<(1<<w);x++)for(int i=0;i<w;i++)T[x]|=((x>>P[i])&1)<<i;
 return T;
}
Mat readmat(int n,int m){Mat T(n,vector<I>(m));for(auto&r:T)for(I&x:r)x=readint();return T;}
Mat gram(Mat&Q,Mat&A){
 int n=A.size(),m=Q.size();Mat H(n,vector<I>(m)),B(n,vector<I>(n));
 for(int i=0;i<n;i++)for(int j=0;j<m;j++)if(A[i][j])for(int k=0;k<m;k++)H[i][k]=add(H[i][k],mul(A[i][j],Q[j][k]));
 for(int i=0;i<n;i++)for(int j=0;j<m;j++)if(H[i][j])for(int k=0;k<n;k++)B[i][k]=add(B[i][k],mul(H[i][j],A[k][j]));
 return B;
}
V valid(int a){
 V ap=lexsub(5,4);for(int u:lexsub(5,3))ap.push_back(u|32);
 V C;for(int y:sets(6,5)){int v=0;for(int i=0;i<15;i++)if(!(ap[i]&~y))v|=1<<i;C.push_back(v);}
 V S;for(int z=0;z<1024;z++){int bad=0;for(int m:C)bad|=pc(m&(a|(z<<5)))&1;if(!bad)S.push_back(z);}
 check(S.size()==64);return S;
}
I R1[4],R3[32][32],R5[32][1024][1024],D,L;
void tables(){
 // PSD of all five Q blocks is checked separately in the Python verifier.
 I d=readint();check(d>0);
 Mat Q1=readmat(2,2),Q3=readmat(16,16),Q50=readmat(64,64),Q52=readmat(64,64),Q54=readmat(64,64);
 I h=readint();check(h>0);D=mul(d,mul(h,h));check(D%4==0);L=mul(7875,D/4);
 Mat A=readmat(32,16),B=readmat(1024,64);
 auto G3=gram(Q3,A),G5=gram(Q54,B);
 for(int i=0;i<4;i++)R1[i]=mul(mul(36,h*h),Q1[i/2][i%2]);
 V p={0,1,2},id={0,1,2,3,4};
 do{
    for(int i=0;i<=1;i++)for(int j=0;j<=1;j++){
        V a=p,b=p;a.push_back(3+i);a.push_back(4-i);b.push_back(3+j);b.push_back(4-j);
        V x=transform(5,4,a),y=transform(5,4,b);
        for(int u=0;u<32;u++)for(int v=0;v<32;v++)R3[u][v]=add(R3[u][v],G3[x[u]][y[v]]);
    }
 }while(next_permutation(p.begin(),p.end()));
 V S0=valid(0),S2=valid(3);
 do{
    V x=transform(5,4,id),y=transform(5,3,id),z(1024);
    for(int u=0;u<1024;u++)z[y[u]]=u;
    for(int r=0;r<32;r++)if(x[r]==15){
        for(int u=0;u<1024;u++)for(int v=0;v<1024;v++)R5[r][u][v]=add(R5[r][u][v],mul(5,G5[y[u]][y[v]]));
    }else if(x[r]==0||x[r]==3){
        const V&T=x[r]?S2:S0;const Mat&Q=x[r]?Q52:Q50;
        I fac=mul(x[r]?10:1,h*h);
        for(int u=0;u<64;u++)for(int v=0;v<64;v++){
           I&dst=R5[r][z[T[u]]][z[T[v]]];dst=add(dst,mul(fac,Q[u][v]));}
    }
 }while(next_permutation(id.begin(),id.end()));
 I m=0,n=0,o=0;
 for(I u:R1)m=max(m,ab(u));
 for(auto&r:R3)for(I u:r)n=max(n,ab(u));
 for(auto&t:R5)for(auto&r:t)for(I u:r)o=max(o,ab(u));
 // Every running sum and the final slack now fit in signed 128 bits.
 I maxabs=add(L,add(mul(70,m),add(mul(105,n),mul(21,add(o,mul(120,D))))));
 cout<<"D "<<str(D)<<" bound on absolute running sums "<<str(maxabs)<<endl;
}
V F=sets(7,4);
U fm(int s){U m=0;for(int i=0;i<35;i++)if(!(F[i]&~s))m|=1ull<<i;return m;}
int rank4(int t){return lower_bound(F.begin(),F.end(),t)-F.begin();}
int T[6][32768];U remv[7];
vector<pair<U,U>> singles;
struct Three {U l,r; int x[32],y[32];};
Three triple[105];
void hostmaps(){
 for(int i=0;i<7;i++)remv[i]=fm(127^(1<<i));
 for(int i=0;i<6;i++)for(int x=0;x<32768;x++){
    U q=fm(63^(1<<i));T[i][x]=pack_bits(x,q)|(pack_bits(x,q^32767)<<5);}
 for(int i:sets(7,1))for(int a:sets(7,3))if(!(a&i)&&a<(127^i^a))singles.push_back({fm(i|a),fm(127^a)});
 int index=0;
 for(int r:sets(7,3))for(int a:sets(7,2))if(!(a&r)&&a<(127^a^r)){
    int b=127^a^r;Three&z=triple[index++];
    for(int t:{a,b}){
        V p;for(int e:{r,t})for(int i=0;i<7;i++)if((e>>i)&1)p.push_back(i);
        U m=fm(r|t);(t==a?z.l:z.r)=m;
        for(int x=0;x<32;x++){
            U g=deposit_bits(x,m);int h=0,k=0;
            for(int u:sets(5,4))h|=((g>>rank4(movebit(u,p)))&1)<<(k++);
            (t==a?z.x:z.y)[x]=h;
        }
    }
 }
 check(index==105&&singles.size()==70);
}
I slack(U g,int*y,bool&odd,int&f4){
 I z=L;odd=true;f4=0;
 for(int i=0;i<7;i++)for(int j=0;j<i;j++){
    int a=T[j][y[i]],b=T[i-1][y[j]];
    int k=pc(a&31);if(k&1)odd=false;f4+=k==4;
    z-=R5[a&31][a>>5][b>>5];
 }
 z-=120*D*f4;
 for(auto [s,t]:singles)z-=R1[2*!!(s&g)+!!(t&g)];
 for(const auto&c:triple)z-=R3[c.x[pack_bits(g,c.l)]][c.y[pack_bits(g,c.r)]];
 return z;
}
int main(){
 tables();hostmaps();
 V base;vector<bool>seen(32768);V p={0,1,2,3,4,5};
 for(int b=0;b<32768;b++)if(!seen[b]){
    bool ok=true;for(int t:sets(6,5))if((b&fm(t))==fm(t))ok=false;
    if(!ok)continue;
    base.push_back(b);
    do{
      int z=0;for(int i=0;i<15;i++)if((b>>i)&1)z|=1<<rank4(movebit(F[i],p));
      seen[z]=true;
    }while(next_permutation(p.begin(),p.end()));
 }
 check(base.size()==122);
 long long checked=0,ties=0,nonodd=0;
 I mn=L,mno=L;
 #pragma omp parallel for schedule(dynamic,1) reduction(+:checked,ties,nonodd)
 for(int i=0;i<int(base.size());i++){
   int b=base[i];V bad;
   for(int x:sets(6,4))if(b&fm(x))bad.push_back(fm(x|64)>>15);
   I a=L,c=L;
   for(int k=0;k<(1<<20);k++){
      bool ok=true;for(int t:bad)if((k&t)==t){ok=false;break;}if(!ok)continue;
      U g=b|(U(k)<<15);
      int y[7];y[6]=b;
      // Root 6 has minimum degree. Every graph admits such a root.
      for(int i=0;i<6;i++){y[i]=pack_bits(g,remv[i]);if(pc(y[i])>pc(b)){ok=false;break;}}
      if(!ok)continue;
      checked++;bool odd;int f4;
      I v=slack(g,y,odd,f4);
      if(v<0 || (!odd&&!v)){cerr<<"failed "<<g<<" "<<str(v)<<"\n";abort();}
      if(!v)ties++;else a=min(a,v);
      if(!odd){nonodd++;c=min(c,v);}
   }
   #pragma omp critical
   {mn=min(mn,a);mno=min(mno,c);}
 }
 cout<<"Checked "<<checked<<" (including repeats), nonodd "<<nonodd<<", ties "<<ties<<endl;
 cout<<"Overall positive slack "<<str(mn)<<"/"<<str(2520*D)<<endl;
 cout<<"Nonodd positive slack "<<str(mno)<<"/"<<str(2520*D)<<endl;
 check(checked>3908438 && mno>0 && ties>0);
 check(10000*mn>2520*D && 100000*mno>29*2520*D);cout<<"PASS 25/32"<<endl;
}
