// Independent integer test for the seven-vertex partition inequality.
// Input: Gram factors only. Enumeration, classifications and the root
// observable are recomputed here. Compile with assertions enabled.
#ifdef NDEBUG
#error Assertions are required
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#if defined(__BMI2__)
#include <immintrin.h>
#endif
using namespace std;
using Int=__int128_t;
using Word=uint64_t;
using Vec=vector<int>;
constexpr Int U=1000000000LL, Q=U*U, D=5040*Q, bound=(D/1000000)*349324;
constexpr Word ALL=(1ULL<<35)-1;
int size_of(int s){return __builtin_popcount(unsigned(s));}
int choose2(int a){return a*(a-1)/2;}
int choose3(int a){return a*(a-1)*(a-2)/6;}
string dec(Int h){
    if(h<0)return "-"+dec(-h);
    string a;
    do{a=char('0'+h%10)+a;h/=10;}while(h);
    return a;
}
Word arc[7][7][7],inside[128];
int selectbits(Word w,Word positions){
#ifdef __BMI2__
 return int(_pext_u64(w,positions));
#else
 int s=0,j=0;
 while(positions){
    auto b=positions&-positions;
    if(w&b)s|=1<<j;
    ++j;positions^=b;
 }
 return s;
#endif
}
Vec vertices(int s){
    Vec v;
    for(int i=0;i<7;i++)if(s>>i&1)v.push_back(i);
    return v;
}
void setup(){
 int j=0;
 for(int z=0;z<7;z++)for(int y=0;y<z;y++)for(int x=0;x<y;x++){
    int r[3]={x,y,z};
    do{arc[r[0]][r[1]][r[2]]=Word(1)<<j;}while(next_permutation(r,r+3));
    for(int s=0;s<128;s++)if((s>>z&1)&&(s>>y&1)&&(s>>x&1))inside[s]|=Word(1)<<j;
    j++;
 }
 assert(j==35);
}
Word rename(Word g,const Vec&p){
    Word r=0;
    for(int k=0;k<int(p.size());k++)for(int j=0;j<k;j++)for(int i=0;i<j;i++)
        if(g&arc[p[i]][p[j]][p[k]])r|=arc[i][j][k];
    return r;
}
struct Gram{
 int n=0;
 vector<Int> z;
 Int operator()(int a,int b)const{assert(a>=0&&a<n&&b>=0&&b<n);return z[a*n+b];}
 void read(istream&f,int k,int d){
    int idx;f>>idx>>n;assert(f&&idx==k&&n==d);
    vector<long long> a(n*n);z.resize(n*n);
    for(auto &x:a){f>>x;assert(f&&x>-4*U&&x<4*U);}
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)for(int r=0;r<n;r++)
        z[i*n+j]+=Int(a[i*n+r])*a[j*n+r];
 }
};
Gram G[44];
void readfile(const char*path){
 ifstream f(path);int h,c;f>>h>>c;assert(f&&h==U&&c==44);
 for(int i=0;i<c;i++)G[i].read(f,i,i==0?2:i==1?12:i<7?64:i==7?8:i<10?74:11);
 string a;assert(!(f>>a));
}
bool target[1024];
int cls[1024],flag3[32][1024],flag1[4][16];
void patterns(){
    // All ways of choosing the book pair.
    for(int x=0;x<5;x++)for(int y=0;y<x;y++){
        int s=31^(1<<x)^(1<<y);
        Word w=inside[s];
        for(int j:vertices(s))w|=arc[j][x][y];
        target[w]=true;
    }
    assert(count(target,target+1024,true)==10);
    // Number 5-types by their lexicographically smallest integer.
    int id=0;fill(cls,cls+1024,-1);
    for(int g=0;g<1024;g++)if(cls[g]<0){
        auto p=vertices(31);
        do{cls[rename(g,p)]=id;}while(next_permutation(p.begin(),p.end()));id++;
    }
    assert(id==34);
    // A 3+2 flag on a 5-vertex set is encoded without the internal root bit.
    for(int t=0;t<32;t++)if(size_of(t)==3){
        Vec rep;
        for(int g=0;g<1024;g++){
            auto r=vertices(t),s=vertices(31^t);int code=1024;
            do{
                do{
                    Vec p=r;p.insert(p.end(),s.begin(),s.end());
                    code=min(code,int(rename(g,p))&1022);
                }while(next_permutation(s.begin(),s.end()));
            }while(next_permutation(r.begin(),r.end()));
            flag3[t][g]=code;rep.push_back(code);
        }
        sort(rep.begin(),rep.end());rep.erase(unique(rep.begin(),rep.end()),rep.end());assert(rep.size()==74);
        for(int& m:flag3[t])m=int(lower_bound(rep.begin(),rep.end(),m)-rep.begin());
    }
    for(int v=0;v<4;v++)for(int g=0;g<16;g++){
        auto s=inside[15^(1<<v)];flag1[v][g]=size_of(g)+3*bool(g&s);
    }
}
// Per deletion (one seventh of the six-vertex contribution), scaled by D.
vector<int> rep,owner;
vector<Int> six;
Int score6(int g){
    Int h=0;auto p=vertices(63);
    do{
        auto bit=[&](int i,int j,int k){return int(bool(g&arc[p[i]][p[j]][p[k]]));};
        int left=bit(0,1,2),right=bit(3,4,5);
        h+=G[0](left,right);
        auto r=[&](int a,int b){return bit(0,1,a)+bit(0,1,b)+3*bit(0,a,b)+6*bit(1,a,b);};
        h+=G[1](r(2,3),r(4,5));
        int root=left+2*bit(0,1,3)+4*bit(0,2,3)+8*bit(1,2,3);
        if((root&(root+1))==0){
            auto ext=[&](int v){
                int w=0;for(int b=3;b>=0;b--)for(int a=b-1;a>=0;a--)w=2*w+bit(a,b,v);
                return w;
            };
            int k=size_of(root),multiplicity[]={1,4,6,4,1};
            h+=multiplicity[k]*G[2+k](ext(4),ext(5));
        }
        if(target[selectbits(g,inside[63^(1<<p[5])])])h+=Q;
    }while(next_permutation(p.begin(),p.end()));
    return h;
}
void enumerate6(){
 owner.assign(1<<20,-1);
 for(int g=0;g<(1<<20);g++)if(owner[g]==-1){
    auto p=vertices(63);
    do{
        auto h=rename(g,p);assert(h>=unsigned(g));
        owner[h]=int(rep.size());
    }while(next_permutation(p.begin(),p.end()));
    rep.push_back(g);six.push_back(score6(g));
 }
 assert(rep.size()==2136);
}
// Given 4 trials, 12 times an unbiased estimator of each monomial.
Int gate[5][5][5];
void prepare_gate(){
    static_assert(Q%500000000000LL==0);
    for(int a=0;a<=4;a++)for(int b=0;a+b<=4;b++)for(int bad=0;bad<=4;bad++){
        Int m=a+b,t1=3*m,t2=2*choose2(m),t3=3*choose3(m),t4=12*(m==4);
        // 12*10^11 times tau(tau-399/1000)^2(99957/100000-tau)
        Int v=399*399*99957LL*t1-(399LL*399*100000+2LL*399*99957*1000)*t2
              +(99957LL*1000000+798LL*100000000)*t3-100000000000LL*t4;
        // add 17/10*(alpha-40667/10^5*tau)^2, then 11/5 times the error
        v+=17*(Int(2*choose2(a))*10000000000LL-2LL*40667*100000*a*(m-1)+40667LL*40667*t2);
        v+=Int(3*bad)*11*20000000000LL;
        // D*(23/20)/105 divided by 12*10^11
        gate[a][b][bad]=(Q/500000000000LL)*23*v;
    }
}
struct Split{int l,r,a,b;Word root;};
struct Plan{
    int T,point[4];
    Word root,mask[3][4],other[4];
};
vector<Split> one,three;
vector<Plan> seed;
int loc[128];
vector<int> fours,fives;
void prepare7(){
    for(int t=0;t<128;t++){
        if(size_of(t)==4){loc[t]=int(fours.size());fours.push_back(t);}
        if(size_of(t)==5){loc[t]=int(fives.size());fives.push_back(t);}
    }
    for(int t=0;t<128;t++)if(size_of(t)==1||size_of(t)==3){
        int v=127^t;
        for(int l=0;l<128;l++)if((l&v)==l&&size_of(l)*2==size_of(v)&&l<(v^l)){
            int a=l|t,b=127^l;
            if(size_of(t)==1){
                int w=t-1;one.push_back({loc[a],loc[b],size_of(a&w),size_of(b&w),0});
            }else three.push_back({loc[a],loc[b],selectbits(t,a),selectbits(t,b),inside[t]});
        }
        if(size_of(t)!=3)continue;
        Plan L{};L.T=t;L.root=inside[t];auto r=vertices(t),o=vertices(v);
        for(int j=0;j<4;j++){
            L.point[j]=o[j];L.other[j]=inside[v^(1<<o[j])];
            for(int i=0;i<3;i++)L.mask[i][j]=inside[(t^(1<<r[i]))|(1<<o[j])];
        }
        seed.push_back(L);
    }
    assert(seed.size()==35&&one.size()==70&&three.size()==105);
}
Int observable(Word g){
    Int sum=0;
    for(auto& s:seed)if(!(s.root&g)){
        int code[4];
        for(int j=0;j<4;j++)
            code[j]=int(bool(g&s.mask[0][j]))+2*bool(g&s.mask[1][j])+4*bool(g&s.mask[2][j]);
        for(int i=0;i<3;i++){
            int a=0,b=0,bad=0;
            for(int j=0;j<4;j++){a+=(code[j]==(7^(1<<i)));b+=(code[j]==(1<<i));}
            if(a+b<3){sum+=gate[a][b][0];continue;}
            for(int j=0;j<4;j++){
                int ra=a-(code[j]==(7^(1<<i))),rb=b-(code[j]==(1<<i));
                if(ra+rb==3&&rb>0&&bool(g&s.other[j])!=bool(rb%2))bad++;
            }
            sum+=gate[a][b][bad];
        }
    }
    return sum;
}
Int check7(Word g,const array<int,7>&d){
    Int total=observable(g);
    int f[35],h[21];
    for(int j=0;j<7;j++)total+=six[d[j]];
    for(int j=0;j<35;j++)f[j]=selectbits(g,inside[fours[j]]);
    for(int j=0;j<21;j++)h[j]=selectbits(g,inside[fives[j]]);
    for(auto&s:one)total+=72*G[7](flag1[s.a][f[s.l]],flag1[s.b][f[s.r]]);
    for(auto&s:three)total+=48*G[8+bool(s.root&g)](flag3[s.a][h[s.l]],flag3[s.b][h[s.r]]);
    for(int j=0;j<21;j++){
        int t=fives[j],v=127^t;
        int a=__builtin_ctz(v),b=__builtin_ctz(v^(1<<a));
        int u=size_of(h[j]);
        int l=size_of(rep[d[a]])-u,r=size_of(rep[d[b]])-u;
        total+=240*G[10+cls[h[j]]](l,r);
    }
    return total;
}
int main(int argc,char**argv){
    assert(argc==2);
    setup();readfile(argv[1]);patterns();enumerate6();prepare_gate();prepare7();
    long long visits=0;Int high=-D*1000000;Word example=0;
    // Every class has a labelling with smallest six-vertex deletion at the bottom.
    // Keep every tie. Canonicalizing the seven-vertex extension is unnecessary.
    #pragma omp parallel
    {
        long long n=0;Int peak=-D*1000000;Word witness=0;
        #pragma omp for schedule(dynamic,2)
        for(int r=0;r<int(rep.size());r++){
            for(int a=0;a<(1<<15);a++){
                Word g=(Word(a)<<20)+rep[r];
                array<int,7> d;d[6]=r;bool ok=true;
                for(int i=0;i<6;i++){
                   d[i]=owner[selectbits(g,inside[127^(1<<i)])];
                   if(d[i]<r){ok=false;break;}
                }
                if(!ok)continue;
                ++n;auto v=check7(g,d);
                if(v>peak){peak=v;witness=g;}
            }
        }
        #pragma omp critical
        {visits+=n;if(peak>high){high=peak;example=witness;}}
    }
    cout<<"visits "<<visits<<" including ties, maximum "<<dec(high)<<" / "<<dec(D)<<" at "<<example
        <<" margin numerator "<<dec(bound-high)<<endl;
    assert(visits>=7013320&&high<bound);
    cout<<"PASS all 7-vertex 3-graphs, 44 integer Gram factors, upper 349324/1000000 for the penalized objective"<<endl;
}
