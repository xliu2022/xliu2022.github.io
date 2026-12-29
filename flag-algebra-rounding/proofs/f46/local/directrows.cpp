// Independent re-evaluation of the nearest-row data.  Uses the success bit
// table on all five-subsets instead of filtering the list of rooted hits.
#include <vector>
#include <array>
#include <numeric>
#include <algorithm>
#include <cassert>
#include <iostream>
#include <fstream>
#ifdef __BMI2__
#include <immintrin.h>
#endif
using namespace std;
int bits[28],adj[28],ok[32768];
int bit(int i,int j){return 1<<((max(i,j)*(max(i,j)-1))/2+min(i,j));}
struct Five{
    int label[5],mask,base,hits;
    bool success(int x)const{
#ifdef __BMI2__
        return ok[base+(_pext_u32(x,mask)<<10)];
#else
        int y=base;
        for(int k=0;k<5;k++)y+=(x>>label[k]&1)<<(10+k);
        return ok[y];
#endif
    }
};
struct Signed{
    long long h[28][28]{},g[28]{},n{};
    void add(const Five&t){
        ++n;
        for(int i:t.label){
            ++g[i];
            for(int j:t.label)if(i<j)++h[i][j];
        }
    }
};
int near(int x){
    int best=0,count=30;
    for(int i=0;i<28;i++){
        int d=0;
        for(int j=0;j<28;j++)if(i!=j)d+=((x^adj[i])>>j)&1;
        if(d<count){count=d;best=0;}
        if(d==count)best|=1<<i;
    }
    return best;
}
int freq(int mask,int x,int j){
    int both=0,size=0;
    for(int i=0;i<28;i++)if(mask>>i&1){
       size++;both+=(j!=i&&((x^adj[i])&(1<<j)));
    }
    int y=0;
    while(y*size<both*1024)y++;
    return y;
}
struct Charge{int j,mask,val,c,group,k;};
int main(int argc,char**argv){
    assert(argc==3);
    int idx=0;
    for(int j=1;j<8;j++)for(int i=0;i<j;i++)bits[idx++]=(1<<i)+(1<<j);
    for(int i=0;i<28;i++)for(int j=0;j<28;j++)if(__builtin_popcount(bits[i]&bits[j])==1)adj[i]+=1<<j;
    array<int,6>p{0,1,2,3,4,5};
    do{
        int x=bit(p[0],p[1])+bit(p[0],p[2])+bit(p[0],p[3])+bit(p[1],p[3])+bit(p[1],p[5])+bit(p[4],p[5]);
        ok[x]=1;
    }while(next_permutation(p.begin(),p.end()));
    Signed ideal[28];
    vector<Five> table;
    for(int a=0;a<24;a++)for(int b=a+1;b<25;b++)for(int c=b+1;c<26;c++)for(int d=c+1;d<27;d++)for(int e=d+1;e<28;e++){
        Five t{{a,b,c,d,e},0,0,0};
        for(int i=0;i<5;i++){
            t.mask+=1<<t.label[i];
            for(int j=0;j<i;j++)if(adj[t.label[i]]>>t.label[j]&1)t.base+=bit(i,j);
        }
        for(int j=0;j<28;j++)if(!(t.mask>>j&1)&&t.success(adj[j])){t.hits+=1<<j;ideal[j].add(t);}
        table.push_back(t);
    }
    assert(table.size()==98280);
    for(auto&t:ideal)assert(t.n==8640);
    ifstream ch(argv[1]);vector<Charge> costs;Charge r;
    while(ch>>r.j>>r.mask>>r.val>>r.c>>r.group>>r.k)if(r.j>=0)costs.push_back(r);
    assert(costs.size()==61320);
    const int len=7+3*28+28*89;
    ifstream bin(argv[2],ios::binary);
    vector<array<int,len>>data(12346);
    bin.read((char*)data.data(),len*12346*4);assert(bin&&bin.peek()==EOF);
    #pragma omp parallel for schedule(dynamic,8)
    for(int u=0;u<12346;u++){
        auto&x=data[u];
        int code=x[0],labels=near(code),cost[28][5]{};
        Signed real;
        int sym[28]{};
        for(auto&t:table){
            bool good=t.success(code);
            if(good)real.add(t);
            int diff=(good?~t.hits:t.hits)&labels;
            while(diff){sym[__builtin_ctz(diff)]++;diff&=diff-1;}
        }
        long long g0=0,c0=0;
        int dist=0;
        for(int j=0;j<28;j++){
            assert(x[33+j]==max(freq(labels,code,j),freq(near(code^(1<<j)),code,j)));
            if(!(labels>>j&1))continue;
            assert(x[1]==__builtin_popcount((adj[j]^code)&~(1<<j)));
            dist=max(dist,sym[j]);
            long long g=0,c=0;
            for(int i=0;i<28;i++)for(int k=i+1;k<28;k++){
                long long t=ideal[j].g[i]-real.g[i]-ideal[j].g[k]+real.g[k];
                long long h=ideal[j].h[i][k]-real.h[i][k];
                g+=t*t;c+=h*h;
            }
            g0=max(g0,g);c0=max(c0,c);
        }
        if(!(dist==x[4]&&real.n==x[2]&&g0==x[61]&&c0==x[62]))cerr<<u<<" dist "<<dist<<" "<<x[4]<<" cnt "<<real.n<<" "<<x[2]<<" g "<<g0<<" "<<x[61]<<" c "<<c0<<" "<<x[62]<<endl;
        assert(dist==x[4]&&real.n==x[2]&&g0==x[61]&&c0==x[62]);
        for(auto const&t:costs)if((code&t.mask)==t.val){
            int j=t.j,k=t.k,slot=t.group;
            if(slot==2)slot=(t.c==24?2:t.c==12?3:4);
            int a=1;
            if(k>=0){
                bool ej=true,ek=true;
                for(int b=0;b<28;b++)if(b!=j&&b!=k){
                    ej&=!((code^adj[j])>>b&1);ek&=!((code^adj[k])>>b&1);
                }
                assert(!ej||!ek);
                a+=int(ek)-int(ej);
            }
            cost[j][slot]+=a*t.c;
        }
        for(int j=0;j<28;j++)for(int h=0;h<5;h++)assert(cost[j][h]==x[91+5*j+h]);
    }
    cout<<"Checked the 98280 five-subsets for each of 12346 root orbits."<<endl;
}
