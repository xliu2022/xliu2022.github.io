// Independent verification by subset lookup. Bits of a six-graph use lexicographic
// pair order here; the transition checker reads the signed table only to compare it.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#ifdef __BMI2__
#include <immintrin.h>
#endif
using namespace std;
using M=uint32_t; using I=int64_t; using V=array<I,27>;
int card(M m){return __builtin_popcount(m);}
template<class Func> void visit(M m,Func f){while(m){f(__builtin_ctz(m));m&=m-1;}}
int project(M m,M set){
#ifdef __BMI2__
    return _pext_u32(m,set);
#else
    int code=0,pos=0;visit(set,[&](int v){code+=((m>>v)&1)<<pos++;});return code;
#endif
}
struct Slice {M cells,accept,types;int repeated;};
int main(int argc,char**argv){
    assert(argc==4);ifstream base(argv[1]),splits(argv[2]),expected(argv[3]);int n,den;base>>n;splits>>den;assert(n==27&&den==4096);
    I K=16LL*den*den;array<string,27>b;array<M,27> row{};
    for(int i=0;i<27;i++){base>>b[i];for(int j=0;j<27;j++)if(b[i][j]=='1')row[i]|=1u<<j;}
    // Build F as a cycle on 0..3, with leaves at 0 and 1.
    array<int,6> f={0,1,2,3,4,5};array<unsigned char,32768> yes{};
    int pos[6][6]={},z=0;
    for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)pos[i][j]=pos[j][i]=z++;
    do{int mask=0;for(int i=0;i<4;i++)mask|=1<<pos[f[i]][f[(i+1)%4]];
       yes[mask|(1<<pos[f[0]][f[4]])|(1<<pos[f[1]][f[5]])]=1;
    }while(next_permutation(f.begin(),f.end()));
    vector<Slice> cases;array<V,27> canonical{};array<int,27> total{};
    auto add=[&](array<int,5> vertices,int dup){
        M cells=0,all=0;for(int i:vertices)all|=1u<<i;
        cells=dup<0?all:all^(1u<<dup);int core=0;
        for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)if(b[vertices[i]][vertices[j]]=='1')core|=1<<pos[i][j];
        M accept=0,types=0;
        for(int m=0;m<(1<<card(cells));m++){
            int mask=core;for(int j=0;j<5;j++){
                int v=vertices[j];bool edge=v==dup?j==0:bool(m&(1<<card(cells&((1u<<v)-1))));
                if(edge)mask|=1<<pos[5][j];
            }
            if(yes[mask])accept|=1u<<m;
        }
        if(!accept)return;
        if(dup<0)for(int u=0;u<27;u++)if(!(cells&(1u<<u))&&((accept>>project(row[u],cells))&1)){
            types|=1u<<u;total[u]++;visit(cells,[&](int j){canonical[u][j]++;});
        }
        cases.push_back({cells,accept,types,dup});
    };
    // Generate subsets in colex order, adding repeated and distinct cases separately.
    for(int e=4;e<27;e++)for(int d=3;d<e;d++)for(int c=2;c<d;c++)
      for(int b=1;b<c;b++)for(int a=0;a<b;a++)add({a,b,c,d,e},-1);
    for(int u=0;u<27;u++)for(int c=2;c<27;c++)for(int b=1;b<c;b++)for(int a=0;a<b;a++)
      if(u!=a&&u!=b&&u!=c)add({u,u,a,b,c},u);
    for(int cnt:total)assert(cnt==5760);
    vector<array<I,8>> refs(5486);vector<array<int,27>> split(5486);
    for(int o=0;o<5486;o++){for(I &v:refs[o])expected>>v;I mask;splits>>mask;assert(mask==refs[o][0]);for(int &t:split[o])splits>>t;}
    assert(splits&&expected);
    auto closest=[&](M s){
        M choices=0;int best=28;
        for(int i=0;i<27;i++){
            int k=min(card(s^row[i]),card(s^(row[i]|(1u<<i))));
            if(k<best){best=k;choices=0;}if(k==best)choices|=1u<<i;
        }
        return pair<int,M>{best,choices};
    };
    #pragma omp parallel for schedule(dynamic,16)
    for(int o=0;o<5486;o++){
        auto ref=refs[o];M s=ref[0];auto [d,labels]=closest(s);
        I positive=0,extras=0,h=0;V sums{},intersect{};
        for(auto t:cases)if((t.accept>>project(s,t.cells))&1){
            if(t.repeated<0){
                positive+=K;visit(t.cells,[&](int i){sums[i]+=K;});visit(t.types&labels,[&](int i){intersect[i]+=K;});
            }else{
                auto j=t.repeated;I cost=16LL*split[o][j]*split[o][j];extras+=cost;
                visit(t.cells,[&](int i){sums[i]+=cost;});sums[j]+=2*cost;
            }
        }
        for(int j=0;j<27;j++){
            I cost=1LL*split[o][j]*split[o][j];
            for(int v=0;v<27;v++)if(v!=j&&b[j][v]=='0'&&(s&(1u<<v))){
                extras+=cost;sums[j]+=4*cost;sums[v]+=cost;
            }
            M opposite=0;for(int i=0;i<27;i++)if(i!=j&&((s^row[i])&(1u<<j)))opposite|=1u<<i;
            auto weight=[&](M m){return (1024*card(m&opposite)+card(m)-1)/card(m);};
            h+=max(weight(labels),weight(closest(s^(1u<<j)).second));
        }
        I l1=0,abs_terms=0;visit(labels,[&](int i){
            V gradient;for(int j=0;j<27;j++)gradient[j]=K*canonical[i][j]-sums[j];
            V copy=gradient;nth_element(copy.begin(),copy.begin()+13,copy.end());
            I norm=0;for(I g:gradient)norm+=abs(g-copy[13]);l1=max(l1,norm);
            abs_terms=max(abs_terms,5760*K+positive+extras-2*intersect[i]);
        });
        array<I,8> found{(I)s,d,h,5760*K-positive-extras,l1,abs_terms,extras,card(labels)};
        assert(found==ref);
    }
    cout<<"PASS: independent six-graph encoding, all coefficients and sensitivity bounds on 5486 orbits.\n";
}
