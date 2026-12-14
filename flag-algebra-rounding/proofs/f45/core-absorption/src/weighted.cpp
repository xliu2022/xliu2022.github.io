// Exact signed first-order mass sensitivity for the rooted inequalities.
// Inputs: template and orbit reps, independent root table, splitting numerator per orbit and coordinate.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using Mask=uint32_t;
using Int=int64_t;
using Vec=array<Int,27>;
int edgepos(int a,int b){return max(a,b)*(max(a,b)-1)/2+min(a,b);}
template<class F> void bits(Mask a,F f){while(a){int j=__builtin_ctz(a);f(j);a&=a-1;}}
struct Term{Mask mask,ones,canon;};
int main(int argc,char** argv){
    assert(argc==5);ifstream in(argv[1]),rows(argv[2]),split(argv[3]);int n,den;in>>n;split>>den;
    assert(n==27&&den>0&&den<=8192);Int K=16LL*den*den;
    array<string,27>B;array<Mask,27>adj{};for(int i=0;i<n;i++){in>>B[i];for(int j=0;j<n;j++)adj[i]|=int(B[i][j]=='1')<<j;}
    array<unsigned char,32768> F{};array<int,6> p={0,1,2,3,4,5};
    do{int m=0;for(auto [a,b]:array<pair<int,int>,6>{{{0,1},{0,2},{1,3},{2,3},{0,4},{1,5}}})m|=1<<edgepos(p[a],p[b]);F[m]=1;}
    while(next_permutation(p.begin(),p.end()));
    vector<Term> transversal;array<vector<Term>,27> doubled;array<Vec,27> standardGrad{};array<int,27> nStandard{};
    auto generate=[&](array<int,5> a,int dup){
        int base=0;for(int j=1;j<5;j++)for(int i=0;i<j;i++)base|=(B[a[i]][a[j]]=='1')<<edgepos(i,j);
        Mask allowed=0,all=0;for(auto i:a)all|=1u<<i;
        if(dup<0)for(int i=0;i<27;i++)if(!(all&(1u<<i))){
            int v=0;for(int j=0;j<5;j++)v|=(B[i][a[j]]=='1')<<j;
            if(F[base+(v<<10)]){allowed|=1u<<i;nStandard[i]++;for(int j:a)standardGrad[i][j]++;}
        }
        for(int s=0;s<32;s++){
            if((dup>=0&&(s&3)!=1)||!F[base+(s<<10)])continue;
            Mask mask=0,ones=0;for(int j=(dup<0?0:2);j<5;j++){mask|=1u<<a[j];ones|=unsigned((s>>j)&1)<<a[j];}
            (dup<0?transversal:doubled[dup]).push_back({mask,ones,allowed});
        }
    };
    for(int a=0;a<27;a++)for(int b=a+1;b<27;b++)for(int c=b+1;c<27;c++){
        for(int d=c+1;d<27;d++)for(int e=d+1;e<27;e++)generate({a,b,c,d,e},-1);
        for(int j=0;j<27;j++)if(j!=a&&j!=b&&j!=c)generate({j,j,a,b,c},j);
    }
    for(int i=0;i<27;i++)assert(nStandard[i]==5760&&doubled[i].size()==640);
    struct Row{Mask s;int dist,five;array<int,27> t,q,leaf;};
    vector<Row> inputs;for(int o=0;o<5486;o++){
        Row r;int weight,mult,mirror;Mask check;rows>>r.s>>weight>>mult>>r.dist>>r.five;split>>check;assert(check==r.s);
        for(int j=0;j<27;j++){rows>>mirror>>r.q[j]>>r.leaf[j];split>>r.t[j];assert(r.t[j]>=0&&r.t[j]<=den);}
        inputs.push_back(r);
    }assert(rows&&split);
    vector<array<Int,8>> output(inputs.size());
    #pragma omp parallel for schedule(dynamic,8)
    for(size_t o=0;o<inputs.size();o++){
        const Row &r=inputs[o];Mask s=r.s,near=0;
        for(int i=0;i<27;i++)if(__builtin_popcount((s^adj[i])&~(1u<<i))==r.dist)near|=1u<<i;
        assert(near);Vec rawGrad{},common{},chargedGrad{};
        int distinct=0;for(auto t:transversal)if((s&t.mask)==t.ones){
            distinct++;bits(t.mask,[&](int j){rawGrad[j]++;});bits(t.canon&near,[&](int i){common[i]++;});
        }
        assert(distinct==r.five);
        Int ch=0;int h1024=0;
        for(int j=0;j<27;j++){
            Int t2=1LL*r.t[j]*r.t[j];int qq=0;
            for(auto t:doubled[j])if((s&t.mask)==t.ones){
                qq++;bits(t.mask,[&](int k){chargedGrad[k]+=16*t2;});
            }
            assert(qq==r.q[j]);chargedGrad[j]+=32*t2*qq;
            Mask leaves=s&~(adj[j]|(1u<<j));
            assert(__builtin_popcount(leaves)==r.leaf[j]);bits(leaves,[&](int k){chargedGrad[k]+=t2;});
            chargedGrad[j]+=4*t2*r.leaf[j];ch+=t2*(16*qq+r.leaf[j]);
            Mask flip=s^(1u<<j),other=0;int best=27;
            for(int i=0;i<27;i++){
                int d=__builtin_popcount((flip^adj[i])&~(1u<<i));
                if(d<best){other=0;best=d;}if(d==best)other|=1u<<i;
            }
            auto scaled=[&](Mask choices){
                int count=0;bits(choices,[&](int i){if(i!=j&&((s^adj[i])&(1u<<j)))count++;});
                int len=__builtin_popcount(choices);return (1024*count+len-1)/len;
            };
            h1024+=max(scaled(near),scaled(other));
        }
        Int l1=0,absTerms=0;bits(near,[&](int i){
            Vec v{};for(int j=0;j<27;j++)v[j]=(standardGrad[i][j]-rawGrad[j])*K-chargedGrad[j];
            sort(v.begin(),v.end());Int norm=0;for(Int t:v)norm+=abs(t-v[13]);l1=max(l1,norm);
            absTerms=max(absTerms,(5760+distinct-2*common[i])*K+ch);
        });
        Int g=(5760-distinct)*K-ch;
        if(r.dist==0)assert(h1024==0&&g==0&&l1==0&&absTerms==0);
        output[o]={(Int)s,r.dist,h1024,g,l1,absTerms,ch,(Int)__builtin_popcount(near)};
    }
    ofstream f(argv[4]);for(auto a:output){for(auto v:a)f<<v<<' ';f<<'\n';}assert(f.good());
}
