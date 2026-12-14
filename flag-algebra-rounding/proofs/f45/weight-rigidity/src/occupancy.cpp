// Exact color-occupancy coefficients for six sampled vertices. Input is sorted by part label.
// The distance transform charges a unit for each altered cross-pair and zero for a within-pair.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>
using namespace std;
constexpr int masks=1<<15;
using Cost=array<unsigned char,masks>;

int main(int argc,char** argv) {
    assert(argc==4 || argc==5);
    ifstream templ(argv[1]), data(argv[2],ios::binary);
    int n;templ>>n;assert(n==27);
    array<string,27> B;for(auto& row:B)templ>>row;
    Cost family{};data.read(reinterpret_cast<char*>(family.data()),masks);assert(data);
    array<bool,masks> target{};
    array<int,6> p{0,1,2,3,4,5};
    const array<pair<int,int>,6> edges{{{0,1},{0,2},{1,3},{2,3},{0,4},{1,5}}};
    do {
        int code=0;
        for(auto [i,j]:edges){int a=min(p[i],p[j]),b=max(p[i],p[j]);code|=1<<(b*(b-1)/2+a);}
        target[code]=true;
    } while(next_permutation(p.begin(),p.end()));
    assert(count(target.begin(),target.end(),true)==360);
    vector<array<Cost,3>> distance(32);
    for(int sep=0;sep<32;sep++) {
        array<int,6> block{};for(int i=1;i<6;i++) block[i]=block[i-1]+((sep>>(i-1))&1);
        for(int c=0;c<masks;c++) {
            bool f=target[c],q=family[c]&2;assert(!(f&&q));
            distance[sep][0][c]=f?0:16;distance[sep][1][c]=q?0:16;
            distance[sep][2][c]=(f||q)?16:0;
        }
        for(int j=1;j<6;j++)for(int i=0;i<j;i++) {
            int step=1<<(j*(j-1)/2+i), cost=block[i]!=block[j];
            for(auto& d:distance[sep]) for(int start=0;start<masks;start+=2*step)
                for(int l=start;l<start+step;l++) {
                    int a=d[l],b=d[l+step];
                    d[l]=min(a,b+cost);d[l+step]=min(b,a+cost);
                }
        }
    }
    // key: multiplicity of label 0 and of its ten neighbors; three costs; all in one part.
    map<array<int,6>,array<int64_t,2>> table;
    array<int,6> labels{};array<int,7> factorial{1,1,2,6,24,120,720};
    ofstream full;if(argc==5)full.open(argv[4],ios::binary);
    array<int,27> singles{};int pair_hits[27][27]{};
    int total=0,copies=0;
    auto visit=[&](){
        int sep=0,base=0,k0=0,k1=0,den=1,run=1;
        for(int j=0;j<6;j++){
            k0+=(labels[j]==0);k1+=(B[0][labels[j]]=='1');
            if(j) {
                if(labels[j]==labels[j-1]) run++;
                else {den*=factorial[run];run=1;sep|=1<<(j-1);}
            }
            for(int i=0;i<j;i++)if(B[labels[i]][labels[j]]=='1')base|=1<<(j*(j-1)/2+i);
        }
        int mult=720/(den*factorial[run]);auto& d=distance[sep];
        int f=d[0][base],q=d[1][base],other=d[2][base];
        assert((f==0)==(sep==0 || (sep==31 && target[base])));
        assert((q==0)==(sep==0));
        assert(other==int(sep==31 && target[base]));
        if(sep==31 && target[base]){
            copies++;for(int j=0;j<6;j++){singles[labels[j]]++;
                for(int i=0;i<j;i++) pair_hits[labels[i]][labels[j]]++;}
        }
        auto& t=table[{k0,k1,f,q,other,int(sep==0)}];t[0]++;t[1]+=mult;total++;
        if(argc==5){
            for(int x:labels)full.put(static_cast<char>(x));
            for(int x:{f,q,other})full.put(static_cast<char>(x));
        }
    };
    auto enumerate=[&](auto&& self,int j,int lo)->void{
        if(j==6){visit();return;}
        for(int k=lo;k<n;k++){labels[j]=k;self(self,j+1,k);}
    };
    enumerate(enumerate,0,0);assert(total==906192&&copies==25920);
    for(int j=0;j<27;j++){
        assert(singles[j]==5760);
        for(int i=0;i<j;i++)assert(pair_hits[i][j]==(B[i][j]=='1'?1152:1080));
    }
    ofstream out(argv[3]);for(auto const& [k,v]:table){
        for(auto x:k)out<<x<<' ';out<<v[0]<<' '<<v[1]<<'\n';
    }
    assert(out.good());if(argc==5)assert(full.good());
    cout<<total<<" occupancy profiles, "<<table.size()<<" price classes, "<<copies<<" transverse sets.\n";
}
