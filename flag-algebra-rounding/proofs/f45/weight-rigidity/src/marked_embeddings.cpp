// Each induced embedding of the fifteen singleton marks extends uniquely to the template.
#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <map>
using namespace std;
int main(int argc,char** argv){
    assert(argc==2);ifstream f(argv[1]);int n;f>>n;assert(n==27);
    array<string,27>B;for(auto& row:B)f>>row;
    const array<int,15>S{3,7,8,10,12,13,14,15,16,18,21,22,23,25,26};
    const unsigned U=(1u<<27)-1;
    array<unsigned,27>adj{};for(int i=0;i<27;i++)for(int j=0;j<27;j++)if(B[i][j]=='1')adj[i]|=1u<<j;
    for(int mask=1;mask<(1<<15)-1;mask++)if(__builtin_popcount(unsigned(mask))>1){
        bool module=true;
        for(int j=0;j<15;j++)if(!(mask&(1<<j))){
            int a=0;for(int i=0;i<15;i++)if((mask&(1<<i)) && B[S[j]][S[i]]=='1')a|=1<<i;
            if(a && a!=mask)module=false;
        }
        assert(!module);
    }
    int embeddings=0;array<int,27>image;image.fill(-1);
    auto count=[&](auto&& self,unsigned assigned,unsigned used)->void{
        if(assigned==(1u<<15)-1){
            map<int,int> unused;
            for(int j=0;j<27;j++)if(!(used&(1u<<j))){
                int code=0;for(int t=0;t<15;t++)if(B[j][image[S[t]]]=='1')code|=1<<t;
                assert(unused.emplace(code,j).second);
            }
            auto perm=image;
            for(int i=0;i<27;i++)if(perm[i]<0){
                int code=0;for(int t=0;t<15;t++)if(B[i][S[t]]=='1')code|=1<<t;
                perm[i]=unused.at(code);
            }
            auto order=perm;sort(order.begin(),order.end());
            for(int i=0;i<27;i++){assert(order[i]==i);for(int j=0;j<i;j++)assert(B[i][j]==B[perm[i]][perm[j]]);}
            embeddings++;return;
        }
        int best=28,index=-1;unsigned choices=0;
        for(int i=0;i<15;i++)if(!(assigned&(1u<<i))){
            unsigned av=U^used;
            for(int j=0;j<15;j++)if(assigned&(1u<<j))av&=B[S[i]][S[j]]=='1'?adj[image[S[j]]]:(U^adj[image[S[j]]]);
            int cnt=__builtin_popcount(av);if(cnt<best){best=cnt;index=i;choices=av;}
        }
        while(choices){unsigned v=choices&-choices;choices-=v;image[S[index]]=__builtin_ctz(v);
            self(self,assigned|(1u<<index),used|v);image[S[index]]=-1;}
    };
    count(count,0,0);assert(embeddings==51840);
    cout<<"The 15-mark graph is prime. All 51840 embeddings uniquely extend to automorphisms.\n";
}
